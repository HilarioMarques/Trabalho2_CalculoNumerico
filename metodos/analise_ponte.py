"""
Orquestra o problema da ponte (Tema 1):
  1) S1 (Eliminação de Gauss)  -> pontos amostrais x
  2) S2 (Gauss-Jacobi)         -> pressões p em cada ponto amostral
  3) Ordena os pares (x, p)
  4) Ponto mais frágil = média dos pontos amostrais
  5) Pressão no ponto frágil = interpolação quadrática de Newton
"""

from .sistema_linear import SistemaLinear
from .eliminacao_gauss import EliminacaoGauss
from .gauss_jacobi import GaussJacobi
from .interpolacao_newton import InterpolacaoNewton


class AnalisePonte:

    def __init__(self, A1, b1, A2, b2, epsilon):
        self.s1 = SistemaLinear(A1, b1)
        self.s2 = SistemaLinear(A2, b2)
        if self.s1.n != self.s2.n:
            raise ValueError("S1 e S2 devem ter a mesma ordem (um ponto por pressão).")
        self.epsilon = epsilon

        self.gauss = EliminacaoGauss(self.s1)
        self.jacobi = GaussJacobi(self.s2, epsilon=epsilon)

        # Resultados preenchidos por executar()
        self.pontos = None
        self.pressoes = None
        self.pontos_ordenados = None
        self.ponto_fragil = None
        self.pressao_fragil = None
        self.interpolacao = None

    def executar(self):
        self.pontos = self.gauss.resolver()
        self.pressoes = self.jacobi.resolver()

        # Associa cada ponto à sua pressão e ordena pelo ponto amostral.
        self.pontos_ordenados = sorted(zip(self.pontos, self.pressoes))

        self.ponto_fragil = sum(self.pontos) / len(self.pontos)

        xs = [p[0] for p in self.pontos_ordenados]
        ys = [p[1] for p in self.pontos_ordenados]
        self.interpolacao = InterpolacaoNewton.quadratica_proxima(xs, ys, self.ponto_fragil)
        self.pressao_fragil = self.interpolacao.avaliar(self.ponto_fragil)
        return self

    def relatorio(self):
        """Gera o texto com todos os dados de saída pedidos no enunciado."""
        L = []
        sep = "=" * 64
        L += [sep, "S1 - " + self.gauss.nome, sep, str(self.s1), ""]
        L.append(f"Trocas de linha (pivoteamento): {self.gauss.trocas_de_linha}")
        for i, v in enumerate(self.pontos, 1):
            L.append(f"  x{i} = {v:.6f}")
        L.append(f"  Resíduo máx |b - Ax| = {max(abs(r) for r in self.s1.residuo(self.pontos)):.2e}")

        alfa, alfas = self.jacobi.criterio_das_linhas()
        L += ["", sep, "S2 - " + self.jacobi.nome + f" (ε = {self.epsilon:g})", sep, str(self.s2), ""]
        L.append("Critério das linhas:")
        for i, a in enumerate(alfas, 1):
            L.append(f"  α{i} = {a:.4f}")
        L.append(f"  α = max αi = {alfa:.4f} -> "
                 + ("< 1, CONVERGE" if alfa < 1 else ">= 1, convergência NÃO garantida"))
        L.append("")
        L.append(f"{'k':>3} | " + " | ".join(f"{'p'+str(i):>11}" for i in range(1, self.s2.n + 1)) + " | d(k)")
        for k, x, d in self.jacobi.historico:
            ds = "-" if d is None else f"{d:.2e}"
            L.append(f"{k:>3} | " + " | ".join(f"{v:11.6f}" for v in x) + f" | {ds}")
        L.append(f"Convergiu em {self.jacobi.iteracoes} iterações.")
        L.append(f"  Resíduo máx |b - Ax| = {max(abs(r) for r in self.s2.residuo(self.pressoes)):.2e}")

        L += ["", sep, "PONTOS AMOSTRAIS ORDENADOS E PRESSÕES", sep]
        L.append(f"{'i':>3} | {'Ponto (x)':>14} | {'Pressão':>14}")
        for i, (x, p) in enumerate(self.pontos_ordenados, 1):
            L.append(f"{i:>3} | {x:14.6f} | {p:14.6f}")

        L += ["", sep, "INTERPOLAÇÃO QUADRÁTICA DE NEWTON", sep]
        L.append(f"Ponto mais frágil (média dos pontos) = {self.ponto_fragil:.6f}")
        L.append("Pontos usados (3 mais próximos):")
        for x, y in zip(self.interpolacao.xs, self.interpolacao.ys):
            L.append(f"  ({x:.6f}, {y:.6f})")
        L.append("Diferenças divididas:")
        for k, ordem in enumerate(self.interpolacao.tabela):
            L.append(f"  ordem {k}: " + ", ".join(f"{v:.6f}" for v in ordem))
        L.append(self.interpolacao.polinomio_str())
        L += ["", f">>> PONTO MAIS FRÁGIL: x = {self.ponto_fragil:.6f}",
              f">>> PRESSÃO NO PONTO:  P = {self.pressao_fragil:.6f}"]
        return "\n".join(L)
