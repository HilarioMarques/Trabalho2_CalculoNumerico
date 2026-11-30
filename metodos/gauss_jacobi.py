"""
Método iterativo: Gauss-Jacobi.

Isolando x_i na i-ésima equação:
    x_i^(k+1) = ( b_i - Σ_{j≠i} a_ij * x_j^(k) ) / a_ii
Todas as componentes da nova iteração usam apenas valores da iteração anterior.

Critério de parada (erro relativo):
    d^(k) = max|x_i^(k+1) - x_i^(k)| / max|x_i^(k+1)|  <  ε

Convergência (condição suficiente) — Critério das Linhas:
    α_i = Σ_{j≠i} |a_ij| / |a_ii|   e   α = max α_i < 1
Se α < 1, o método converge para qualquer chute inicial.
"""

from .sistema_linear import MetodoSistemaLinear


class GaussJacobi(MetodoSistemaLinear):
    nome = "Gauss-Jacobi"

    def __init__(self, sistema, epsilon=1e-5, max_iteracoes=1000, chute_inicial=None):
        super().__init__(sistema)
        self.epsilon = epsilon
        self.max_iteracoes = max_iteracoes
        self.chute_inicial = chute_inicial
        self.iteracoes = 0
        self.historico = []            # lista de (k, x^(k), d^(k))

    def criterio_das_linhas(self):
        """
        Calcula α_i de cada linha e devolve (α_max, lista de α_i).
        Se α_max < 1 a convergência está garantida.
        """
        A, n = self.sistema.A, self.sistema.n
        alfas = []
        for i in range(n):
            if A[i][i] == 0:
                return float("inf"), [float("inf")] * n
            soma = sum(abs(A[i][j]) for j in range(n) if j != i)
            alfas.append(soma / abs(A[i][i]))
        return max(alfas), alfas

    def converge(self):
        alfa_max, _ = self.criterio_das_linhas()
        return alfa_max < 1

    def resolver(self):
        A, b, n = self.sistema.A, self.sistema.b, self.sistema.n

        if not self.converge():
            # O critério é apenas suficiente: avisamos, mas tentamos mesmo assim.
            print("AVISO: o critério das linhas não é satisfeito; "
                  "a convergência do Gauss-Jacobi não é garantida.")

        # Chute inicial: se não informado, usa x_i^(0) = b_i / a_ii.
        if self.chute_inicial is not None:
            x = list(self.chute_inicial)
        else:
            x = [b[i] / A[i][i] for i in range(n)]

        self.historico = [(0, x[:], None)]

        for k in range(1, self.max_iteracoes + 1):
            # Nova iteração usando somente os valores de x da iteração anterior.
            x_novo = [
                (b[i] - sum(A[i][j] * x[j] for j in range(n) if j != i)) / A[i][i]
                for i in range(n)
            ]

            # Erro relativo entre duas iterações consecutivas.
            dif_max = max(abs(x_novo[i] - x[i]) for i in range(n))
            norma = max(abs(v) for v in x_novo)
            d = dif_max / norma if norma != 0 else dif_max

            self.historico.append((k, x_novo[:], d))
            x = x_novo
            self.iteracoes = k
            if d < self.epsilon:
                return x

        raise RuntimeError(f"Gauss-Jacobi não convergiu em {self.max_iteracoes} iterações.")
