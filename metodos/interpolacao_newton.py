"""
Interpolação polinomial na forma de Newton (diferenças divididas).

Para os pontos (x_0, y_0), ..., (x_n, y_n):
    ordem 0:  f[x_i] = y_i
    ordem k:  f[x_i, ..., x_(i+k)] = (f[x_(i+1),...,x_(i+k)] - f[x_i,...,x_(i+k-1)]) / (x_(i+k) - x_i)

Polinômio:
    P(x) = f[x0] + f[x0,x1](x-x0) + f[x0,x1,x2](x-x0)(x-x1) + ...

Interpolação QUADRÁTICA = grau 2 = usa 3 pontos. Para estimar f(x*), escolhemos
os 3 pontos amostrais mais próximos de x* (menor erro de interpolação).
"""


class InterpolacaoNewton:

    def __init__(self, xs, ys):
        if len(xs) != len(ys):
            raise ValueError("xs e ys devem ter o mesmo tamanho.")
        if len(set(xs)) != len(xs):
            raise ValueError("Os pontos x devem ser distintos.")
        self.xs = list(xs)
        self.ys = list(ys)
        self.tabela = self._diferencas_divididas()

    def _diferencas_divididas(self):
        """
        Monta a tabela de diferenças divididas.
        tabela[k][i] = f[x_i, ..., x_(i+k)]
        """
        n = len(self.xs)
        tabela = [self.ys[:]]
        for k in range(1, n):
            anterior = tabela[k - 1]
            ordem_k = [
                (anterior[i + 1] - anterior[i]) / (self.xs[i + k] - self.xs[i])
                for i in range(n - k)
            ]
            tabela.append(ordem_k)
        return tabela

    @property
    def coeficientes(self):
        """Coeficientes do polinômio de Newton: f[x0], f[x0,x1], f[x0,x1,x2], ..."""
        return [ordem[0] for ordem in self.tabela]

    def avaliar(self, x):
        """Avalia P(x) usando o esquema de Horner adaptado à forma de Newton."""
        c = self.coeficientes
        resultado = c[-1]
        for k in range(len(c) - 2, -1, -1):
            resultado = resultado * (x - self.xs[k]) + c[k]
        return resultado

    def polinomio_str(self):
        """Representação textual do polinômio de Newton."""
        termos = [f"{self.coeficientes[0]:.6f}"]
        fatores = ""
        for k in range(1, len(self.coeficientes)):
            fatores += f"(x - {self.xs[k - 1]:.6f})"
            termos.append(f"{self.coeficientes[k]:+.6f}{fatores}")
        return "P(x) = " + " ".join(termos)

    @classmethod
    def quadratica_proxima(cls, xs, ys, x_alvo):
        """
        Cria a interpolação de grau 2 usando os 3 pontos mais próximos de x_alvo.
        Os pontos escolhidos são ordenados por x antes de montar a tabela.
        """
        if len(xs) < 3:
            raise ValueError("A interpolação quadrática precisa de pelo menos 3 pontos.")
        pares = sorted(zip(xs, ys), key=lambda p: abs(p[0] - x_alvo))[:3]
        pares.sort(key=lambda p: p[0])
        return cls([p[0] for p in pares], [p[1] for p in pares])
