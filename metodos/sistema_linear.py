"""
Representação de um sistema linear Ax = b e da classe base dos métodos de resolução.
"""

from abc import ABC, abstractmethod


class SistemaLinear:
    """Guarda a matriz dos coeficientes A e o vetor de termos independentes b."""

    def __init__(self, A, b):
        n = len(A)
        if any(len(linha) != n for linha in A):
            raise ValueError("A matriz A deve ser quadrada.")
        if len(b) != n:
            raise ValueError("O vetor b deve ter a mesma ordem da matriz A.")
        # Cópias para que os métodos nunca alterem os dados originais.
        self.A = [list(linha) for linha in A]
        self.b = list(b)
        self.n = n

    def residuo(self, x):
        """Calcula r = b - A·x, usado para conferir a qualidade da solução."""
        return [self.b[i] - sum(self.A[i][j] * x[j] for j in range(self.n))
                for i in range(self.n)]

    def __str__(self):
        linhas = []
        for i in range(self.n):
            coef = " ".join(f"{v:8.2f}" for v in self.A[i])
            linhas.append(f"| {coef} | | {self.b[i]:8.2f} |")
        return "\n".join(linhas)


class MetodoSistemaLinear(ABC):
    """
    Classe abstrata: todo método de resolução de sistemas lineares
    recebe um SistemaLinear e implementa resolver(), que devolve o vetor x.
    """

    nome = "Método genérico"

    def __init__(self, sistema: SistemaLinear):
        self.sistema = sistema

    @abstractmethod
    def resolver(self):
        """Resolve o sistema e devolve a solução como lista de floats."""
