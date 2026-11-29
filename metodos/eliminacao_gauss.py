"""
Método direto: Eliminação de Gauss com pivoteamento parcial.

Ideia:
  1) Triangularização: para cada coluna k, escolhe-se como pivô o elemento de
     maior módulo da coluna (da linha k para baixo) e troca-se de linha. Depois,
     zera-se tudo abaixo do pivô com a operação  L_i <- L_i - m_ik * L_k,
     onde m_ik = a_ik / a_kk (multiplicador).
  2) Substituição retroativa: com a matriz triangular superior, calcula-se
     x_n, x_(n-1), ..., x_1, de baixo para cima.

O pivoteamento parcial evita divisão por zero e reduz erros de arredondamento.
"""

from .sistema_linear import MetodoSistemaLinear


class EliminacaoGauss(MetodoSistemaLinear):
    nome = "Eliminação de Gauss (pivoteamento parcial)"

    def __init__(self, sistema, pivoteamento=True, tolerancia_pivo=1e-12):
        super().__init__(sistema)
        self.pivoteamento = pivoteamento
        self.tolerancia_pivo = tolerancia_pivo
        self.matriz_triangular = None   # guardada para exibição/conferência
        self.trocas_de_linha = 0

    def _triangularizar(self):
        """Transforma a matriz aumentada [A|b] em triangular superior."""
        n = self.sistema.n
        # Matriz aumentada [A | b] (cópia, para não alterar o sistema original).
        M = [self.sistema.A[i][:] + [self.sistema.b[i]] for i in range(n)]

        for k in range(n - 1):
            # --- Escolha do pivô ---
            if self.pivoteamento:
                linha_pivo = max(range(k, n), key=lambda i: abs(M[i][k]))
                if linha_pivo != k:
                    M[k], M[linha_pivo] = M[linha_pivo], M[k]
                    self.trocas_de_linha += 1

            if abs(M[k][k]) < self.tolerancia_pivo:
                raise ZeroDivisionError("Pivô nulo: o sistema é singular (ou precisa de pivoteamento).")

            # --- Eliminação dos elementos abaixo do pivô ---
            for i in range(k + 1, n):
                m = M[i][k] / M[k][k]          # multiplicador
                M[i][k] = 0.0
                for j in range(k + 1, n + 1):  # inclui a coluna de b
                    M[i][j] -= m * M[k][j]

        if abs(M[n - 1][n - 1]) < self.tolerancia_pivo:
            raise ZeroDivisionError("Último pivô nulo: o sistema é singular.")
        return M

    @staticmethod
    def _substituicao_retroativa(M):
        """Resolve Ux = c (U triangular superior) de baixo para cima."""
        n = len(M)
        x = [0.0] * n
        for i in range(n - 1, -1, -1):
            soma = sum(M[i][j] * x[j] for j in range(i + 1, n))
            x[i] = (M[i][n] - soma) / M[i][i]
        return x

    def resolver(self):
        self.trocas_de_linha = 0
        self.matriz_triangular = self._triangularizar()
        return self._substituicao_retroativa(self.matriz_triangular)
