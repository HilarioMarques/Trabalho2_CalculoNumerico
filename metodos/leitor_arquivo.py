"""
Leitura dos dados de entrada a partir de arquivos texto.

Formato esperado:
  - Matriz: uma linha do arquivo por linha da matriz, valores separados por espaço.
  - Vetor:  um valor por linha (ou todos na mesma linha, separados por espaço).
  - Escalar (precisão ε): um único número no arquivo.
Linhas vazias e linhas iniciadas por '#' são ignoradas (permitem comentários).
"""


class LeitorArquivo:
    """Responsável apenas por transformar arquivos texto em estruturas Python."""

    @staticmethod
    def _linhas_validas(caminho):
        """Devolve as linhas do arquivo que contêm dados (sem vazias/comentários)."""
        with open(caminho, "r", encoding="utf-8") as arquivo:
            for linha in arquivo:
                linha = linha.strip()
                if linha and not linha.startswith("#"):
                    yield linha

    @classmethod
    def ler_matriz(cls, caminho):
        """Lê uma matriz (lista de listas de float) e verifica se é retangular."""
        matriz = [[float(v) for v in linha.split()] for linha in cls._linhas_validas(caminho)]
        if not matriz:
            raise ValueError(f"Arquivo de matriz vazio: {caminho}")
        n_colunas = len(matriz[0])
        if any(len(linha) != n_colunas for linha in matriz):
            raise ValueError(f"Matriz com linhas de tamanhos diferentes: {caminho}")
        return matriz

    @classmethod
    def ler_vetor(cls, caminho):
        """Lê um vetor (lista de float), aceitando um valor por linha ou vários por linha."""
        vetor = []
        for linha in cls._linhas_validas(caminho):
            vetor.extend(float(v) for v in linha.split())
        if not vetor:
            raise ValueError(f"Arquivo de vetor vazio: {caminho}")
        return vetor

    @classmethod
    def ler_escalar(cls, caminho):
        """Lê um único número (ex.: a precisão ε do método iterativo)."""
        valores = cls.ler_vetor(caminho)
        if len(valores) != 1:
            raise ValueError(f"Esperado um único valor em {caminho}")
        return valores[0]
