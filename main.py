"""
Trabalho de Cálculo Numérico - Tema 1 (análise da ponte).

Uso:
    python main.py                 # usa os arquivos da pasta dados/
    python main.py outra_pasta     # usa A1.txt, b1.txt, A2.txt, b2.txt, epsilon.txt de outra pasta
    python main.py --comparar      # também compara com numpy (se instalado)
"""

import os
import sys

from metodos import LeitorArquivo, AnalisePonte


def comparar_com_numpy(analise):
    """Comparação opcional com funções prontas (a nota vale a implementação própria)."""
    try:
        import numpy as np
    except ImportError:
        print("\n(numpy não instalado: comparação ignorada)")
        return
    x_np = np.linalg.solve(analise.s1.A, analise.s1.b)
    p_np = np.linalg.solve(analise.s2.A, analise.s2.b)
    print("\nComparação com numpy.linalg.solve:")
    print("  S1 diferença máx:", f"{np.max(np.abs(x_np - analise.pontos)):.2e}")
    print("  S2 diferença máx:", f"{np.max(np.abs(p_np - analise.pressoes)):.2e}")


def main():
    # Garante acentos corretos no terminal do Windows.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    pasta = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "dados")

    leitor = LeitorArquivo
    A1 = leitor.ler_matriz(os.path.join(pasta, "A1.txt"))
    b1 = leitor.ler_vetor(os.path.join(pasta, "b1.txt"))
    A2 = leitor.ler_matriz(os.path.join(pasta, "A2.txt"))
    b2 = leitor.ler_vetor(os.path.join(pasta, "b2.txt"))
    eps = leitor.ler_escalar(os.path.join(pasta, "epsilon.txt"))

    analise = AnalisePonte(A1, b1, A2, b2, eps).executar()
    print(analise.relatorio())

    if "--comparar" in sys.argv:
        comparar_com_numpy(analise)


if __name__ == "__main__":
    main()
