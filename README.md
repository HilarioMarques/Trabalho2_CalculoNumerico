# Cálculo Numérico — Tema 1: Análise da Ponte

Uma ponte será analisada para a passagem de uma carga pesada:

1. **S1** (resolvido por **Eliminação de Gauss**) fornece os **pontos amostrais**.
2. **S2** (resolvido por **Gauss-Jacobi**, com verificação de convergência) fornece a **pressão** em cada ponto.
3. O **ponto mais frágil** é a média dos pontos amostrais, e sua pressão é calculada por **interpolação quadrática de Newton**.

## Como executar

Requer Python 3.8+ (sem bibliotecas externas).

```bash
python main.py              # lê os dados da pasta dados/
python main.py minha_pasta  # lê de outra pasta com os mesmos nomes de arquivo
python main.py --comparar   # compara com numpy.linalg.solve (opcional, se numpy estiver instalado)
```

### Dados de entrada (`dados/`)

| Arquivo       | Conteúdo                                              |
|---------------|-------------------------------------------------------|
| `A1.txt`      | Matriz de S1 (uma linha da matriz por linha do arquivo) |
| `b1.txt`      | Vetor de S1 (um valor por linha)                      |
| `A2.txt`      | Matriz de S2                                          |
| `b2.txt`      | Vetor de S2                                           |
| `epsilon.txt` | Precisão ε do Gauss-Jacobi (teste padrão: `1e-5`)     |

Linhas iniciadas por `#` são tratadas como comentário.

## Estrutura do código

```
trabalho_tema1/
├── main.py                     # ponto de entrada: lê arquivos, executa e imprime o relatório
├── dados/                      # arquivos de entrada (teste padrão)
└── metodos/
    ├── leitor_arquivo.py       # LeitorArquivo: leitura de matriz, vetor e ε
    ├── sistema_linear.py       # SistemaLinear + classe abstrata MetodoSistemaLinear
    ├── eliminacao_gauss.py     # EliminacaoGauss (pivoteamento parcial + subst. retroativa)
    ├── gauss_jacobi.py         # GaussJacobi (critério das linhas + iterações)
    ├── interpolacao_newton.py  # InterpolacaoNewton (diferenças divididas)
    └── analise_ponte.py        # AnalisePonte: orquestra o problema e gera o relatório
```

## Diagrama de classes

```mermaid
classDiagram
    class LeitorArquivo {
        +ler_matriz(caminho)$ list
        +ler_vetor(caminho)$ list
        +ler_escalar(caminho)$ float
    }

    class SistemaLinear {
        +A: list
        +b: list
        +n: int
        +residuo(x) list
    }

    class MetodoSistemaLinear {
        <<abstract>>
        +nome: str
        +sistema: SistemaLinear
        +resolver()* list
    }

    class EliminacaoGauss {
        +pivoteamento: bool
        +matriz_triangular: list
        +trocas_de_linha: int
        -_triangularizar() list
        -_substituicao_retroativa(M)$ list
        +resolver() list
    }

    class GaussJacobi {
        +epsilon: float
        +max_iteracoes: int
        +iteracoes: int
        +historico: list
        +criterio_das_linhas() tuple
        +converge() bool
        +resolver() list
    }

    class InterpolacaoNewton {
        +xs: list
        +ys: list
        +tabela: list
        +coeficientes: list
        -_diferencas_divididas() list
        +avaliar(x) float
        +polinomio_str() str
        +quadratica_proxima(xs, ys, x_alvo)$ InterpolacaoNewton
    }

    class AnalisePonte {
        +s1: SistemaLinear
        +s2: SistemaLinear
        +gauss: EliminacaoGauss
        +jacobi: GaussJacobi
        +interpolacao: InterpolacaoNewton
        +ponto_fragil: float
        +pressao_fragil: float
        +executar() AnalisePonte
        +relatorio() str
    }

    MetodoSistemaLinear <|-- EliminacaoGauss
    MetodoSistemaLinear <|-- GaussJacobi
    MetodoSistemaLinear o-- SistemaLinear
    AnalisePonte *-- SistemaLinear
    AnalisePonte *-- EliminacaoGauss
    AnalisePonte *-- GaussJacobi
    AnalisePonte *-- InterpolacaoNewton
    LeitorArquivo ..> AnalisePonte : fornece dados
```

## Métodos

### Eliminação de Gauss (S1)
Triangulariza a matriz aumentada `[A|b]` com pivoteamento parcial (o pivô é o maior elemento em módulo da coluna), usando os multiplicadores `m_ik = a_ik / a_kk`, e depois resolve por substituição retroativa.

### Gauss-Jacobi (S2)
`x_i^(k+1) = (b_i − Σ_{j≠i} a_ij·x_j^(k)) / a_ii`, com chute inicial `x_i^(0) = b_i / a_ii`.
Parada: `d^(k) = max|x^(k+1) − x^(k)| / max|x^(k+1)| < ε`.

**Convergência — critério das linhas:** `α_i = Σ_{j≠i}|a_ij| / |a_ii|`, `α = max α_i < 1`.

| Linha | α_i |
|---|---|
| 1 | 3/6 = 0,500 |
| 2 | 6/8 = 0,750 |
| 3 | 6/8 = 0,750 |
| 4 | 3/5 = 0,600 |
| 5 | 10/14 ≈ 0,714 |

α = 0,75 < 1 → **a convergência está garantida**.

### Interpolação quadrática de Newton
Usa os 3 pontos amostrais mais próximos do ponto frágil e a tabela de diferenças divididas:
`P(x) = f[x0] + f[x0,x1](x−x0) + f[x0,x1,x2](x−x0)(x−x1)`.

## Resultado do teste padrão (ε = 10⁻⁵)

| Ponto (x) | Pressão |
|---|---|
| 0  | 72,0000 |
| 1  | 4,0000  |
| 4  | 17,0001 |
| 7  | 22,0000 |
| 10 | 10,9999 |

- S1 (Gauss): x = (7, 4, 10, 0, 1)
- S2 (Jacobi): convergiu em 16 iterações, p ≈ (22, 17, 11, 72, 4)
- **Ponto mais frágil:** x = (7+4+10+0+1)/5 = **4,4**
- Pontos usados na interpolação: (1; 4), (4; 17), (7; 22)
- `P(x) = 4 + 4,3333(x − 1) − 0,4444(x − 1)(x − 4)`
- **Pressão no ponto mais frágil:** P(4,4) ≈ **18,129**

## Integrantes

- Ryan, Hilário, Luca# Trabalho2_CalculoNumerico
