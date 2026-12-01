"""Pacote com os métodos numéricos do Tema 1 (sistemas lineares + interpolação)."""

from .leitor_arquivo import LeitorArquivo
from .sistema_linear import SistemaLinear, MetodoSistemaLinear
from .eliminacao_gauss import EliminacaoGauss
from .gauss_jacobi import GaussJacobi
from .interpolacao_newton import InterpolacaoNewton
from .analise_ponte import AnalisePonte
