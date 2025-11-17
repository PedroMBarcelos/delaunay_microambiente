# Configurações do projeto de análise de microambientes celulares

# Informações do projeto
PROJETO_NOME = "Análise de Microambientes Celulares via Delaunay"
PROJETO_VERSAO = "1.0.0"
AUTOR = "Pedro"
DATA_CRIACAO = "Novembro 2025"

# Parâmetros de simulação
SIMULACAO_N_CELLS_DEFAULT = 500
SIMULACAO_RANDOM_SEED = 42
SIMULACAO_TIPOS_CELULAS = ["Tumor", "T-cell", "Macrófago", "B-cell"]
SIMULACAO_PROPORCOES = [0.4, 0.25, 0.2, 0.15]

# Configurações de visualização
VIZ_CORES_CELULAS = {
    "Tumor": "#d62728",
    "T-cell": "#1f77b4", 
    "Macrófago": "#2ca02c",
    "B-cell": "#ff7f0e"
}

VIZ_FIGURA_DPI = 300
VIZ_FIGURA_TAMANHO = (12, 8)
VIZ_ALPHA_PONTOS = 0.7
VIZ_ALPHA_MALHA = 0.3

# Caminhos de arquivos
CAMINHO_DADOS = "data/"
CAMINHO_OUTPUTS = "outputs/"
CAMINHO_SRC = "src/"

ARQUIVO_DADOS_SIMULADOS = "cells_simulated.csv"
ARQUIVO_MALHA = "malha_delaunay.png"
ARQUIVO_COMPOSICAO_PNG = "composicao_vizinhanca.png"
ARQUIVO_COMPOSICAO_CSV = "composicao_vizinhanca.csv"

# Configurações de análise
ANALISE_MIN_VIZINHOS = 1
ANALISE_PRECISION_PERCENTUAL = 1

# Configurações de performance
PERFORMANCE_MAX_CELLS_WARNING = 5000
PERFORMANCE_TIMEOUT_SECONDS = 30

# Validações
COLUNAS_OBRIGATORIAS = ["x_coordinate", "y_coordinate", "cell_type"]
FORMATOS_ENTRADA_SUPORTADOS = [".csv", ".txt"]
TIPOS_ANALISE_SUPORTADOS = ["delaunay", "vizinhanca", "composicao"]
