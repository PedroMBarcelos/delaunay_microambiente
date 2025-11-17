#!/bin/bash

echo "Configuração do ambiente para análise de microambientes celulares"
echo "================================================================="

# Verificar Python
if ! command -v python3 &> /dev/null; then
    echo "ERRO: Python 3 não encontrado. Instale Python 3.8 ou superior."
    exit 1
fi

echo "Python encontrado: $(python3 --version)"

# Criar ambiente virtual
echo "Criando ambiente virtual..."
python3 -m venv venv

# Ativar ambiente virtual
source venv/bin/activate

# Atualizar pip
pip install --upgrade pip

# Instalar dependências
echo "Instalando dependências..."
pip install -r requirements.txt

echo "Instalando bibliotecas geométricas adicionais..."
pip install alphashape shapely

echo ""
echo "Configuração concluída com sucesso!"
echo ""
echo "Para ativar o ambiente virtual:"
echo "  source venv/bin/activate"
echo ""
echo "Para executar a análise:"
echo "  python main.py"
