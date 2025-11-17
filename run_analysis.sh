#!/bin/bash
# Script de conveniência para executar análise com ambiente virtual

# Diretório do projeto
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="/home/Pedro/Documentos/Geometria_comp/Monografia/.venv"

echo "🔬 PIPELINE DE ANÁLISE DE MICROAMBIENTES CELULARES"
echo "=================================================="

# Verificar se o ambiente virtual existe
if [ ! -d "$VENV_DIR" ]; then
    echo "❌ Ambiente virtual não encontrado em: $VENV_DIR"
    echo "Por favor, execute primeiro: bash setup.sh"
    exit 1
fi

# Ativar ambiente virtual e executar análise
echo "🐍 Ativando ambiente virtual..."
source "$VENV_DIR/bin/activate"

echo "📊 Executando análise..."
cd "$PROJECT_DIR"
python main.py "$@"

echo "✅ Análise concluída!"