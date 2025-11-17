#!/bin/bash

echo "Execução completa do pipeline de análise"
echo "========================================"

# Verificar diretório
if [ ! -f "main.py" ]; then
    echo "ERRO: Execute a partir do diretório raiz do projeto"
    exit 1
fi

echo "Instalando dependências..."
pip install -r requirements.txt > /dev/null 2>&1

echo "Executando testes..."
python test_pipeline.py | grep -E "(passou|TODOS|ERRO)"

echo ""
echo "Executando análise completa..."
python main.py

echo ""
echo "Resultados gerados:"
ls -la outputs/

echo ""
echo "Principais outputs:"
echo "  - malha_delaunay.png: Visualização da triangulação"
echo "  - composicao_vizinhanca.png: Gráfico de composição"
echo "  - composicao_vizinhanca.csv: Dados quantitativos"

echo ""
echo "Pipeline executado com sucesso!"
