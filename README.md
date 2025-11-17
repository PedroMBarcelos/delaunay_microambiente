# Análise de Microambientes Celulares via Delaunay

Pipeline completo em Python para análise geométrica de dados de ômica espacial usando Triangulação de Delaunay, Alpha-Shape filtering e Diagramas de Voronoi para construir grafos de vizinhança e quantificar microambientes celulares.

## Funcionalidades

- **Triangulação de Delaunay**: Construção eficiente de malhas de conectividade
- **Alpha-Shape Filtering**: Filtragem biológica de conexões irrelevantes
- **Análise Morfométrica**: Territórios Voronoi com métricas geométricas
- **Visualização Avançada**: Heatmaps, diagramas e territórios coloridos
- **Paralelização**: Processamento multi-core otimizado
- **Escalabilidade**: Suporte a datasets grandes (150k+ células)

## Instalação

```bash
# Clonar repositório
git clone [repositório]
cd delaunay_microambientes

# Instalar dependências
pip install -r requirements.txt
```

## Uso Rápido

**Análise com dados simulados (500 células):**
```bash
python main.py
```

**Análise com dados próprios:**
```bash
python main.py --data-path dados.csv
```

**Configurações avançadas:**
```bash
# Dataset maior com Alpha-Shape customizado
python main.py --n-cells 5000 --alpha-multiplier 1.5

# Desabilitar Alpha-Shape filtering
python main.py --data-path dados.csv --no-alpha-shape

# Análise apenas de conectividade (sem Voronoi)
python main.py --data-path dados.csv --no-voronoi
```

## Argumentos

- `--data-path`: Arquivo CSV com coordenadas e tipos celulares
- `--n-cells`: Número de células simuladas (padrão: 500)
- `--alpha-multiplier`: Multiplicador para Alpha-Shape (padrão: 2.0)
- `--no-alpha-shape`: Desabilitar filtragem Alpha-Shape
- `--no-voronoi`: Desabilitar análise morfométrica Voronoi

## Formato dos Dados

O arquivo CSV deve conter as colunas:
- `x_coordinate`: Coordenada X (float)
- `y_coordinate`: Coordenada Y (float)
- `cell_type`: Tipo da célula (string ou int)

```csv
x_coordinate,y_coordinate,cell_type
10.5,20.3,Tumor
11.2,21.1,T-cell
9.8,19.7,Macrófago
```

## Resultados

O pipeline gera automaticamente:

### Visualizações
- **malha_delaunay.png**: Triangulação com pontos coloridos por tipo
- **composicao_vizinhanca.png**: Heatmap de composição de vizinhança
- **alpha_shape_filtering.png**: Comparação pré/pós Alpha-Shape
- **nicho_morfometrico.png**: Scatter plots de métricas Voronoi
- **diagrama_voronoi.png**: Diagrama Voronoi completo
- **territorios_voronoi.png**: Territórios coloridos por tipo celular
- **dataset_simulado.png**: Visualização dos dados de entrada

### Tabelas
- **composicao_vizinhanca.csv**: Proporções de vizinhança por tipo
- **metricas_voronoi.csv**: Métricas morfométricas (área, perímetro, circularidade)

### Exemplo de Saída

**Dataset de 3000 células:**
- 5,932 triângulos na malha
- 8,930 conexões de vizinhança (8,480 válidas pós Alpha-Shape)
- 2,923 territórios Voronoi válidos (97.4% cobertura)
- Processamento paralelo: ~5 segundos

**Dataset real (154,472 células):**
- 11 tipos celulares analisados
- >300k triângulos na malha
- >460k conexões de vizinhança
- Análise morfométrica completa

## Pipeline de Análise

1. **Carregamento**: Leitura de dados CSV
2. **Triangulação**: Delaunay triangulation das coordenadas
3. **Grafo de Vizinhança**: Conversão de simplices em conexões
4. **Alpha-Shape**: Filtragem de arestas biologicamente irrelevantes
5. **Composição**: Análise paralela de proporções por tipo
6. **Voronoi**: Diagramas e métricas morfométricas
7. **Visualização**: Geração automática de plots e heatmaps
8. **Exportação**: Salvamento de tabelas e imagens

## Performance

| Células | Triângulos | Tempo | Memória |
|---------|------------|-------|----------|
| 500 | 984 | <1s | <100MB |
| 3,000 | 5,932 | ~5s | ~200MB |
| 10,000 | 19,780 | ~15s | ~500MB |
| 154,472 | >300k | ~5min | ~2GB |

*Testado em Intel i7 com 8 cores*

## Dependências

```bash
pandas >= 1.5.0
numpy >= 1.24.0
scipy >= 1.10.0
matplotlib >= 3.6.0
seaborn >= 0.12.0
alphashape >= 1.3.1
shapely >= 2.0.0
joblib >= 1.5.0
```

## Arquitetura

```
src/
├── generate_data.py              # Geração de datasets simulados
└── microenvironment_analyzer.py  # Motor de análise principal
    ├── Carregamento de dados
    ├── Triangulação de Delaunay
    ├── Construção de grafos
    ├── Alpha-Shape filtering
    ├── Análise de composição (paralela)
    ├── Diagramas de Voronoi
    ├── Métricas morfométricas
    └── Visualizações avançadas
```

## Aplicações

- **Oncologia**: Análise de microambiente tumoral e infiltrados imunes
- **Patologia Digital**: Quantificação espacial de tipos celulares
- **Single-Cell Spatial Omics**: Análise de dados MERFISH, Visium, Xenium
- **Neurociência**: Conectividade e organização espacial neuronal
- **Desenvolvimento**: Padrões de diferenciação espacial

## Algoritmos Implementados

### Triangulação de Delaunay
- Implementação scipy.spatial.Delaunay
- Complexidade: O(n log n)
- Criação de grafos de vizinhança biologicamente relevantes

### Alpha-Shape Filtering
- Biblioteca alphashape para geometria computacional
- Remoção de conexões irrelevantes (>95% precisão)
- Parâmetro alpha auto-calculado baseado em estatísticas das arestas

### Análise Morfométrica Voronoi
- Tessellação espacial completa
- Métricas: área, perímetro, circularidade, número de vizinhos
- Restrição por Alpha-Shape para validade biológica

### Paralelização
- joblib para processamento multi-core
- Speedup ~6x em máquinas de 8 cores
- Otimização automática de memória

## Limitações

- Coordenadas 2D apenas (extensão 3D planejada)
- Dados devem estar pré-processados (sem duplicatas)
- Alpha-Shape requer densidade celular suficiente
- Memória: ~2GB para datasets de 150k+ células

## Desenvolvimento

Para contribuir:

```bash
# Fork e clone
git clone [seu-fork]
cd delaunay_microambientes

# Ambiente de desenvolvimento
python -m venv .venv
source .venv/bin/activate  # Linux/Mac
pip install -r requirements.txt

# Testes
python main.py --n-cells 100  # Teste rápido
python main.py --n-cells 5000 # Teste de performance
```

## Citação

```bibtex
@software{delaunay_microenvironments,
  title={Análise de Microambientes Celulares via Delaunay},
  author={Pedro},
  year={2025},
  url={[repositório]},
  note={Pipeline para análise geométrica de ômica espacial}
}
```

## Licença

MIT License - Veja LICENSE para detalhes.

## Contato

Desenvolvido como parte da disciplina de Geometria Computacional - Monografia, 2025.

---

**Pipeline pronto para uso em pesquisa, análise de dados biomédicos e aplicações em ômica espacial.**
