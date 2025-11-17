#!/usr/bin/env python3
"""
Script principal para análise de microambientes celulares via Delaunay.

Uso: python main.py [--data-path arquivo.csv] [--n-cells N]
"""

import argparse
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).parent / 'src'))

from generate_data import generate_cellular_data, visualize_simulated_data
from microenvironment_analyzer import CellularMicroenvironmentAnalyzer

def main():
    parser = argparse.ArgumentParser(description='Análise de Microambientes Celulares via Delaunay')
    parser.add_argument('--data-path', type=str, help='Caminho para arquivo CSV com dados das células')
    parser.add_argument('--n-cells', type=int, default=500, help='Número de células para dataset simulado')
    parser.add_argument('--no-alpha-shape', action='store_true', help='Desabilitar filtragem Alpha-Shape')
    parser.add_argument('--alpha-multiplier', type=float, default=2.0, help='Multiplicador para cálculo de alpha (padrão: 2.0)')
    parser.add_argument('--no-voronoi', action='store_true', help='Desabilitar análise morfométrica Voronoi')
    
    args = parser.parse_args()
    
    # Definir diretórios
    project_root = Path(__file__).parent
    data_dir = project_root / 'data'
    outputs_dir = project_root / 'outputs'
    
    data_dir.mkdir(exist_ok=True)
    outputs_dir.mkdir(exist_ok=True)
    
    print("PIPELINE DE ANÁLISE DE MICROAMBIENTES CELULARES")
    print("=" * 60)
    
    # Preparação dos dados
    if args.data_path:
        data_path = Path(args.data_path)
        if not data_path.exists():
            print(f"ERRO: Arquivo não encontrado: {data_path}")
            return 1
        print(f"Usando dados fornecidos: {data_path}")
    else:
        print("Gerando dados simulados...")
        data_path = data_dir / 'cells_simulated.csv'
        
        df = generate_cellular_data(n_cells=args.n_cells, random_state=42)
        df.to_csv(data_path, index=False)
        
        viz_path = outputs_dir / 'dataset_simulado.png'
        visualize_simulated_data(df, viz_path)
        
        print(f"Dados simulados criados: {data_path}")
    
    # Execução da análise
    print("Executando análise completa...")
    
    try:
        analyzer = CellularMicroenvironmentAnalyzer(data_path)
        use_alpha_shape = not args.no_alpha_shape
        include_voronoi = not args.no_voronoi
        composition_df = analyzer.run_complete_analysis(
            outputs_dir, use_alpha_shape, args.alpha_multiplier, include_voronoi
        )
        
        print("\nPIPELINE CONCLUÍDO COM SUCESSO!")
        print("=" * 60)
        print(f"Arquivos gerados em: {outputs_dir}")
        print("- malha_delaunay.png: Visualização da triangulação")
        print("- composicao_vizinhanca.png: Gráfico de composição")
        print("- composicao_vizinhanca.csv: Tabela de resultados")
        
        if include_voronoi:
            print("- nicho_morfometrico.png: Análise morfométrica Voronoi")
            print("- diagrama_voronoi.png: Visualização do diagrama Voronoi (todas as células)")
            print("- territorios_voronoi.png: Territórios coloridos por tipo celular")
            print("- metricas_voronoi.csv: Métricas morfométricas detalhadas")
        
        if not args.data_path:
            print("- dataset_simulado.png: Visualização dos dados")
        
        print(f"\nResumo da análise:")
        print(f"- Células analisadas: {len(analyzer.df)}")
        print(f"- Tipos de células: {len(analyzer.df['cell_type'].unique())}")
        print(f"- Triângulos na malha: {len(analyzer.delaunay.simplices)}")
        print(f"- Conexões de vizinhança: {sum(len(v) for v in analyzer.neighbor_graph.values()) // 2}")
        
        if include_voronoi and hasattr(analyzer, 'voronoi_metrics'):
            valid_territories = len(analyzer.df.dropna(subset=['voronoi_area']))
            print(f"- Territórios Voronoi válidos: {valid_territories}")
            print(f"- Células na borda (sem território): {len(analyzer.df) - valid_territories}")
        
        return 0
        
    except Exception as e:
        print(f"ERRO durante a análise: {e}")
        return 1

if __name__ == "__main__":
    exit_code = main()
    sys.exit(exit_code)
