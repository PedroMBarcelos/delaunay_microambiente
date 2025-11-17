#!/usr/bin/env python3
"""
Testes do pipeline de análise de microambientes celulares.
"""

import sys
from pathlib import Path
import pandas as pd
import numpy as np

sys.path.append(str(Path(__file__).parent / 'src'))

from generate_data import generate_cellular_data
from microenvironment_analyzer import CellularMicroenvironmentAnalyzer

def test_data_generation():
    """Testa geração de dados simulados."""
    print("=== TESTE: Geração de Dados ===")
    
    df = generate_cellular_data(n_cells=100, random_state=42)
    
    print(f"Dataset gerado com {len(df)} células")
    print("Tipos únicos:", df['cell_type'].unique())
    
    required_cols = ['x_coordinate', 'y_coordinate', 'cell_type']
    assert all(col in df.columns for col in required_cols), "Colunas obrigatórias ausentes"
    assert df['x_coordinate'].between(0, 100).all(), "Coordenadas X fora do range"
    assert df['y_coordinate'].between(0, 100).all(), "Coordenadas Y fora do range"
    
    print("Teste de geração passou!")
    return df

def test_delaunay_analysis():
    """Testa análise de Delaunay."""
    print("\n=== TESTE: Análise de Delaunay ===")
    
    df = generate_cellular_data(n_cells=50, random_state=123)
    
    temp_path = Path(__file__).parent / 'temp_test.csv'
    df.to_csv(temp_path, index=False)
    
    try:
        analyzer = CellularMicroenvironmentAnalyzer(temp_path)
        analyzer.load_data()
        analyzer.compute_delaunay_triangulation()
        analyzer.build_neighbor_graph()
        analyzer.analyze_neighborhood_composition()
        
        assert analyzer.delaunay is not None, "Delaunay não foi computado"
        assert analyzer.neighbor_graph is not None, "Grafo não foi construído"
        assert analyzer.neighborhood_composition is not None, "Composição não foi analisada"
        
        n_cells = len(df)
        n_triangles = len(analyzer.delaunay.simplices)
        n_edges = sum(len(neighbors) for neighbors in analyzer.neighbor_graph.values()) // 2
        
        print(f"Células: {n_cells}, Triângulos: {n_triangles}, Arestas: {n_edges}")
        
        assert all(len(neighbors) > 0 for neighbors in analyzer.neighbor_graph.values()), "Células sem vizinhos"
        
        print("Teste de análise passou!")
        
    finally:
        if temp_path.exists():
            temp_path.unlink()

def test_composition_calculation():
    """Testa cálculo de composição."""
    print("\n=== TESTE: Cálculo de Composição ===")
    
    data = {
        'x_coordinate': [0, 1, 2, 3, 4, 5],
        'y_coordinate': [0, 0, 0, 1, 1, 1],
        'cell_type': ['A', 'A', 'B', 'B', 'A', 'B']
    }
    df = pd.DataFrame(data)
    
    temp_path = Path(__file__).parent / 'temp_composition.csv'
    df.to_csv(temp_path, index=False)
    
    try:
        analyzer = CellularMicroenvironmentAnalyzer(temp_path)
        analyzer.load_data()
        analyzer.compute_delaunay_triangulation()
        analyzer.build_neighbor_graph()
        analyzer.analyze_neighborhood_composition()
        
        composition_df = analyzer.calculate_average_composition()
        
        print("Composição calculada:")
        print(composition_df)
        
        assert 'A' in composition_df['Tipo_Central'].values, "Tipo A ausente"
        assert 'B' in composition_df['Tipo_Central'].values, "Tipo B ausente"
        
        for idx, row in composition_df.iterrows():
            total = sum(row[col] for col in row.index if col.startswith('Vizinho_'))
            assert 95 <= total <= 105, f"Proporções não somam ~100%: {total}"
        
        print("Teste de composição passou!")
        
    finally:
        if temp_path.exists():
            temp_path.unlink()

def test_edge_cases():
    """Testa casos extremos."""
    print("\n=== TESTE: Casos Extremos ===")
    
    # Teste com 3 pontos
    df_small = pd.DataFrame({
        'x_coordinate': [0, 1, 0.5],
        'y_coordinate': [0, 0, 1],
        'cell_type': ['A', 'B', 'A']
    })
    
    temp_path = Path(__file__).parent / 'temp_small.csv'
    df_small.to_csv(temp_path, index=False)
    
    try:
        analyzer = CellularMicroenvironmentAnalyzer(temp_path)
        analyzer.load_data()
        analyzer.compute_delaunay_triangulation()
        analyzer.build_neighbor_graph()
        
        assert len(analyzer.delaunay.simplices) == 1, "Deveria ter exatamente 1 triângulo"
        
        for neighbors in analyzer.neighbor_graph.values():
            assert len(neighbors) == 2, f"Cada ponto deveria ter 2 vizinhos"
        
        print("Teste com poucos pontos passou!")
        
    finally:
        if temp_path.exists():
            temp_path.unlink()

def performance_test():
    """Teste de performance."""
    print("\n=== TESTE: Performance ===")
    
    import time
    
    n_cells = 1000
    print(f"Testando com {n_cells} células...")
    
    start_time = time.time()
    
    df = generate_cellular_data(n_cells=n_cells, random_state=42)
    temp_path = Path(__file__).parent / 'temp_large.csv'
    df.to_csv(temp_path, index=False)
    
    try:
        analyzer = CellularMicroenvironmentAnalyzer(temp_path)
        analyzer.load_data()
        
        delaunay_start = time.time()
        analyzer.compute_delaunay_triangulation()
        delaunay_time = time.time() - delaunay_start
        
        graph_start = time.time()
        analyzer.build_neighbor_graph()
        graph_time = time.time() - graph_start
        
        analysis_start = time.time()
        analyzer.analyze_neighborhood_composition()
        analysis_time = time.time() - analysis_start
        
        total_time = time.time() - start_time
        
        print(f"Tempos para {n_cells} células:")
        print(f"- Delaunay: {delaunay_time:.3f}s")
        print(f"- Grafo: {graph_time:.3f}s")
        print(f"- Análise: {analysis_time:.3f}s")
        print(f"- Total: {total_time:.3f}s")
        
        assert total_time < 10, f"Muito lento: {total_time:.3f}s"
        
        print("Teste de performance passou!")
        
    finally:
        if temp_path.exists():
            temp_path.unlink()

def main():
    """Executa todos os testes."""
    print("EXECUTANDO TESTES DO PIPELINE")
    print("=" * 50)
    
    try:
        test_data_generation()
        test_delaunay_analysis()
        test_composition_calculation()
        test_edge_cases()
        performance_test()
        
        print("\n" + "=" * 50)
        print("TODOS OS TESTES PASSARAM!")
        
    except Exception as e:
        print(f"\nERRO NO TESTE: {e}")
        return 1
    
    return 0

if __name__ == "__main__":
    exit_code = main()
    sys.exit(exit_code)
