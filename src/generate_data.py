#!/usr/bin/env python3
"""
Gerador de dados simulados de células para análise de microambientes.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

def generate_cellular_data(n_cells=500, random_state=42):
    """
    Gera dados simulados de células com diferentes tipos e distribuições.
    
    Args:
        n_cells: Número total de células
        random_state: Semente para reprodutibilidade
    
    Returns:
        DataFrame com colunas x_coordinate, y_coordinate, cell_type
    """
    np.random.seed(random_state)
    
    cell_types = ['Tumor', 'T-cell', 'Macrófago', 'B-cell']
    proportions = [0.4, 0.25, 0.2, 0.15]
    
    n_per_type = np.random.multinomial(n_cells, proportions)
    
    cells_data = []
    
    for i, (cell_type, n) in enumerate(zip(cell_types, n_per_type)):
        if cell_type == 'Tumor':
            # Cluster central
            center_x, center_y = 50, 50
            x_coords = np.random.normal(center_x, 15, n)
            y_coords = np.random.normal(center_y, 15, n)
            
        elif cell_type == 'T-cell':
            # Distribuição próxima ao tumor
            x_coords = np.random.normal(50, 25, n)
            y_coords = np.random.normal(50, 25, n)
            
        elif cell_type == 'Macrófago':
            # Pequenos clusters
            n_clusters = max(1, n // 20)
            x_coords = []
            y_coords = []
            
            for cluster in range(n_clusters):
                cluster_size = n // n_clusters if cluster < n_clusters - 1 else n - len(x_coords)
                center_x = np.random.uniform(20, 80)
                center_y = np.random.uniform(20, 80)
                x_coords.extend(np.random.normal(center_x, 8, cluster_size))
                y_coords.extend(np.random.normal(center_y, 8, cluster_size))
                
        else:  # B-cell
            # Dispersas
            x_coords = np.random.uniform(10, 90, n)
            y_coords = np.random.uniform(10, 90, n)
        
        for x, y in zip(x_coords, y_coords):
            cells_data.append({
                'x_coordinate': max(0, min(100, x)),
                'y_coordinate': max(0, min(100, y)),
                'cell_type': cell_type,
                'cell_id': len(cells_data)
            })
    
    df = pd.DataFrame(cells_data)
    df = df.sample(frac=1, random_state=random_state).reset_index(drop=True)
    df['cell_id'] = range(len(df))
    
    return df

def visualize_simulated_data(df, output_path):
    """Cria visualização dos dados simulados."""
    plt.figure(figsize=(10, 8))
    
    colors = {'Tumor': 'red', 'T-cell': 'blue', 'Macrófago': 'green', 'B-cell': 'orange'}
    
    for cell_type in df['cell_type'].unique():
        data = df[df['cell_type'] == cell_type]
        plt.scatter(data['x_coordinate'], data['y_coordinate'], 
                   c=colors[cell_type], label=f'{cell_type} (n={len(data)})', 
                   alpha=0.6, s=30)
    
    plt.xlabel('Coordenada X')
    plt.ylabel('Coordenada Y')
    plt.title('Dataset Simulado de Células')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.axis('equal')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"Visualização salva em: {output_path}")

def main():
    """Gera e salva dados simulados."""
    project_root = Path(__file__).parent.parent
    data_dir = project_root / 'data'
    outputs_dir = project_root / 'outputs'
    
    data_dir.mkdir(exist_ok=True)
    outputs_dir.mkdir(exist_ok=True)
    
    print("Gerando dados simulados...")
    df = generate_cellular_data(n_cells=500, random_state=42)
    
    csv_path = data_dir / 'cells_simulated.csv'
    df.to_csv(csv_path, index=False)
    print(f"Dados salvos em: {csv_path}")
    
    viz_path = outputs_dir / 'dataset_simulado.png'
    visualize_simulated_data(df, viz_path)
    
    print("\n=== Estatísticas do Dataset ===")
    print(f"Total de células: {len(df)}")
    print("\nDistribuição por tipo:")
    print(df['cell_type'].value_counts().sort_index())
    
    print("\nPrimeiras 5 linhas:")
    print(df.head())

if __name__ == "__main__":
    main()
