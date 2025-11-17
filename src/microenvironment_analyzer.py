#!/usr/bin/env python3
"""
Pipeline de análise de microambientes celulares via Delaunay.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial import Delaunay, Voronoi
from collections import defaultdict, Counter
from pathlib import Path
import warnings
import alphashape
from shapely.geometry import LineString, Point, Polygon
import matplotlib.patches as patches
from multiprocessing import Pool, cpu_count
from joblib import Parallel, delayed
from functools import partial
warnings.filterwarnings('ignore')

class CellularMicroenvironmentAnalyzer:
    """Analisador de microambientes celulares."""
    
    def __init__(self, data_path):
        self.data_path = data_path
        self.df = None
        self.coordinates = None
        self.delaunay = None
        self.neighbor_graph = None
        self.neighbor_graph_filtered = None
        self.alpha_shape = None
        self.alpha_value = None
        self.neighborhood_composition = None
        self.composition_summary = None
        
        # Voronoi (novo)
        self.voronoi = None
        self.voronoi_metrics = None
        
    def load_data(self):
        """Carrega dados do arquivo CSV."""
        print("Carregando dados...")
        
        self.df = pd.read_csv(self.data_path)
        
        # Verificar colunas obrigatórias com nomes alternativos
        # Mapear nomes de colunas alternativos
        col_mapping = {
            'x_coordinate': ['x_coordinate', 'x_centroid', 'x', 'X'],
            'y_coordinate': ['y_coordinate', 'y_centroid', 'y', 'Y'],
            'cell_type': ['cell_type', 'leiden', 'cluster', 'type']
        }
        
        actual_cols = {}
        for standard_name, alternatives in col_mapping.items():
            found_col = None
            for alt in alternatives:
                if alt in self.df.columns:
                    found_col = alt
                    break
            if found_col is None:
                raise ValueError(f"Nenhuma coluna encontrada para {standard_name}. Procuradas: {alternatives}")
            actual_cols[standard_name] = found_col
        
        # Renomear colunas para padronização
        rename_dict = {v: k for k, v in actual_cols.items()}
        self.df = self.df.rename(columns=rename_dict)
        
        self.coordinates = self.df[['x_coordinate', 'y_coordinate']].values
        
        print(f"Dados carregados com sucesso:")
        print(f"- Total de células: {len(self.df)}")
        print(f"- Tipos de células: {list(self.df['cell_type'].unique())}")
        print("- Distribuição por tipo:")
        for cell_type, count in self.df['cell_type'].value_counts().items():
            print(f"  {cell_type}: {count} ({count/len(self.df)*100:.1f}%)")
        
        return self.df
    
    def compute_delaunay_triangulation(self):
        """Computa a triangulação de Delaunay."""
        print("\nComputando triangulação de Delaunay...")
        
        self.delaunay = Delaunay(self.coordinates)
        
        print(f"Triangulação concluída:")
        print(f"- Número de triângulos: {len(self.delaunay.simplices)}")
        print(f"- Número de pontos: {len(self.delaunay.points)}")
        
        return self.delaunay
    
    def build_neighbor_graph(self):
        """Constrói o grafo de vizinhança."""
        print("\nConstruindo grafo de vizinhança...")
        
        if self.delaunay is None:
            raise ValueError("Triangulação deve ser computada primeiro!")
        
        self.neighbor_graph = defaultdict(set)
        
        # Iterar pelos triângulos
        for triangle in self.delaunay.simplices:
            idx1, idx2, idx3 = triangle
            
            # Adicionar arestas bidirecionais
            self.neighbor_graph[idx1].add(idx2)
            self.neighbor_graph[idx1].add(idx3)
            self.neighbor_graph[idx2].add(idx1)
            self.neighbor_graph[idx2].add(idx3)
            self.neighbor_graph[idx3].add(idx1)
            self.neighbor_graph[idx3].add(idx2)
        
        # Converter para listas
        self.neighbor_graph = {k: list(v) for k, v in self.neighbor_graph.items()}
        
        total_edges = sum(len(neighbors) for neighbors in self.neighbor_graph.values()) // 2
        avg_degree = np.mean([len(neighbors) for neighbors in self.neighbor_graph.values()])
        
        print(f"Grafo de vizinhança construído:")
        print(f"- Número de nós: {len(self.neighbor_graph)}")
        print(f"- Número total de arestas: {total_edges}")
        print(f"- Grau médio: {avg_degree:.2f}")
        
        return self.neighbor_graph
    
    def calculate_optimal_alpha(self, alpha_multiplier=2.0):
        """Calcula valor ótimo de alpha baseado nas distâncias das arestas."""
        print("\nCalculando parâmetro alpha ótimo...")
        
        if self.neighbor_graph is None:
            raise ValueError("Grafo deve ser construído primeiro!")
        
        # Calcular comprimentos de todas as arestas
        edge_lengths = []
        for cell_idx, neighbors in self.neighbor_graph.items():
            cell_coord = self.coordinates[cell_idx]
            for neighbor_idx in neighbors:
                if neighbor_idx > cell_idx:  # Evitar duplicatas
                    neighbor_coord = self.coordinates[neighbor_idx]
                    length = np.linalg.norm(cell_coord - neighbor_coord)
                    edge_lengths.append(length)
        
        edge_lengths = np.array(edge_lengths)
        
        # Calcular estatísticas
        median_length = np.median(edge_lengths)
        p95_length = np.percentile(edge_lengths, 95)
        mean_length = np.mean(edge_lengths)
        
        print(f"Estatísticas das arestas:")
        print(f"- Comprimento mediano: {median_length:.2f}")
        print(f"- Comprimento médio: {mean_length:.2f}")
        print(f"- Percentil 95: {p95_length:.2f}")
        
        # Calcular alpha para biblioteca alphashape
        # alpha_shape usa 1/raio, então invertemos
        radius = alpha_multiplier * median_length
        self.alpha_value = 1.0 / radius
        
        print(f"- Raio calculado: {radius:.2f}")
        print(f"- Alpha para biblioteca: {self.alpha_value:.6f}")
        
        return self.alpha_value
    
    def compute_alpha_shape(self, alpha_multiplier=2.0):
        """Computa Alpha-Shape para definir limites do tecido."""
        print("\nComputando Alpha-Shape...")
        
        if self.coordinates is None:
            raise ValueError("Coordenadas devem ser carregadas primeiro!")
        
        # Calcular alpha ótimo se não foi definido
        if self.alpha_value is None:
            self.calculate_optimal_alpha(alpha_multiplier)
        
        try:
            # Calcular alpha-shape
            self.alpha_shape = alphashape.alphashape(self.coordinates, self.alpha_value)
            
            print(f"Alpha-Shape computada:")
            print(f"- Tipo: {type(self.alpha_shape).__name__}")
            
            if hasattr(self.alpha_shape, 'area'):
                print(f"- Área: {self.alpha_shape.area:.2f}")
            
            return self.alpha_shape
            
        except Exception as e:
            print(f"Erro ao calcular Alpha-Shape: {e}")
            print("Tentando com alpha automático...")
            
            # Fallback: usar alpha automático
            try:
                self.alpha_shape = alphashape.alphashape(self.coordinates)
                print("Alpha-Shape calculada com valor automático")
                return self.alpha_shape
            except Exception as e2:
                print(f"Erro com alpha automático: {e2}")
                return None
    
    def filter_edges_with_alpha_shape(self, use_centroid=True):
        """Filtra arestas usando Alpha-Shape para remover conexões irreais."""
        print("\nFiltrando arestas com Alpha-Shape...")
        
        if self.alpha_shape is None:
            self.compute_alpha_shape()
        
        if self.alpha_shape is None:
            print("AVISO: Alpha-Shape não pôde ser calculada. Usando grafo completo.")
            self.neighbor_graph_filtered = self.neighbor_graph.copy()
            return self.neighbor_graph_filtered
        
        # Filtrar arestas
        filtered_graph = defaultdict(list)
        total_edges = sum(len(neighbors) for neighbors in self.neighbor_graph.values()) // 2
        valid_edges = 0
        invalid_edges = 0
        
        for cell_idx, neighbors in self.neighbor_graph.items():
            cell_coord = self.coordinates[cell_idx]
            
            for neighbor_idx in neighbors:
                if neighbor_idx > cell_idx:  # Processar cada aresta apenas uma vez
                    neighbor_coord = self.coordinates[neighbor_idx]
                    
                    # Criar linha da aresta
                    edge_line = LineString([cell_coord, neighbor_coord])
                    
                    # Verificar se aresta está dentro da alpha-shape
                    try:
                        if use_centroid:
                            # Método rápido: verificar apenas o ponto médio
                            is_valid = self.alpha_shape.contains(edge_line.centroid)
                        else:
                            # Método completo: verificar a linha inteira
                            is_valid = self.alpha_shape.contains(edge_line)
                        
                        if is_valid:
                            filtered_graph[cell_idx].append(neighbor_idx)
                            filtered_graph[neighbor_idx].append(cell_idx)
                            valid_edges += 1
                        else:
                            invalid_edges += 1
                            
                    except Exception as e:
                        # Em caso de erro, manter a aresta
                        filtered_graph[cell_idx].append(neighbor_idx)
                        filtered_graph[neighbor_idx].append(cell_idx)
                        valid_edges += 1
        
        # Converter para dict normal
        self.neighbor_graph_filtered = {k: list(v) for k, v in filtered_graph.items()}
        
        # Estatísticas da filtragem
        filtered_total = sum(len(neighbors) for neighbors in self.neighbor_graph_filtered.values()) // 2
        reduction_percent = ((total_edges - filtered_total) / total_edges) * 100
        
        print(f"Filtragem concluída:")
        print(f"- Arestas originais: {total_edges}")
        print(f"- Arestas válidas: {filtered_total}")
        print(f"- Arestas removidas: {total_edges - filtered_total} ({reduction_percent:.1f}%)")
        
        return self.neighbor_graph_filtered
    
    def _analyze_cell_neighborhood(self, cell_idx, graph, cell_types):
        """Analisa a vizinhança de uma única célula (para paralelização)."""
        # Suportar tanto NetworkX graph quanto dict
        if hasattr(graph, 'nodes'):
            # NetworkX graph
            neighbors = list(graph[cell_idx])
        else:
            # Dict format
            neighbors = graph.get(cell_idx, [])
            
        if not neighbors:
            return None
            
        neighbor_types = [cell_types[neighbor] for neighbor in neighbors]
        neighbor_composition = Counter(neighbor_types)
        total_neighbors = sum(neighbor_composition.values())
        
        # Converter para porcentagens
        neighbor_percentages = {
            neighbor_type: (count / total_neighbors) * 100
            for neighbor_type, count in neighbor_composition.items()
        }
        
        central_cell_type = cell_types[cell_idx]
        
        return {
            'cell_idx': cell_idx,
            'central_type': central_cell_type,
            'neighbor_composition': neighbor_percentages,
            'total_neighbors': total_neighbors
        }
    
    def analyze_neighborhood_composition(self, use_filtered=True, n_jobs=-1):
        """Analisa a composição de vizinhança com paralelização."""
        print("\nAnalisando composição de vizinhança...")
        
        # Escolher qual grafo usar
        if use_filtered and hasattr(self, 'neighbor_graph_filtered'):
            graph = self.neighbor_graph_filtered
            print("Usando grafo filtrado por Alpha-Shape")
        else:
            graph = self.neighbor_graph
            print("Usando grafo Delaunay completo")
        
        # Mapear índices para tipos celulares
        cell_types = {i: self.df.iloc[i]['cell_type'] for i in range(len(self.df))}
        
        # Determinar número de jobs
        if n_jobs == -1:
            n_jobs = min(cpu_count(), 8)  # Limitar a 8 cores para evitar sobrecarga
        
        print(f"Usando {n_jobs} processos paralelos para análise...")
        
        # Análise paralela
        if hasattr(graph, 'nodes'):
            cell_indices = list(graph.nodes())
        else:
            cell_indices = list(graph.keys())
        
        # Criar função parcial com parâmetros fixos
        analyze_func = partial(self._analyze_cell_neighborhood, 
                              graph=graph, cell_types=cell_types)
        
        # Executar em paralelo
        compositions = Parallel(n_jobs=n_jobs, backend='threading')(
            delayed(analyze_func)(cell_idx) for cell_idx in cell_indices
        )
        
        # Filtrar resultados None
        compositions = [comp for comp in compositions if comp is not None]
        
        print(f"Análise concluída para {len(compositions)} células")
        
        # Organizar dados por tipo central
        composition_by_type = defaultdict(list)
        for comp in compositions:
            # Garantir que todos os tipos sejam strings consistentes
            central_type = str(comp['central_type'])
            # Se for numérico, tentar converter para int primeiro para remover decimais
            try:
                central_type = str(int(float(central_type)))
            except (ValueError, TypeError):
                pass  # Manter como string se não for numérico
                
            # Converter chaves do neighbor_composition para string também
            neighbor_comp_str = {}
            for k, v in comp['neighbor_composition'].items():
                try:
                    neighbor_key = str(int(float(k)))
                except (ValueError, TypeError):
                    neighbor_key = str(k)
                neighbor_comp_str[neighbor_key] = v
                
            composition_by_type[central_type].append(neighbor_comp_str)
        
        # Calcular médias por tipo
        all_cell_types = []
        for t in self.df['cell_type'].unique():
            try:
                all_cell_types.append(str(int(float(t))))
            except (ValueError, TypeError):
                all_cell_types.append(str(t))
        all_cell_types = sorted(list(set(all_cell_types)))
        summary = {}
        
        for central_type in all_cell_types:
            if central_type not in composition_by_type:
                continue
                
            # Calcular média das composições
            avg_composition = {}
            for neighbor_type in all_cell_types:
                percentages = []
                for comp in composition_by_type[central_type]:
                    percentages.append(comp.get(neighbor_type, 0))
                avg_composition[f'Vizinho_{neighbor_type}_%'] = np.mean(percentages)
            
            summary[central_type] = avg_composition
        
        self.composition_summary = summary
        return summary
    
    def compute_voronoi_diagram(self):
        """Computa o diagrama de Voronoi e calcula métricas morfométricas."""
        print("\nComputando diagrama de Voronoi...")
        
        # Calcular Voronoi
        self.voronoi = Voronoi(self.coordinates)
        print(f"Diagrama concluído:")
        print(f"- Número de regiões: {len(self.voronoi.regions)}")
        print(f"- Número de vértices: {len(self.voronoi.vertices)}")
        
        return self.voronoi
    
    def compute_alpha_constrained_voronoi(self):
        """Computa Voronoi restrito pelos limites do Alpha-Shape."""
        if self.voronoi is None:
            raise ValueError("Execute compute_voronoi_diagram primeiro")
        if self.alpha_shape is None:
            raise ValueError("Execute compute_alpha_shape primeiro")
        
        print("\nRestringindo Voronoi pelos limites do Alpha-Shape...")
        
        from shapely.geometry import Point
        
        # Verificar quais células estão dentro do Alpha-Shape
        cells_in_tissue = []
        for i, coord in enumerate(self.coordinates):
            point = Point(coord[0], coord[1])
            if self.alpha_shape.contains(point) or self.alpha_shape.touches(point):
                cells_in_tissue.append(i)
        
        print(f"Células dentro do tecido (Alpha-Shape): {len(cells_in_tissue)}")
        print(f"Células filtradas (fora do tecido): {len(self.coordinates) - len(cells_in_tissue)}")
        
        # Marcar regiões válidas para cálculo de métricas
        self.alpha_constrained_regions = set()
        for cell_idx in cells_in_tissue:
            region_idx = self.voronoi.point_region[cell_idx]
            self.alpha_constrained_regions.add(region_idx)
        
        return cells_in_tissue
    
    def calculate_voronoi_metrics(self, use_alpha_constraint=True):
        """Calcula métricas morfométricas dos territórios de Voronoi."""
        if self.voronoi is None:
            raise ValueError("Execute compute_voronoi_diagram primeiro")
        
        print("\nCalculando métricas morfométricas de Voronoi...")
        
        # Verificar se deve usar constrain do Alpha-Shape
        if use_alpha_constraint and hasattr(self, 'alpha_shape') and self.alpha_shape is not None:
            if not hasattr(self, 'alpha_constrained_regions'):
                self.compute_alpha_constrained_voronoi()
            print("Usando restrição Alpha-Shape para Voronoi")
        else:
            print("Calculando Voronoi sem restrição Alpha-Shape")
            use_alpha_constraint = False
        
        lista_metricas = []
        vertices_voronoi = self.voronoi.vertices
        territories_rejected = 0
        
        # Processar cada célula
        for i_ponto, i_regiao in enumerate(self.voronoi.point_region):
            # Obter índices dos vértices da região
            indices_vertices_regiao = self.voronoi.regions[i_regiao]
            
            # Filtros de validade
            is_finite = -1 not in indices_vertices_regiao and len(indices_vertices_regiao) > 0
            is_in_tissue = True
            
            # Aplicar filtro Alpha-Shape se habilitado
            if use_alpha_constraint:
                is_in_tissue = i_regiao in self.alpha_constrained_regions
                if not is_in_tissue:
                    territories_rejected += 1
            
            if is_finite and is_in_tissue:
                try:
                    # Obter coordenadas dos vértices
                    coords_vertices = vertices_voronoi[indices_vertices_regiao]
                    
                    # Criar polígono com Shapely
                    poligono = Polygon(coords_vertices)
                    
                    # Se usando Alpha-Shape, intersectar com os limites do tecido
                    if use_alpha_constraint:
                        try:
                            # Intersectar polígono Voronoi com Alpha-Shape
                            poligono_restrito = poligono.intersection(self.alpha_shape)
                            
                            # Usar apenas se a intersecção for um polígono válido
                            if hasattr(poligono_restrito, 'area') and poligono_restrito.area > 0:
                                poligono = poligono_restrito
                            else:
                                continue  # Pular se intersecção inválida
                        except:
                            # Se intersecção falhar, usar polígono original
                            pass
                    
                    # Calcular métricas
                    area = poligono.area
                    perimetro = poligono.length
                    
                    # Circularidade (Quociente Isoperimétrico)
                    if perimetro == 0:
                        circularidade = np.nan
                    else:
                        circularidade = (4 * np.pi * area) / (perimetro**2)
                    
                    # Número de vizinhos (vértices do polígono original)
                    num_vizinhos = len(indices_vertices_regiao)
                    
                    # Armazenar resultados
                    lista_metricas.append({
                        'cell_index': i_ponto,
                        'voronoi_area': area,
                        'voronoi_perimeter': perimetro,
                        'voronoi_circularity': circularidade,
                        'voronoi_neighbors': num_vizinhos
                    })
                    
                except Exception as e:
                    territories_rejected += 1
                    # print(f"Erro ao processar polígono para célula {i_ponto}: {e}")
        
        print(f"Métricas calculadas para {len(lista_metricas)} células válidas.")
        if use_alpha_constraint:
            print(f"Territórios rejeitados (fora do tecido): {territories_rejected}")
        
        # Criar DataFrame e anexar ao dados originais
        df_morfometrico = pd.DataFrame(lista_metricas)
        df_morfometrico.set_index('cell_index', inplace=True)
        
        # Fazer join com dados originais
        self.df = self.df.join(df_morfometrico, how='left')
        self.voronoi_metrics = df_morfometrico
        
        return self.voronoi_metrics
    
    def calculate_average_composition(self):
        """Calcula a composição média por tipo de célula."""
        if self.neighborhood_composition is None:
            raise ValueError("Composição deve ser analisada primeiro!")
        
        composition_by_type = defaultdict(list)
        
        for cell_data in self.neighborhood_composition.values():
            central_type = cell_data['central_type']
            proportions = cell_data['neighbor_proportions']
            composition_by_type[central_type].append(proportions)
        
        all_cell_types = list(self.df['cell_type'].unique())
        composition_matrix = []
        
        for central_type in all_cell_types:
            row = {'Tipo_Central': central_type}
            
            if central_type in composition_by_type:
                all_proportions = composition_by_type[central_type]
                
                for neighbor_type in all_cell_types:
                    proportions = [props.get(neighbor_type, 0) for props in all_proportions]
                    avg_proportion = np.mean(proportions)
                    row[f'Vizinho_{neighbor_type}_%'] = round(avg_proportion * 100, 1)
            else:
                for neighbor_type in all_cell_types:
                    row[f'Vizinho_{neighbor_type}_%'] = 0.0
            
            composition_matrix.append(row)
        
        return pd.DataFrame(composition_matrix)
    
    def visualize_mesh(self, output_path):
        """Cria visualização da malha de Delaunay."""
        print("Gerando visualização da malha...")
        
        fig, ax = plt.subplots(1, 1, figsize=(12, 10))
        
        # Definir cores para tipos celulares comuns
        default_colors = ['#d62728', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', 
                         '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
                         '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5']
        
        colors = {}
        cell_types = sorted(self.df['cell_type'].unique())
        for i, cell_type in enumerate(cell_types):
            colors[cell_type] = default_colors[i % len(default_colors)]
        
        # Adaptar tamanho dos pontos baseado na densidade
        n_cells = len(self.df)
        if n_cells > 10000:
            point_size = 1.0   # Muito pequeno para alta densidade
            edge_width = 0.0   # Sem bordas para alta densidade
            alpha = 0.6
        elif n_cells > 5000:
            point_size = 2.0   # Pequeno para densidade média-alta
            edge_width = 0.1
            alpha = 0.7
        elif n_cells > 1000:
            point_size = 5.0   # Médio para densidade média
            edge_width = 0.2
            alpha = 0.7
        else:
            point_size = 15.0  # Normal para baixa densidade
            edge_width = 0.3
            alpha = 0.7
        
        for cell_type in cell_types:
            mask = self.df['cell_type'] == cell_type
            coords = self.coordinates[mask]
            
            ax.scatter(coords[:, 0], coords[:, 1], 
                      c=colors[cell_type],
                      label=f'{cell_type} (n={np.sum(mask)})',
                      alpha=alpha, s=point_size, 
                      edgecolors='black' if edge_width > 0 else 'none', 
                      linewidths=edge_width)
        
        # Adaptar espessura da malha baseado na densidade
        if n_cells > 10000:
            mesh_alpha = 0.3    # Muito transparente para alta densidade
            mesh_width = 0.3    # Linhas muito finas
        elif n_cells > 5000:
            mesh_alpha = 0.3    # Transparente para densidade média-alta
            mesh_width = 0.4
        else:
            mesh_alpha = 0.3    # Normal para baixa densidade
            mesh_width = 0.5
        
        ax.triplot(self.coordinates[:, 0], self.coordinates[:, 1], 
                  self.delaunay.simplices, 
                  alpha=mesh_alpha, linewidth=mesh_width, color='gray')
        
        ax.set_xlabel('Coordenada X', fontsize=12)
        ax.set_ylabel('Coordenada Y', fontsize=12)
        ax.set_title('Malha de Delaunay - Microambientes Celulares', fontsize=14)
        ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
        ax.grid(True, alpha=0.3)
        ax.set_aspect('equal')
        
        plt.tight_layout()
        plt.savefig(output_path, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"Malha visualizada e salva em: {output_path}")
    
    def visualize_alpha_shape_filtering(self, output_path):
        """Visualiza o processo de filtragem com Alpha-Shape."""
        print("Gerando visualização da filtragem Alpha-Shape...")
        
        if self.alpha_shape is None:
            print("Alpha-Shape não foi calculada. Calculando agora...")
            self.compute_alpha_shape()
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8))
        
        # Definir cores para tipos celulares
        default_colors = ['#d62728', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', 
                         '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']
        
        colors = {}
        cell_types = sorted(self.df['cell_type'].unique())
        for i, cell_type in enumerate(cell_types):
            colors[cell_type] = default_colors[i % len(default_colors)]
        
        # Adaptar tamanho dos pontos baseado na densidade
        n_cells = len(self.df)
        if n_cells > 50000:
            point_size = 0.5
            alpha_points = 0.3
        elif n_cells > 20000:
            point_size = 1.0
            alpha_points = 0.4
        elif n_cells > 5000:
            point_size = 1.5
            alpha_points = 0.6
        else:
            point_size = 3.0
            alpha_points = 0.7
        
        # Plot 1: Delaunay original
        ax1.set_title('Grafo Delaunay Original', fontsize=14, fontweight='bold')
        
        for cell_type in cell_types:
            mask = self.df['cell_type'] == cell_type
            coords = self.coordinates[mask]
            ax1.scatter(coords[:, 0], coords[:, 1], 
                       c=colors[cell_type], s=point_size, alpha=alpha_points,
                       label=f'{cell_type}')
        
        # Desenhar TODAS as arestas originais - sem filtro
        if self.neighbor_graph is not None:
            # Ajustar estilo baseado na densidade
            if n_cells > 50000:
                edge_alpha = 0.08
                edge_width = 0.15
            elif n_cells > 20000:
                edge_alpha = 0.15
                edge_width = 0.2
            elif n_cells > 5000:
                edge_alpha = 0.25
                edge_width = 0.3
            else:
                edge_alpha = 0.4
                edge_width = 0.4
            
            print(f"Plotando todas as {sum(len(neighbors) for neighbors in self.neighbor_graph.values()) // 2} arestas originais...")
            
            for cell_idx, neighbors in self.neighbor_graph.items():
                cell_coord = self.coordinates[cell_idx]
                for neighbor_idx in neighbors:
                    if neighbor_idx > cell_idx:  # Evitar duplicatas
                        neighbor_coord = self.coordinates[neighbor_idx]
                        ax1.plot([cell_coord[0], neighbor_coord[0]], 
                                [cell_coord[1], neighbor_coord[1]], 
                                'k-', alpha=edge_alpha, linewidth=edge_width)
        
        ax1.set_xlabel('Coordenada X')
        ax1.set_ylabel('Coordenada Y')
        ax1.set_aspect('equal')
        
        # Plot 2: Com Alpha-Shape e filtragem
        ax2.set_title('Grafo Filtrado com Alpha-Shape', fontsize=14, fontweight='bold')
        
        for cell_type in cell_types:
            mask = self.df['cell_type'] == cell_type
            coords = self.coordinates[mask]
            ax2.scatter(coords[:, 0], coords[:, 1], 
                       c=colors[cell_type], s=point_size, alpha=alpha_points,
                       label=f'{cell_type}')
        
        # Desenhar Alpha-Shape
        if self.alpha_shape is not None:
            try:
                if hasattr(self.alpha_shape, 'exterior'):
                    # Polígono simples
                    x, y = self.alpha_shape.exterior.xy
                    ax2.fill(x, y, alpha=0.2, color='red', label='Alpha-Shape')
                    ax2.plot(x, y, 'r-', linewidth=2)
                elif hasattr(self.alpha_shape, 'geoms'):
                    # MultiPolygon
                    for geom in self.alpha_shape.geoms:
                        if hasattr(geom, 'exterior'):
                            x, y = geom.exterior.xy
                            ax2.fill(x, y, alpha=0.2, color='red')
                            ax2.plot(x, y, 'r-', linewidth=2)
            except Exception as e:
                print(f"Erro ao plotar Alpha-Shape: {e}")
        
        # Desenhar TODAS as arestas filtradas - sem filtro
        if self.neighbor_graph_filtered is not None:
            # Usar configurações similares mas com cores diferentes para destacar
            if n_cells > 50000:
                filtered_alpha = 0.2
                filtered_width = 0.25
            elif n_cells > 20000:
                filtered_alpha = 0.3
                filtered_width = 0.35
            elif n_cells > 5000:
                filtered_alpha = 0.5
                filtered_width = 0.4
            else:
                filtered_alpha = 0.7
                filtered_width = 0.5
            
            print(f"Plotando todas as {sum(len(neighbors) for neighbors in self.neighbor_graph_filtered.values()) // 2} arestas filtradas...")
            
            for cell_idx, neighbors in self.neighbor_graph_filtered.items():
                cell_coord = self.coordinates[cell_idx]
                for neighbor_idx in neighbors:
                    if neighbor_idx > cell_idx:  # Evitar duplicatas
                        neighbor_coord = self.coordinates[neighbor_idx]
                        ax2.plot([cell_coord[0], neighbor_coord[0]], 
                                [cell_coord[1], neighbor_coord[1]], 
                                'g-', alpha=filtered_alpha, linewidth=filtered_width)
        
        ax2.set_xlabel('Coordenada X')
        ax2.set_ylabel('Coordenada Y')
        ax2.set_aspect('equal')
        
        # Legenda apenas no primeiro subplot
        ax1.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=8)
        
        plt.tight_layout()
        plt.savefig(output_path, dpi=200, bbox_inches='tight')
        plt.close()
        
        print(f"Visualização de filtragem salva em: {output_path}")
    
    def visualize_composition(self, save_path='outputs/composicao_vizinhanca.png'):
        """Visualiza a composição de vizinhança como heatmap."""
        if not hasattr(self, 'composition_summary'):
            raise ValueError("Execute analyze_neighborhood_composition primeiro")
        
        # Preparar dados para heatmap
        cell_types = sorted(self.composition_summary.keys())
        n_types = len(cell_types)
        
        # Criar matriz para o heatmap
        heatmap_data = np.zeros((n_types, n_types))
        
        for i, central_type in enumerate(cell_types):
            for j, neighbor_type in enumerate(cell_types):
                col_name = f'Vizinho_{neighbor_type}_%'
                value = self.composition_summary[central_type].get(col_name, 0)
                heatmap_data[i, j] = value
        
        # Configurar o gráfico
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8))
        
        # Heatmap principal
        im = ax1.imshow(heatmap_data, cmap='YlOrRd', aspect='auto', vmin=0, vmax=100)
        
        # Configurar labels e ticks
        ax1.set_xticks(range(n_types))
        ax1.set_yticks(range(n_types))
        ax1.set_xticklabels(cell_types, rotation=45, ha='right')
        ax1.set_yticklabels(cell_types)
        ax1.set_xlabel('Tipo de Vizinho', fontsize=12)
        ax1.set_ylabel('Tipo de Célula Central', fontsize=12)
        ax1.set_title('Composição de Vizinhança - Heatmap (%)', fontsize=14, fontweight='bold')
        
        # Adicionar valores no heatmap
        for i in range(n_types):
            for j in range(n_types):
                value = heatmap_data[i, j]
                color = 'white' if value > 50 else 'black'
                ax1.text(j, i, f'{value:.1f}', ha='center', va='center', 
                        color=color, fontsize=8, fontweight='bold')
        
        # Colorbar
        cbar = plt.colorbar(im, ax=ax1, shrink=0.8)
        cbar.set_label('Porcentagem de Vizinhos (%)', fontsize=10)
        
        # Gráfico de barras para comparação (diagonal principal)
        diagonal_values = [heatmap_data[i, i] for i in range(n_types)]
        colors = plt.cm.Set3(np.linspace(0, 1, n_types))
        
        bars = ax2.bar(range(n_types), diagonal_values, color=colors, alpha=0.8)
        ax2.set_xlabel('Tipo Celular', fontsize=12)
        ax2.set_ylabel('Auto-associação (%)', fontsize=12)
        ax2.set_title('Tendência de Auto-associação', fontsize=14, fontweight='bold')
        ax2.set_xticks(range(n_types))
        ax2.set_xticklabels(cell_types, rotation=45, ha='right')
        ax2.grid(True, alpha=0.3)
        
        # Adicionar valores nas barras
        for bar, value in zip(bars, diagonal_values):
            height = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width()/2., height + 1,
                    f'{value:.1f}%', ha='center', va='bottom', fontweight='bold')
        
        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"Composição visualizada e salva em: {save_path}")
        
    def save_composition_table(self, output_path='outputs/composicao_vizinhanca.csv'):
        """Salva tabela de composição como CSV."""
        if not hasattr(self, 'composition_summary'):
            raise ValueError("Execute analyze_neighborhood_composition primeiro")
            
        # Converter summary para DataFrame
        rows = []
        for central_type, neighbor_data in self.composition_summary.items():
            row = {'Tipo_Central': central_type}
            row.update(neighbor_data)
            rows.append(row)
            
        df = pd.DataFrame(rows)
        df.to_csv(output_path, index=False)
        print(f"Tabela de composição salva em: {output_path}")
    
    def visualize_morphometric_niche(self, save_path='outputs/nicho_morfometrico.png'):
        """Visualiza o 'nicho morfométrico' - área vs circularidade por tipo celular."""
        if 'voronoi_area' not in self.df.columns:
            raise ValueError("Execute calculate_voronoi_metrics primeiro")
        
        # Filtrar células com métricas válidas
        df_plot = self.df.dropna(subset=['voronoi_area', 'voronoi_circularity']).copy()
        
        print(f"\nGerando gráfico de nicho morfométrico...")
        print(f"Células válidas para análise: {len(df_plot)}")
        
        # Configurar figura
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18, 8))
        
        # Gráfico 1: Scatter plot - Nicho morfométrico
        cell_types = sorted(df_plot['cell_type'].astype(str).unique())
        colors = plt.cm.Set3(np.linspace(0, 1, len(cell_types)))
        
        for i, cell_type in enumerate(cell_types):
            subset = df_plot[df_plot['cell_type'].astype(str) == cell_type]
            ax1.scatter(subset['voronoi_area'], subset['voronoi_circularity'], 
                       alpha=0.6, s=30, color=colors[i], label=f'Tipo {cell_type}')
        
        ax1.set_xscale('log')
        ax1.set_xlabel('Área do Território Voronoi (log)', fontsize=12)
        ax1.set_ylabel('Circularidade', fontsize=12)
        ax1.set_title('Nicho Morfométrico por Tipo Celular', fontsize=14, fontweight='bold')
        ax1.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
        ax1.grid(True, alpha=0.3)
        
        # Gráfico 2: Violin plot - Distribuição de áreas
        df_plot_melted = df_plot[['cell_type', 'voronoi_area']].copy()
        df_plot_melted['cell_type_str'] = df_plot_melted['cell_type'].astype(str)
        
        sns.violinplot(data=df_plot_melted, x='cell_type_str', y='voronoi_area', ax=ax2)
        ax2.set_yscale('log')
        ax2.set_xlabel('Tipo Celular', fontsize=12)
        ax2.set_ylabel('Área do Território (log)', fontsize=12)
        ax2.set_title('Distribuição de Áreas por Tipo Celular', fontsize=14, fontweight='bold')
        ax2.tick_params(axis='x', rotation=45)
        
        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"Nicho morfométrico visualizado e salvo em: {save_path}")
    
    def visualize_voronoi_diagram(self, save_path='outputs/diagrama_voronoi.png'):
        """Visualiza o diagrama de Voronoi completo (todas as arestas)."""
        if self.voronoi is None:
            raise ValueError("Execute compute_voronoi_diagram primeiro")
        
        print(f"\nGerando visualização do diagrama de Voronoi...")
        print(f"Dataset: {len(self.coordinates)} células")
        
        # Usar todo o dataset - sem amostragem de células
        coords_full = self.coordinates
        vor_full = self.voronoi
        
        # Configurar figura
        fig, ax = plt.subplots(figsize=(15, 12))
        
        # NÃO plotar pontos - apenas polígonos para melhor visualização
        
        # Plotar TODAS as arestas do Voronoi - sem filtro
        finite_ridges = [ridge for ridge in vor_full.ridge_vertices if all(v >= 0 for v in ridge)]
        
        print(f"Plotando {len(finite_ridges)} arestas Voronoi (todas as arestas finitas)...")
        
        # Ajustar espessura e transparência baseado na densidade
        line_width = 0.3 if len(coords_full) > 20000 else 0.5
        line_alpha = 0.6 if len(coords_full) < 5000 else 0.4
        
        for ridge in finite_ridges:
            ax.plot(vor_full.vertices[ridge, 0], 
                   vor_full.vertices[ridge, 1], 
                   'k-', alpha=line_alpha, linewidth=line_width)
        
        # Configurações do gráfico
        ax.set_xlabel('Coordenada X', fontsize=12)
        ax.set_ylabel('Coordenada Y', fontsize=12)
        ax.set_title(f'Diagrama de Voronoi\\n{len(coords_full)} células, {len(finite_ridges)} arestas', 
                    fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        ax.set_aspect('equal')
        
        # Otimizar limites do plot
        margin = 0.02
        x_range = coords_full[:, 0].max() - coords_full[:, 0].min()
        y_range = coords_full[:, 1].max() - coords_full[:, 1].min()
        
        ax.set_xlim(coords_full[:, 0].min() - margin * x_range, 
                   coords_full[:, 0].max() + margin * x_range)
        ax.set_ylim(coords_full[:, 1].min() - margin * y_range, 
                   coords_full[:, 1].max() + margin * y_range)
        
        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"Diagrama de Voronoi completo salvo em: {save_path}")
    
    def visualize_voronoi_territories(self, save_path='outputs/territorios_voronoi.png', 
                                     use_alpha_constraint=True, plot_all_territories=False):
        """Visualiza territórios Voronoi preenchidos."""
        if self.voronoi is None:
            raise ValueError("Execute compute_voronoi_diagram primeiro")
        
        print(f"\nGerando visualização de territórios Voronoi...")
        print(f"Dataset: {len(self.coordinates)} células")
        print(f"Regiões Voronoi: {len(self.voronoi.regions)}")
        print(f"Point-region mapping: {len(self.voronoi.point_region)}")
        
        # Verificar se deve usar constrain do Alpha-Shape APENAS para filtrar células
        filter_cells_by_alpha = use_alpha_constraint and hasattr(self, 'alpha_shape') and self.alpha_shape is not None and not plot_all_territories
        
        if filter_cells_by_alpha:
            if not hasattr(self, 'alpha_constrained_regions'):
                self.compute_alpha_constrained_voronoi()
            print("Usando restrição Alpha-Shape para FILTRAR células fora do tecido")
        else:
            print("Plotando TODAS as células (Alpha-Shape usado apenas para cortar territórios gigantes)")
            filter_cells_by_alpha = False
        
        # Configurar figura
        fig, ax = plt.subplots(figsize=(15, 12))
        
        # Plotar Alpha-Shape como fundo se disponível
        if use_alpha_constraint and self.alpha_shape is not None:
            try:
                from matplotlib.patches import Polygon as MPLPolygon
                if hasattr(self.alpha_shape, 'geoms'):  # MultiPolygon
                    for geom in self.alpha_shape.geoms:
                        if hasattr(geom, 'exterior'):
                            coords = list(geom.exterior.coords)
                            tissue_patch = MPLPolygon(coords, closed=True, facecolor='lightgray', 
                                                    alpha=0.3, edgecolor='gray', linewidth=1)
                            ax.add_patch(tissue_patch)
                else:  # Single Polygon
                    coords = list(self.alpha_shape.exterior.coords)
                    tissue_patch = MPLPolygon(coords, closed=True, facecolor='lightgray', 
                                            alpha=0.3, edgecolor='gray', linewidth=1)
                    ax.add_patch(tissue_patch)
            except:
                print("Aviso: Não foi possível plotar Alpha-Shape de fundo")
        
        # Plotar territórios como polígonos preenchidos
        territories_plotted = 0
        territories_skipped_finite = 0
        territories_skipped_alpha = 0
        territories_failed = 0
        
        colors = plt.cm.Set3(np.linspace(0, 1, len(set(self.df['cell_type']))))
        cell_type_to_color = {ct: colors[i] for i, ct in enumerate(sorted(set(self.df['cell_type'])))}
        
        print(f"\nProcessando territórios:")
        
        for i_ponto, i_regiao in enumerate(self.voronoi.point_region):
            indices_vertices_regiao = self.voronoi.regions[i_regiao]
            
            # Diagnóstico: verificar se região é finita
            is_finite = -1 not in indices_vertices_regiao and len(indices_vertices_regiao) > 0
            if not is_finite:
                territories_skipped_finite += 1
                continue
            
            # Diagnóstico: verificar se está dentro do Alpha-Shape (se habilitado para filtro)
            is_in_tissue = True
            if filter_cells_by_alpha:
                is_in_tissue = i_regiao in self.alpha_constrained_regions
                if not is_in_tissue:
                    territories_skipped_alpha += 1
                    continue
            
            # Tentar plotar o território
            try:
                coords_vertices = self.voronoi.vertices[indices_vertices_regiao]
                if i_ponto < len(self.df):
                    cell_type = self.df.iloc[i_ponto]['cell_type']
                else:
                    # Célula fantasma - usar cor padrão
                    cell_type = list(cell_type_to_color.keys())[0]
                
                # Criar polígono base
                base_polygon = Polygon(coords_vertices)
                
                # SEMPRE intersectar com Alpha-Shape se disponível para evitar territórios gigantes
                if hasattr(self, 'alpha_shape') and self.alpha_shape is not None:
                    try:
                        intersected = base_polygon.intersection(self.alpha_shape)
                        if hasattr(intersected, 'area') and intersected.area > 0:
                            # Plotar polígono intersectado
                            if hasattr(intersected, 'geoms'):  # MultiPolygon
                                for geom in intersected.geoms:
                                    if hasattr(geom, 'exterior'):
                                        coords = list(geom.exterior.coords)
                                        polygon = patches.Polygon(coords, closed=True, 
                                                                facecolor=cell_type_to_color[cell_type], 
                                                                edgecolor='black', alpha=0.8, linewidth=0.2)
                                        ax.add_patch(polygon)
                            else:
                                coords = list(intersected.exterior.coords)
                                polygon = patches.Polygon(coords, closed=True, 
                                                        facecolor=cell_type_to_color[cell_type], 
                                                        edgecolor='black', alpha=0.8, linewidth=0.2)
                                ax.add_patch(polygon)
                            territories_plotted += 1
                        else:
                            territories_failed += 1
                    except:
                        # Se intersecção falhar, plotar polígono original (limitado)
                        polygon = patches.Polygon(coords_vertices, closed=True, 
                                                facecolor=cell_type_to_color[cell_type], 
                                                edgecolor='black', alpha=0.8, linewidth=0.2)
                        ax.add_patch(polygon)
                        territories_plotted += 1
                else:
                    # Se Alpha-Shape não disponível, plotar polígono original
                    polygon = patches.Polygon(coords_vertices, closed=True, 
                                            facecolor=cell_type_to_color[cell_type], 
                                            edgecolor='black', alpha=0.8, linewidth=0.2)
                    ax.add_patch(polygon)
                    territories_plotted += 1
                    
            except Exception as e:
                territories_failed += 1
                continue        # Relatório de diagnóstico
        print(f"Territórios processados:")
        print(f"- Plotados com sucesso: {territories_plotted}")
        print(f"- Rejeitados (infinitos): {territories_skipped_finite}")
        print(f"- Rejeitados (fora do tecido): {territories_skipped_alpha}")
        print(f"- Falharam na plotagem: {territories_failed}")
        total_processed = territories_plotted + territories_skipped_finite + territories_skipped_alpha + territories_failed
        print(f"- Total processado: {total_processed}")
        
        # NÃO plotar pontos - apenas polígonos para melhor visualização dos territórios
        # Criar legenda baseada nos tipos de células presentes
        legend_elements = []
        for cell_type in sorted(cell_type_to_color.keys()):
            legend_elements.append(plt.Rectangle((0,0),1,1, facecolor=cell_type_to_color[cell_type], 
                                               edgecolor='black', alpha=0.7, label=f'Tipo {cell_type}'))
        
        # Configurações do gráfico
        ax.set_xlabel('Coordenada X', fontsize=12)
        ax.set_ylabel('Coordenada Y', fontsize=12)
        title = f'Territórios Voronoi (Cortados por Alpha-Shape)'
        title += f'\n{territories_plotted} plotados, {territories_skipped_finite} infinitos, {territories_skipped_alpha} fora do tecido'
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.legend(handles=legend_elements, bbox_to_anchor=(1.05, 1), loc='upper left')
        ax.set_aspect('equal')
        
        # Otimizar limites do plot
        margin = 0.02
        x_range = self.coordinates[:, 0].max() - self.coordinates[:, 0].min()
        y_range = self.coordinates[:, 1].max() - self.coordinates[:, 1].min()
        
        ax.set_xlim(self.coordinates[:, 0].min() - margin * x_range, 
                   self.coordinates[:, 0].max() + margin * x_range)
        ax.set_ylim(self.coordinates[:, 1].min() - margin * y_range, 
                   self.coordinates[:, 1].max() + margin * y_range)
        
        plt.tight_layout()
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"Territórios Voronoi salvos em: {save_path}")
    
    def save_voronoi_metrics(self, output_path='outputs/metricas_voronoi.csv'):
        """Salva métricas morfométricas de Voronoi como CSV."""
        if 'voronoi_area' not in self.df.columns:
            raise ValueError("Execute calculate_voronoi_metrics primeiro")
        
        # Selecionar colunas relevantes
        voronoi_cols = ['x_coordinate', 'y_coordinate', 'cell_type', 
                       'voronoi_area', 'voronoi_perimeter', 
                       'voronoi_circularity', 'voronoi_neighbors']
        
        df_export = self.df[voronoi_cols].dropna(subset=['voronoi_area'])
        df_export.to_csv(output_path, index=False)
        
        print(f"Métricas de Voronoi salvas em: {output_path}")
        print(f"Células com territórios válidos: {len(df_export)}")
    
    def run_complete_analysis(self, output_dir, use_alpha_shape=True, alpha_multiplier=2.0, 
                             include_voronoi=True):
        """Executa análise completa do pipeline incluindo Voronoi."""
        print("=== INICIANDO ANÁLISE COMPLETA ===")
        
        self.load_data()
        self.compute_delaunay_triangulation()
        self.build_neighbor_graph()
        
        # Aplicar filtragem Alpha-Shape se solicitado
        if use_alpha_shape:
            self.compute_alpha_shape(alpha_multiplier)
            self.filter_edges_with_alpha_shape()
        
        # Análise de composição (agora com paralelização)
        self.analyze_neighborhood_composition(use_filtered=use_alpha_shape)
        
        # Análise morfométrica Voronoi
        if include_voronoi:
            self.compute_voronoi_diagram()
            # Calcular métricas com restrição Alpha-Shape se disponível
            use_alpha_constraint = use_alpha_shape and hasattr(self, 'alpha_shape')
            self.calculate_voronoi_metrics(use_alpha_constraint=use_alpha_constraint)
        
        output_dir = Path(output_dir)
        output_dir.mkdir(exist_ok=True)
        
        # Visualizações originais
        mesh_path = output_dir / 'malha_delaunay.png'
        self.visualize_mesh(mesh_path)
        
        composition_plot_path = output_dir / 'composicao_vizinhanca.png'
        self.visualize_composition(composition_plot_path)
        
        # Visualização do Alpha-Shape se aplicado
        if use_alpha_shape:
            alpha_plot_path = output_dir / 'alpha_shape_filtering.png'
            self.visualize_alpha_shape_filtering(alpha_plot_path)
        
        # Visualizações Voronoi
        if include_voronoi:
            morpho_plot_path = output_dir / 'nicho_morfometrico.png'
            self.visualize_morphometric_niche(morpho_plot_path)
            
            voronoi_plot_path = output_dir / 'diagrama_voronoi.png'
            self.visualize_voronoi_diagram(voronoi_plot_path)
            
            # Visualização adicional de territórios coloridos
            territories_path = output_dir / 'territorios_voronoi.png'
            self.visualize_voronoi_territories(territories_path, use_alpha_constraint=False, plot_all_territories=True)
            
            voronoi_metrics_path = output_dir / 'metricas_voronoi.csv'
            self.save_voronoi_metrics(voronoi_metrics_path)
        
        # Salvar tabelas
        table_path = output_dir / 'composicao_vizinhanca.csv'
        self.save_composition_table(table_path)
        
        print("\n=== ANÁLISE CONCLUÍDA ===")
        print(f"Resultados salvos em: {output_dir}")
        
        if use_alpha_shape:
            print(f"\nAnálise usando Alpha-Shape filtering:")
            print(f"- Alpha multiplier: {alpha_multiplier}")
            print(f"- Alpha value: {self.alpha_value:.6f}")
        
        if include_voronoi:
            valid_territories = len(self.df.dropna(subset=['voronoi_area']))
            print(f"\nAnálise morfométrica Voronoi:")
            print(f"- Territórios válidos: {valid_territories}")
            print(f"- Células na borda (filtradas): {len(self.df) - valid_territories}")
            
        return self.composition_summary
        
        if use_alpha_shape:
            print("\nAnálise usando Alpha-Shape filtering:")
            print(f"- Alpha multiplier: {alpha_multiplier}")
            if self.alpha_value:
                print(f"- Alpha value: {self.alpha_value:.6f}")
        
        print("\nComposição Média de Vizinhança:")
        print(composition_df.to_string(index=False))
        
        return composition_df

def main():
    """Executa análise com dados padrão."""
    project_root = Path(__file__).parent.parent
    data_path = project_root / 'data' / 'cells_simulated.csv'
    output_dir = project_root / 'outputs'
    
    if not data_path.exists():
        print(f"Arquivo de dados não encontrado: {data_path}")
        print("Execute primeiro generate_data.py")
        return
    
    analyzer = CellularMicroenvironmentAnalyzer(data_path)
    composition_df = analyzer.run_complete_analysis(output_dir)
    
    return analyzer, composition_df

if __name__ == "__main__":
    analyzer, composition_df = main()
