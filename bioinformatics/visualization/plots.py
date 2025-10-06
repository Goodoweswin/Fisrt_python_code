"""
Visualization Tools for Bioinformatics Data

This module provides comprehensive visualization functions for genomic expression data analysis.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from typing import Dict, List, Tuple, Optional, Union
import logging

# Set up plotting style
plt.style.use('default')
sns.set_palette("husl")

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class BioinformaticsPlotter:
    """
    A comprehensive visualization class for bioinformatics data.
    
    Provides methods for:
    - Quality control plots
    - Expression distribution plots
    - Differential expression visualization
    - Clustering and PCA plots
    - Correlation heatmaps
    """
    
    def __init__(self, figsize: Tuple[int, int] = (10, 8)):
        """
        Initialize the plotter.
        
        Args:
            figsize (Tuple[int, int]): Default figure size
        """
        self.figsize = figsize
        self.color_palette = sns.color_palette("husl", 10)
        
        logger.info("Bioinformatics Plotter initialized")
    
    def expression_distribution(self, data: pd.DataFrame, 
                              plot_type: str = 'histogram',
                              sample_subset: Optional[List[str]] = None,
                              save_path: Optional[str] = None) -> plt.Figure:
        """
        Plot expression distribution across samples.
        
        Args:
            data (pd.DataFrame): Expression data
            plot_type (str): Type of plot ('histogram', 'boxplot', 'violin')
            sample_subset (List[str], optional): Subset of samples to plot
            save_path (str, optional): Path to save the plot
            
        Returns:
            plt.Figure: The created figure
        """
        if sample_subset:
            data = data[sample_subset]
        
        fig, ax = plt.subplots(figsize=self.figsize)
        
        if plot_type == 'histogram':
            # Plot histogram of all expression values
            all_values = data.values.flatten()
            all_values = all_values[~np.isnan(all_values)]  # Remove NaN values
            
            ax.hist(all_values, bins=50, alpha=0.7, edgecolor='black')
            ax.set_xlabel('Expression Level')
            ax.set_ylabel('Frequency')
            ax.set_title('Distribution of Expression Values')
            
        elif plot_type == 'boxplot':
            # Boxplot for each sample
            data_melted = data.melt(var_name='Sample', value_name='Expression')
            sns.boxplot(data=data_melted, x='Sample', y='Expression', ax=ax)
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')
            ax.set_title('Expression Distribution by Sample')
            
        elif plot_type == 'violin':
            # Violin plot for each sample
            data_melted = data.melt(var_name='Sample', value_name='Expression')
            sns.violinplot(data=data_melted, x='Sample', y='Expression', ax=ax)
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')
            ax.set_title('Expression Distribution by Sample (Violin Plot)')
        
        plt.tight_layout()
        
        if save_path:
            fig.savefig(save_path, dpi=300, bbox_inches='tight')
            logger.info(f"Expression distribution plot saved to {save_path}")
        
        return fig
    
    def correlation_heatmap(self, correlation_matrix: pd.DataFrame,
                           title: str = 'Sample Correlation Heatmap',
                           save_path: Optional[str] = None) -> plt.Figure:
        """
        Create a correlation heatmap.
        
        Args:
            correlation_matrix (pd.DataFrame): Correlation matrix
            title (str): Plot title
            save_path (str, optional): Path to save the plot
            
        Returns:
            plt.Figure: The created figure
        """
        fig, ax = plt.subplots(figsize=(12, 10))
        
        # Create heatmap
        sns.heatmap(correlation_matrix, 
                   annot=False,
                   cmap='coolwarm',
                   center=0,
                   square=True,
                   ax=ax,
                   cbar_kws={'label': 'Correlation Coefficient'})
        
        ax.set_title(title, fontsize=16, pad=20)
        plt.tight_layout()
        
        if save_path:
            fig.savefig(save_path, dpi=300, bbox_inches='tight')
            logger.info(f"Correlation heatmap saved to {save_path}")
        
        return fig
    
    def pca_plot(self, pca_data: pd.DataFrame,
                 explained_variance: np.ndarray,
                 components: Tuple[int, int] = (1, 2),
                 color_by: Optional[pd.Series] = None,
                 title: str = 'PCA Plot',
                 save_path: Optional[str] = None) -> plt.Figure:
        """
        Create a PCA scatter plot.
        
        Args:
            pca_data (pd.DataFrame): PCA coordinates
            explained_variance (np.ndarray): Explained variance ratios
            components (Tuple[int, int]): Which components to plot
            color_by (pd.Series, optional): Series to color points by
            title (str): Plot title
            save_path (str, optional): Path to save the plot
            
        Returns:
            plt.Figure: The created figure
        """
        fig, ax = plt.subplots(figsize=self.figsize)
        
        pc1, pc2 = components
        pc1_name = f'PC{pc1}'
        pc2_name = f'PC{pc2}'
        
        # Check if components exist
        if pc1_name not in pca_data.columns or pc2_name not in pca_data.columns:
            logger.error(f"Components {pc1_name} or {pc2_name} not found in PCA data")
            return fig
        
        x = pca_data[pc1_name]
        y = pca_data[pc2_name]
        
        if color_by is not None:
            # Colored scatter plot
            scatter = ax.scatter(x, y, c=color_by, cmap='viridis', alpha=0.7, s=50)
            plt.colorbar(scatter, ax=ax, label='Group')
        else:
            # Simple scatter plot
            ax.scatter(x, y, alpha=0.7, s=50)
        
        # Add labels
        variance1 = explained_variance[pc1-1] * 100
        variance2 = explained_variance[pc2-1] * 100
        
        ax.set_xlabel(f'{pc1_name} ({variance1:.1f}% variance)')
        ax.set_ylabel(f'{pc2_name} ({variance2:.1f}% variance)')
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            fig.savefig(save_path, dpi=300, bbox_inches='tight')
            logger.info(f"PCA plot saved to {save_path}")
        
        return fig
    
    def volcano_plot(self, de_results: pd.DataFrame,
                     p_threshold: float = 0.05,
                     fc_threshold: float = 1.0,
                     title: str = 'Volcano Plot',
                     save_path: Optional[str] = None) -> plt.Figure:
        """
        Create a volcano plot for differential expression results.
        
        Args:
            de_results (pd.DataFrame): Differential expression results
            p_threshold (float): P-value threshold for significance
            fc_threshold (float): Log2 fold change threshold
            title (str): Plot title
            save_path (str, optional): Path to save the plot
            
        Returns:
            plt.Figure: The created figure
        """
        fig, ax = plt.subplots(figsize=self.figsize)
        
        # Calculate -log10(p-value)
        neg_log_p = -np.log10(de_results['adjusted_p_value'])
        log2_fc = de_results['log2_fold_change']
        
        # Define significance categories
        up_regulated = ((de_results['adjusted_p_value'] < p_threshold) & 
                       (de_results['log2_fold_change'] > fc_threshold))
        down_regulated = ((de_results['adjusted_p_value'] < p_threshold) & 
                         (de_results['log2_fold_change'] < -fc_threshold))
        not_significant = ~(up_regulated | down_regulated)
        
        # Plot points
        ax.scatter(log2_fc[not_significant], neg_log_p[not_significant], 
                  c='gray', alpha=0.6, s=20, label='Not Significant')
        ax.scatter(log2_fc[up_regulated], neg_log_p[up_regulated], 
                  c='red', alpha=0.8, s=20, label='Up-regulated')
        ax.scatter(log2_fc[down_regulated], neg_log_p[down_regulated], 
                  c='blue', alpha=0.8, s=20, label='Down-regulated')
        
        # Add threshold lines
        ax.axhline(y=-np.log10(p_threshold), color='black', linestyle='--', alpha=0.5)
        ax.axvline(x=fc_threshold, color='black', linestyle='--', alpha=0.5)
        ax.axvline(x=-fc_threshold, color='black', linestyle='--', alpha=0.5)
        
        # Labels and formatting
        ax.set_xlabel('Log2 Fold Change')
        ax.set_ylabel('-Log10(Adjusted P-value)')
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            fig.savefig(save_path, dpi=300, bbox_inches='tight')
            logger.info(f"Volcano plot saved to {save_path}")
        
        return fig
    
    def heatmap(self, data: pd.DataFrame,
                title: str = 'Expression Heatmap',
                cluster_rows: bool = True,
                cluster_cols: bool = True,
                z_score: Optional[int] = None,
                save_path: Optional[str] = None) -> plt.Figure:
        """
        Create a heatmap of expression data.
        
        Args:
            data (pd.DataFrame): Expression data
            title (str): Plot title
            cluster_rows (bool): Whether to cluster rows
            cluster_cols (bool): Whether to cluster columns
            z_score (int, optional): Axis along which to calculate z-score (0=rows, 1=columns)
            save_path (str, optional): Path to save the plot
            
        Returns:
            plt.Figure: The created figure
        """
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Create clustermap
        g = sns.clustermap(data,
                          row_cluster=cluster_rows,
                          col_cluster=cluster_cols,
                          z_score=z_score,
                          cmap='RdBu_r',
                          center=0,
                          figsize=(12, 8),
                          cbar_kws={'label': 'Expression Level'})
        
        g.fig.suptitle(title, y=0.98)
        
        if save_path:
            g.savefig(save_path, dpi=300, bbox_inches='tight')
            logger.info(f"Heatmap saved to {save_path}")
        
        return g.fig
    
    def quality_control_plots(self, qc_results: Dict[str, any],
                             save_dir: Optional[str] = None) -> Dict[str, plt.Figure]:
        """
        Create comprehensive quality control plots.
        
        Args:
            qc_results (Dict[str, any]): QC results from QualityController
            save_dir (str, optional): Directory to save plots
            
        Returns:
            Dict[str, plt.Figure]: Dictionary of created figures
        """
        figures = {}
        
        # 1. Missing values plot
        if 'missing_analysis' in qc_results:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
            
            # Missing values per gene
            missing_genes = qc_results['missing_analysis']['missing_per_gene']
            ax1.hist(missing_genes, bins=30, alpha=0.7, color='skyblue', edgecolor='black')
            ax1.set_xlabel('Number of Missing Values')
            ax1.set_ylabel('Number of Genes')
            ax1.set_title('Missing Values per Gene')
            ax1.grid(True, alpha=0.3)
            
            # Missing values per sample
            missing_samples = qc_results['missing_analysis']['missing_per_sample']
            ax2.hist(missing_samples, bins=30, alpha=0.7, color='lightcoral', edgecolor='black')
            ax2.set_xlabel('Number of Missing Values')
            ax2.set_ylabel('Number of Samples')
            ax2.set_title('Missing Values per Sample')
            ax2.grid(True, alpha=0.3)
            
            plt.tight_layout()
            figures['missing_values'] = fig
            
            if save_dir:
                fig.savefig(f"{save_dir}/missing_values.png", dpi=300, bbox_inches='tight')
        
        # 2. Sample correlation distribution
        if 'correlation_analysis' in qc_results:
            fig, ax = plt.subplots(figsize=self.figsize)
            
            corr_matrix = qc_results['correlation_analysis']['correlation_matrix']
            # Get upper triangle values (excluding diagonal)
            mask = np.triu(np.ones_like(corr_matrix, dtype=bool), k=1)
            upper_triangle_values = corr_matrix.values[mask]
            
            ax.hist(upper_triangle_values, bins=30, alpha=0.7, color='green', edgecolor='black')
            ax.set_xlabel('Correlation Coefficient')
            ax.set_ylabel('Frequency')
            ax.set_title('Distribution of Sample-to-Sample Correlations')
            ax.axvline(x=upper_triangle_values.mean(), color='red', linestyle='--', 
                      label=f'Mean = {upper_triangle_values.mean():.3f}')
            ax.legend()
            ax.grid(True, alpha=0.3)
            
            plt.tight_layout()
            figures['correlation_distribution'] = fig
            
            if save_dir:
                fig.savefig(f"{save_dir}/correlation_distribution.png", dpi=300, bbox_inches='tight')
        
        # 3. PCA variance plot
        if 'pca_analysis' in qc_results:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
            
            explained_var = qc_results['pca_analysis']['explained_variance_ratio']
            cumulative_var = qc_results['pca_analysis']['cumulative_variance_ratio']
            
            # Individual variance
            components = range(1, len(explained_var) + 1)
            ax1.bar(components, explained_var * 100, alpha=0.7, color='steelblue')
            ax1.set_xlabel('Principal Component')
            ax1.set_ylabel('Explained Variance (%)')
            ax1.set_title('Variance Explained by Each Component')
            ax1.grid(True, alpha=0.3)
            
            # Cumulative variance
            ax2.plot(components, cumulative_var * 100, 'o-', color='darkred', linewidth=2, markersize=6)
            ax2.set_xlabel('Number of Components')
            ax2.set_ylabel('Cumulative Explained Variance (%)')
            ax2.set_title('Cumulative Variance Explained')
            ax2.grid(True, alpha=0.3)
            ax2.axhline(y=80, color='gray', linestyle='--', alpha=0.7, label='80% threshold')
            ax2.legend()
            
            plt.tight_layout()
            figures['pca_variance'] = fig
            
            if save_dir:
                fig.savefig(f"{save_dir}/pca_variance.png", dpi=300, bbox_inches='tight')
        
        logger.info(f"Created {len(figures)} quality control plots")
        return figures
    
    def interactive_pca_plot(self, pca_data: pd.DataFrame,
                           explained_variance: np.ndarray,
                           color_by: Optional[pd.Series] = None,
                           title: str = 'Interactive PCA Plot') -> go.Figure:
        """
        Create an interactive PCA plot using Plotly.
        
        Args:
            pca_data (pd.DataFrame): PCA coordinates
            explained_variance (np.ndarray): Explained variance ratios
            color_by (pd.Series, optional): Series to color points by
            title (str): Plot title
            
        Returns:
            go.Figure: Interactive Plotly figure
        """
        pc1_var = explained_variance[0] * 100
        pc2_var = explained_variance[1] * 100
        
        if color_by is not None:
            fig = px.scatter(
                x=pca_data['PC1'],
                y=pca_data['PC2'],
                color=color_by,
                hover_name=pca_data.index,
                title=title,
                labels={
                    'x': f'PC1 ({pc1_var:.1f}% variance)',
                    'y': f'PC2 ({pc2_var:.1f}% variance)'
                }
            )
        else:
            fig = px.scatter(
                x=pca_data['PC1'],
                y=pca_data['PC2'],
                hover_name=pca_data.index,
                title=title,
                labels={
                    'x': f'PC1 ({pc1_var:.1f}% variance)',
                    'y': f'PC2 ({pc2_var:.1f}% variance)'
                }
            )
        
        fig.update_layout(
            width=800,
            height=600,
            title_x=0.5
        )
        
        return fig