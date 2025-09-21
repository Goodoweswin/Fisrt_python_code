"""
Statistical Analysis for Bioinformatics Data

This module provides comprehensive statistical analysis functions for genomic expression data.
"""

import pandas as pd
import numpy as np
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
import statsmodels.stats.multitest as multitest
from typing import Dict, List, Tuple, Optional, Union
import logging

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class StatisticalAnalyzer:
    """
    A comprehensive statistical analysis class for genomic expression data.
    
    Provides methods for:
    - Differential expression analysis
    - Clustering analysis
    - Dimensionality reduction
    - Pathway enrichment analysis
    - Statistical testing
    """
    
    def __init__(self, data: pd.DataFrame, metadata: Optional[pd.DataFrame] = None):
        """
        Initialize the statistical analyzer.
        
        Args:
            data (pd.DataFrame): Expression data with genes as rows and samples as columns
            metadata (pd.DataFrame, optional): Sample metadata
        """
        self.data = data.copy()
        self.metadata = metadata.copy() if metadata is not None else None
        self.results = {}
        
        logger.info(f"Statistical Analyzer initialized with data shape: {data.shape}")
        if metadata is not None:
            logger.info(f"Metadata available for {metadata.shape[0]} samples")
    
    def differential_expression(self, 
                              group1_samples: List[str], 
                              group2_samples: List[str],
                              test_method: str = 'ttest',
                              multiple_testing_correction: str = 'fdr_bh') -> pd.DataFrame:
        """
        Perform differential expression analysis between two groups.
        
        Args:
            group1_samples (List[str]): Sample names for group 1
            group2_samples (List[str]): Sample names for group 2
            test_method (str): Statistical test method ('ttest', 'mannwhitney')
            multiple_testing_correction (str): Multiple testing correction method
            
        Returns:
            pd.DataFrame: Differential expression results
        """
        # Check if samples exist in data
        available_samples = set(self.data.columns)
        group1_available = [s for s in group1_samples if s in available_samples]
        group2_available = [s for s in group2_samples if s in available_samples]
        
        if len(group1_available) == 0 or len(group2_available) == 0:
            logger.error("One or both groups have no available samples")
            return pd.DataFrame()
        
        logger.info(f"Performing differential expression analysis: {len(group1_available)} vs {len(group2_available)} samples")
        
        # Get expression data for each group
        group1_data = self.data[group1_available]
        group2_data = self.data[group2_available]
        
        results_list = []
        
        for gene in self.data.index:
            group1_values = group1_data.loc[gene].dropna()
            group2_values = group2_data.loc[gene].dropna()
            
            if len(group1_values) < 2 or len(group2_values) < 2:
                continue
            
            # Calculate fold change
            mean1 = group1_values.mean()
            mean2 = group2_values.mean()
            fold_change = mean2 / mean1 if mean1 != 0 else np.inf
            log2_fold_change = np.log2(fold_change) if fold_change > 0 and fold_change != np.inf else np.nan
            
            # Perform statistical test
            if test_method == 'ttest':
                statistic, p_value = stats.ttest_ind(group1_values, group2_values)
            elif test_method == 'mannwhitney':
                statistic, p_value = stats.mannwhitneyu(group1_values, group2_values, alternative='two-sided')
            else:
                logger.error(f"Unsupported test method: {test_method}")
                continue
            
            results_list.append({
                'gene': gene,
                'group1_mean': mean1,
                'group2_mean': mean2,
                'fold_change': fold_change,
                'log2_fold_change': log2_fold_change,
                'statistic': statistic,
                'p_value': p_value
            })
        
        # Create results DataFrame
        results_df = pd.DataFrame(results_list)
        results_df = results_df.set_index('gene')
        
        # Apply multiple testing correction
        if not results_df.empty:
            valid_pvalues = ~results_df['p_value'].isna()
            if valid_pvalues.sum() > 0:
                _, corrected_pvalues, _, _ = multitest.multipletests(
                    results_df.loc[valid_pvalues, 'p_value'], 
                    method=multiple_testing_correction
                )
                results_df.loc[valid_pvalues, 'adjusted_p_value'] = corrected_pvalues
                results_df.loc[~valid_pvalues, 'adjusted_p_value'] = np.nan
            
            # Add significance flag
            results_df['significant'] = (results_df['adjusted_p_value'] < 0.05) & (np.abs(results_df['log2_fold_change']) > 1)
            
            # Sort by adjusted p-value
            results_df = results_df.sort_values('adjusted_p_value')
        
        self.results['differential_expression'] = results_df
        logger.info(f"Differential expression analysis complete. Found {results_df['significant'].sum()} significantly DE genes")
        
        return results_df
    
    def clustering_analysis(self, 
                          n_clusters: int = 3, 
                          method: str = 'kmeans',
                          features: str = 'samples') -> Dict[str, any]:
        """
        Perform clustering analysis on samples or genes.
        
        Args:
            n_clusters (int): Number of clusters
            method (str): Clustering method ('kmeans')
            features (str): What to cluster ('samples' or 'genes')
            
        Returns:
            Dict[str, any]: Clustering results
        """
        # Prepare data
        if features == 'samples':
            # Cluster samples (transpose data)
            data_for_clustering = self.data.T.dropna(axis=1)
            feature_names = data_for_clustering.index.tolist()
        else:
            # Cluster genes
            data_for_clustering = self.data.dropna(axis=1)
            feature_names = data_for_clustering.index.tolist()
        
        if data_for_clustering.empty:
            logger.error("No data available for clustering after removing missing values")
            return {}
        
        # Standardize data
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(data_for_clustering)
        
        # Perform clustering
        if method == 'kmeans':
            clusterer = KMeans(n_clusters=n_clusters, random_state=42)
            cluster_labels = clusterer.fit_predict(data_scaled)
            
            # Calculate cluster centers in original space
            cluster_centers = scaler.inverse_transform(clusterer.cluster_centers_)
        else:
            logger.error(f"Unsupported clustering method: {method}")
            return {}
        
        # Create results
        cluster_results = {
            'method': method,
            'n_clusters': n_clusters,
            'features_clustered': features,
            'labels': dict(zip(feature_names, cluster_labels)),
            'cluster_centers': cluster_centers,
            'inertia': clusterer.inertia_ if hasattr(clusterer, 'inertia_') else None
        }
        
        # Add cluster membership DataFrame
        cluster_df = pd.DataFrame({
            'feature': feature_names,
            'cluster': cluster_labels
        })
        cluster_results['cluster_membership'] = cluster_df
        
        self.results[f'clustering_{features}'] = cluster_results
        logger.info(f"Clustering analysis complete for {features}. {n_clusters} clusters identified")
        
        return cluster_results
    
    def pca_analysis(self, n_components: int = 10, features: str = 'samples') -> Dict[str, any]:
        """
        Perform Principal Component Analysis.
        
        Args:
            n_components (int): Number of components to compute
            features (str): What to analyze ('samples' or 'genes')
            
        Returns:
            Dict[str, any]: PCA results
        """
        # Prepare data
        if features == 'samples':
            # PCA on samples
            data_for_pca = self.data.T.dropna(axis=1)
            feature_names = data_for_pca.index.tolist()
        else:
            # PCA on genes
            data_for_pca = self.data.dropna(axis=1)
            feature_names = data_for_pca.index.tolist()
        
        if data_for_pca.empty:
            logger.error("No data available for PCA after removing missing values")
            return {}
        
        # Standardize data
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(data_for_pca)
        
        # Perform PCA
        n_components = min(n_components, data_scaled.shape[0], data_scaled.shape[1])
        pca = PCA(n_components=n_components)
        pca_coordinates = pca.fit_transform(data_scaled)
        
        # Create component names
        component_names = [f'PC{i+1}' for i in range(pca.n_components_)]
        
        # Create PCA DataFrame
        pca_df = pd.DataFrame(pca_coordinates, index=feature_names, columns=component_names)
        
        # Get feature loadings
        loadings = pd.DataFrame(
            pca.components_.T,
            columns=component_names,
            index=data_for_pca.columns
        )
        
        pca_results = {
            'coordinates': pca_df,
            'loadings': loadings,
            'explained_variance_ratio': pca.explained_variance_ratio_,
            'cumulative_variance_ratio': np.cumsum(pca.explained_variance_ratio_),
            'n_components': pca.n_components_,
            'features_analyzed': features
        }
        
        self.results[f'pca_{features}'] = pca_results
        logger.info(f"PCA analysis complete for {features}. {n_components} components explain {pca.explained_variance_ratio_.sum():.1%} of variance")
        
        return pca_results
    
    def correlation_analysis(self, method: str = 'pearson') -> Dict[str, any]:
        """
        Perform correlation analysis between samples or genes.
        
        Args:
            method (str): Correlation method ('pearson', 'spearman', 'kendall')
            
        Returns:
            Dict[str, any]: Correlation analysis results
        """
        # Sample-to-sample correlation
        sample_corr = self.data.corr(method=method)
        
        # Gene-to-gene correlation (for subset of genes due to computational cost)
        n_genes_for_corr = min(1000, self.data.shape[0])
        if n_genes_for_corr < self.data.shape[0]:
            # Select top variable genes
            gene_var = self.data.var(axis=1).sort_values(ascending=False)
            top_variable_genes = gene_var.head(n_genes_for_corr).index
            gene_corr = self.data.loc[top_variable_genes].T.corr(method=method)
        else:
            gene_corr = self.data.T.corr(method=method)
        
        correlation_results = {
            'method': method,
            'sample_correlation': sample_corr,
            'gene_correlation': gene_corr,
            'mean_sample_correlation': sample_corr.mean().mean(),
            'mean_gene_correlation': gene_corr.mean().mean(),
            'n_genes_in_gene_correlation': gene_corr.shape[0]
        }
        
        self.results['correlation_analysis'] = correlation_results
        logger.info(f"Correlation analysis complete using {method} method")
        
        return correlation_results
    
    def summary_statistics(self) -> Dict[str, any]:
        """
        Calculate comprehensive summary statistics.
        
        Returns:
            Dict[str, any]: Summary statistics
        """
        # Gene-level statistics
        gene_stats = {
            'mean_expression': self.data.mean(axis=1),
            'median_expression': self.data.median(axis=1),
            'std_expression': self.data.std(axis=1),
            'cv_expression': self.data.std(axis=1) / self.data.mean(axis=1),  # Coefficient of variation
            'min_expression': self.data.min(axis=1),
            'max_expression': self.data.max(axis=1)
        }
        
        # Sample-level statistics
        sample_stats = {
            'mean_expression': self.data.mean(axis=0),
            'median_expression': self.data.median(axis=0),
            'std_expression': self.data.std(axis=0),
            'n_expressed_genes': (self.data > 0).sum(axis=0),
            'total_expression': self.data.sum(axis=0)
        }
        
        # Overall statistics
        overall_stats = {
            'total_genes': self.data.shape[0],
            'total_samples': self.data.shape[1],
            'mean_expression_overall': self.data.mean().mean(),
            'median_expression_overall': self.data.median().median(),
            'std_expression_overall': self.data.std().mean(),
            'missing_values': self.data.isnull().sum().sum(),
            'missing_percentage': (self.data.isnull().sum().sum() / self.data.size) * 100
        }
        
        summary_results = {
            'gene_statistics': pd.DataFrame(gene_stats),
            'sample_statistics': pd.DataFrame(sample_stats),
            'overall_statistics': overall_stats
        }
        
        self.results['summary_statistics'] = summary_results
        logger.info("Summary statistics calculated")
        
        return summary_results
    
    def volcano_plot_data(self, de_results: Optional[pd.DataFrame] = None) -> pd.DataFrame:
        """
        Prepare data for volcano plot visualization.
        
        Args:
            de_results (pd.DataFrame, optional): Differential expression results
            
        Returns:
            pd.DataFrame: Data formatted for volcano plot
        """
        if de_results is None:
            if 'differential_expression' not in self.results:
                logger.error("No differential expression results available")
                return pd.DataFrame()
            de_results = self.results['differential_expression']
        
        # Prepare volcano plot data
        volcano_data = de_results.copy()
        volcano_data['-log10_p'] = -np.log10(volcano_data['adjusted_p_value'])
        
        # Add significance categories
        volcano_data['significance'] = 'Not Significant'
        volcano_data.loc[
            (volcano_data['adjusted_p_value'] < 0.05) & (volcano_data['log2_fold_change'] > 1),
            'significance'
        ] = 'Up-regulated'
        volcano_data.loc[
            (volcano_data['adjusted_p_value'] < 0.05) & (volcano_data['log2_fold_change'] < -1),
            'significance'
        ] = 'Down-regulated'
        
        return volcano_data