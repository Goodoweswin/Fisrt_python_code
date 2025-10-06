"""
Quality Control Metrics for Genomic Data

This module provides comprehensive quality control functions for genomic expression data.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from typing import Dict, List, Tuple, Optional
import logging
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class QualityController:
    """
    A comprehensive quality control class for genomic expression data.
    
    Provides methods for:
    - Basic statistics and summary metrics
    - Missing value analysis
    - Outlier detection
    - Data distribution analysis
    - Sample correlation analysis
    - Principal component analysis
    """
    
    def __init__(self, data: pd.DataFrame):
        """
        Initialize the quality controller.
        
        Args:
            data (pd.DataFrame): Expression data with genes as rows and samples as columns
        """
        self.data = data.copy()
        self.original_shape = data.shape
        self.qc_results = {}
        
        logger.info(f"Quality Controller initialized with data shape: {self.original_shape}")
    
    def basic_statistics(self) -> Dict[str, any]:
        """
        Calculate basic statistics for the dataset.
        
        Returns:
            Dict[str, any]: Dictionary containing basic statistics
        """
        stats_dict = {
            'n_genes': self.data.shape[0],
            'n_samples': self.data.shape[1],
            'total_measurements': self.data.size,
            'missing_values': self.data.isnull().sum().sum(),
            'missing_percentage': (self.data.isnull().sum().sum() / self.data.size) * 100,
            'mean_expression': self.data.mean().mean(),
            'median_expression': self.data.median().median(),
            'std_expression': self.data.std().mean(),
            'min_expression': self.data.min().min(),
            'max_expression': self.data.max().max()
        }
        
        self.qc_results['basic_statistics'] = stats_dict
        logger.info("Basic statistics calculated")
        
        return stats_dict
    
    def missing_value_analysis(self) -> Dict[str, any]:
        """
        Analyze missing values in the dataset.
        
        Returns:
            Dict[str, any]: Missing value analysis results
        """
        # Missing values per gene
        missing_per_gene = self.data.isnull().sum(axis=1)
        
        # Missing values per sample
        missing_per_sample = self.data.isnull().sum(axis=0)
        
        # Genes with high missing values (>50%)
        high_missing_genes = missing_per_gene[missing_per_gene > (self.data.shape[1] * 0.5)]
        
        # Samples with high missing values (>50%)
        high_missing_samples = missing_per_sample[missing_per_sample > (self.data.shape[0] * 0.5)]
        
        missing_analysis = {
            'missing_per_gene': missing_per_gene,
            'missing_per_sample': missing_per_sample,
            'genes_high_missing': list(high_missing_genes.index),
            'samples_high_missing': list(high_missing_samples.index),
            'n_genes_high_missing': len(high_missing_genes),
            'n_samples_high_missing': len(high_missing_samples)
        }
        
        self.qc_results['missing_analysis'] = missing_analysis
        logger.info(f"Missing value analysis complete. Found {len(high_missing_genes)} genes and {len(high_missing_samples)} samples with >50% missing values")
        
        return missing_analysis
    
    def detect_outliers(self, method: str = 'zscore', threshold: float = 3.0) -> Dict[str, any]:
        """
        Detect outlier samples based on expression patterns.
        
        Args:
            method (str): Method for outlier detection ('zscore', 'iqr')
            threshold (float): Threshold for outlier detection
            
        Returns:
            Dict[str, any]: Outlier detection results
        """
        if method == 'zscore':
            # Calculate z-scores for each sample
            sample_means = self.data.mean(axis=0)
            overall_mean = sample_means.mean()
            overall_std = sample_means.std()
            
            z_scores = np.abs((sample_means - overall_mean) / overall_std)
            outliers = sample_means[z_scores > threshold]
            
        elif method == 'iqr':
            # Use IQR method
            sample_means = self.data.mean(axis=0)
            Q1 = sample_means.quantile(0.25)
            Q3 = sample_means.quantile(0.75)
            IQR = Q3 - Q1
            
            lower_bound = Q1 - 1.5 * IQR
            upper_bound = Q3 + 1.5 * IQR
            
            outliers = sample_means[(sample_means < lower_bound) | (sample_means > upper_bound)]
        
        outlier_results = {
            'method': method,
            'threshold': threshold,
            'outlier_samples': list(outliers.index),
            'n_outliers': len(outliers),
            'outlier_values': outliers.to_dict()
        }
        
        self.qc_results['outlier_detection'] = outlier_results
        logger.info(f"Outlier detection complete using {method} method. Found {len(outliers)} outlier samples")
        
        return outlier_results
    
    def correlation_analysis(self) -> Dict[str, any]:
        """
        Perform sample correlation analysis.
        
        Returns:
            Dict[str, any]: Correlation analysis results
        """
        # Calculate sample-to-sample correlation matrix
        correlation_matrix = self.data.corr()
        
        # Calculate mean correlation for each sample
        mean_correlations = correlation_matrix.mean(axis=0)
        
        # Find samples with low correlation to others
        low_correlation_threshold = mean_correlations.quantile(0.1)
        low_correlation_samples = mean_correlations[mean_correlations < low_correlation_threshold]
        
        correlation_results = {
            'correlation_matrix': correlation_matrix,
            'mean_correlations': mean_correlations,
            'low_correlation_samples': list(low_correlation_samples.index),
            'mean_correlation_overall': mean_correlations.mean(),
            'min_correlation': correlation_matrix.min().min(),
            'max_correlation': correlation_matrix.max().max()
        }
        
        self.qc_results['correlation_analysis'] = correlation_results
        logger.info(f"Correlation analysis complete. Overall mean correlation: {mean_correlations.mean():.3f}")
        
        return correlation_results
    
    def pca_analysis(self, n_components: int = 10) -> Dict[str, any]:
        """
        Perform Principal Component Analysis.
        
        Args:
            n_components (int): Number of principal components to compute
            
        Returns:
            Dict[str, any]: PCA analysis results
        """
        # Remove missing values for PCA
        data_clean = self.data.dropna()
        
        if data_clean.empty:
            logger.warning("No data available for PCA after removing missing values")
            return {}
        
        # Standardize the data
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(data_clean.T)  # Transpose for samples as rows
        
        # Perform PCA
        pca = PCA(n_components=min(n_components, data_scaled.shape[0], data_scaled.shape[1]))
        pca_result = pca.fit_transform(data_scaled)
        
        # Create PCA DataFrame
        pca_columns = [f'PC{i+1}' for i in range(pca.n_components_)]
        pca_df = pd.DataFrame(pca_result, index=data_clean.columns, columns=pca_columns)
        
        pca_results = {
            'pca_coordinates': pca_df,
            'explained_variance_ratio': pca.explained_variance_ratio_,
            'cumulative_variance_ratio': np.cumsum(pca.explained_variance_ratio_),
            'n_components': pca.n_components_,
            'total_variance_explained': pca.explained_variance_ratio_.sum()
        }
        
        self.qc_results['pca_analysis'] = pca_results
        logger.info(f"PCA analysis complete. First {pca.n_components_} components explain {pca.explained_variance_ratio_.sum():.1%} of variance")
        
        return pca_results
    
    def generate_qc_report(self) -> Dict[str, any]:
        """
        Generate a comprehensive quality control report.
        
        Returns:
            Dict[str, any]: Complete QC report
        """
        logger.info("Generating comprehensive QC report...")
        
        # Run all QC analyses
        self.basic_statistics()
        self.missing_value_analysis()
        self.detect_outliers()
        self.correlation_analysis()
        self.pca_analysis()
        
        # Add recommendations
        recommendations = []
        
        if self.qc_results['basic_statistics']['missing_percentage'] > 10:
            recommendations.append("High percentage of missing values detected. Consider imputation or filtering.")
        
        if self.qc_results['outlier_detection']['n_outliers'] > 0:
            recommendations.append(f"Found {self.qc_results['outlier_detection']['n_outliers']} outlier samples. Review for potential batch effects or technical issues.")
        
        if self.qc_results['correlation_analysis']['mean_correlation_overall'] < 0.7:
            recommendations.append("Low overall sample correlation detected. Check for batch effects or sample mix-ups.")
        
        if len(self.qc_results['missing_analysis']['genes_high_missing']) > self.data.shape[0] * 0.1:
            recommendations.append("Many genes have high missing values. Consider filtering low-quality genes.")
        
        self.qc_results['recommendations'] = recommendations
        
        logger.info("QC report generation complete")
        return self.qc_results
    
    def clean_data(self, 
                   remove_high_missing_genes: bool = True,
                   remove_high_missing_samples: bool = True,
                   remove_outliers: bool = False,
                   missing_threshold: float = 0.5) -> pd.DataFrame:
        """
        Clean the data based on QC results.
        
        Args:
            remove_high_missing_genes (bool): Remove genes with high missing values
            remove_high_missing_samples (bool): Remove samples with high missing values
            remove_outliers (bool): Remove outlier samples
            missing_threshold (float): Threshold for missing value removal
            
        Returns:
            pd.DataFrame: Cleaned data
        """
        cleaned_data = self.data.copy()
        
        # Remove genes with high missing values
        if remove_high_missing_genes:
            missing_per_gene = cleaned_data.isnull().sum(axis=1)
            genes_to_keep = missing_per_gene <= (cleaned_data.shape[1] * missing_threshold)
            cleaned_data = cleaned_data[genes_to_keep]
            logger.info(f"Removed {sum(~genes_to_keep)} genes with >{missing_threshold*100}% missing values")
        
        # Remove samples with high missing values
        if remove_high_missing_samples:
            missing_per_sample = cleaned_data.isnull().sum(axis=0)
            samples_to_keep = missing_per_sample <= (cleaned_data.shape[0] * missing_threshold)
            cleaned_data = cleaned_data.loc[:, samples_to_keep]
            logger.info(f"Removed {sum(~samples_to_keep)} samples with >{missing_threshold*100}% missing values")
        
        # Remove outlier samples
        if remove_outliers and 'outlier_detection' in self.qc_results:
            outlier_samples = self.qc_results['outlier_detection']['outlier_samples']
            cleaned_data = cleaned_data.drop(columns=outlier_samples, errors='ignore')
            logger.info(f"Removed {len(outlier_samples)} outlier samples")
        
        logger.info(f"Data cleaning complete. Shape changed from {self.original_shape} to {cleaned_data.shape}")
        
        return cleaned_data