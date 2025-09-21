#!/usr/bin/env python3
"""
Basic Bioinformatics Analysis Example

This script demonstrates a complete workflow for bioinformatics data analysis:
1. Data download/generation
2. Quality control
3. Statistical analysis
4. Visualization

Usage:
    python basic_analysis_example.py
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Add the parent directory to the path to import our modules
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from data_access.geo_downloader import GEODownloader
from quality_control.qc_metrics import QualityController  
from analysis.statistical_analysis import StatisticalAnalyzer
from visualization.plots import BioinformaticsPlotter

def main():
    """Run the complete bioinformatics analysis workflow."""
    
    print("=" * 60)
    print("BIOINFORMATICS LEARNING PROJECT - BASIC ANALYSIS EXAMPLE")
    print("=" * 60)
    
    # Step 1: Data Generation/Download
    print("\n1. GENERATING SAMPLE DATASET")
    print("-" * 30)
    
    downloader = GEODownloader(cache_dir="./example_data_cache")
    
    # Create a sample dataset for demonstration
    expression_data = downloader.create_sample_dataset(n_genes=2000, n_samples=24)
    print(f"Created sample dataset with shape: {expression_data.shape}")
    
    # Save the dataset
    downloader.save_dataset(expression_data, "sample_expression_data.csv")
    
    # Step 2: Quality Control
    print("\n2. QUALITY CONTROL ANALYSIS")
    print("-" * 30)
    
    qc = QualityController(expression_data)
    
    # Generate comprehensive QC report
    qc_report = qc.generate_qc_report()
    
    print(f"Dataset shape: {qc_report['basic_statistics']['n_genes']} genes, {qc_report['basic_statistics']['n_samples']} samples")
    print(f"Missing values: {qc_report['basic_statistics']['missing_percentage']:.2f}%")
    print(f"Mean expression: {qc_report['basic_statistics']['mean_expression']:.2f}")
    print(f"Outlier samples detected: {qc_report['outlier_detection']['n_outliers']}")
    print(f"Mean sample correlation: {qc_report['correlation_analysis']['mean_correlation_overall']:.3f}")
    
    # Print recommendations
    print("\nQuality Control Recommendations:")
    for i, rec in enumerate(qc_report['recommendations'], 1):
        print(f"  {i}. {rec}")
    
    # Step 3: Statistical Analysis
    print("\n3. STATISTICAL ANALYSIS")
    print("-" * 30)
    
    analyzer = StatisticalAnalyzer(expression_data)
    
    # Create sample groups for differential expression analysis
    all_samples = list(expression_data.columns)
    group1_samples = all_samples[:12]  # First 12 samples
    group2_samples = all_samples[12:]  # Last 12 samples
    
    print(f"Group 1 samples: {len(group1_samples)}")
    print(f"Group 2 samples: {len(group2_samples)}")
    
    # Perform differential expression analysis
    de_results = analyzer.differential_expression(
        group1_samples=group1_samples,
        group2_samples=group2_samples,
        test_method='ttest'
    )
    
    if not de_results.empty:
        significant_genes = de_results['significant'].sum()
        up_regulated = ((de_results['adjusted_p_value'] < 0.05) & 
                       (de_results['log2_fold_change'] > 1)).sum()
        down_regulated = ((de_results['adjusted_p_value'] < 0.05) & 
                         (de_results['log2_fold_change'] < -1)).sum()
        
        print(f"Significantly differentially expressed genes: {significant_genes}")
        print(f"Up-regulated genes: {up_regulated}")
        print(f"Down-regulated genes: {down_regulated}")
        
        # Show top 5 most significant genes
        print("\nTop 5 most significant genes:")
        top_genes = de_results.head()
        for gene in top_genes.index:
            row = de_results.loc[gene]
            print(f"  {gene}: log2FC = {row['log2_fold_change']:.2f}, "
                  f"adj.p = {row['adjusted_p_value']:.2e}")
    
    # Perform PCA analysis
    pca_results = analyzer.pca_analysis(n_components=5, features='samples')
    if pca_results:
        total_variance = pca_results['explained_variance_ratio'].sum()
        print(f"\nPCA Analysis:")
        print(f"First 5 components explain {total_variance:.1%} of variance")
        for i, var in enumerate(pca_results['explained_variance_ratio']):
            print(f"  PC{i+1}: {var:.1%}")
    
    # Step 4: Visualization
    print("\n4. DATA VISUALIZATION")
    print("-" * 30)
    
    plotter = BioinformaticsPlotter()
    
    # Create output directory for plots
    os.makedirs("./example_plots", exist_ok=True)
    
    # 1. Expression distribution plot
    print("Creating expression distribution plot...")
    fig1 = plotter.expression_distribution(
        expression_data, 
        plot_type='histogram',
        save_path="./example_plots/expression_distribution.png"
    )
    plt.close(fig1)
    
    # 2. Correlation heatmap
    print("Creating correlation heatmap...")
    correlation_matrix = qc_report['correlation_analysis']['correlation_matrix']
    fig2 = plotter.correlation_heatmap(
        correlation_matrix,
        title="Sample-to-Sample Correlation",
        save_path="./example_plots/correlation_heatmap.png"
    )
    plt.close(fig2)
    
    # 3. PCA plot
    if pca_results:
        print("Creating PCA plot...")
        fig3 = plotter.pca_plot(
            pca_results['coordinates'],
            pca_results['explained_variance_ratio'],
            title="Principal Component Analysis",
            save_path="./example_plots/pca_plot.png"
        )
        plt.close(fig3)
    
    # 4. Volcano plot
    if not de_results.empty:
        print("Creating volcano plot...")
        fig4 = plotter.volcano_plot(
            de_results,
            title="Differential Expression Analysis",
            save_path="./example_plots/volcano_plot.png"
        )
        plt.close(fig4)
    
    # 5. Quality control plots
    print("Creating quality control plots...")
    qc_figures = plotter.quality_control_plots(
        qc_report,
        save_dir="./example_plots"
    )
    
    # Close all QC figures
    for fig in qc_figures.values():
        plt.close(fig)
    
    # Step 5: Summary and Results
    print("\n5. ANALYSIS SUMMARY")
    print("-" * 30)
    
    print("Analysis complete! Results saved to:")
    print("  - Dataset: ./example_data_cache/sample_expression_data.csv")
    print("  - Plots: ./example_plots/")
    
    print(f"\nDataset Summary:")
    print(f"  - Total genes: {expression_data.shape[0]}")
    print(f"  - Total samples: {expression_data.shape[1]}")
    print(f"  - Mean expression: {expression_data.mean().mean():.2f}")
    print(f"  - Expression range: {expression_data.min().min():.2f} - {expression_data.max().max():.2f}")
    
    if not de_results.empty:
        print(f"\nDifferential Expression Results:")
        print(f"  - Significant genes: {significant_genes}")
        print(f"  - Up-regulated: {up_regulated}")
        print(f"  - Down-regulated: {down_regulated}")
    
    if pca_results:
        print(f"\nPCA Results:")
        print(f"  - Variance explained by PC1: {pca_results['explained_variance_ratio'][0]:.1%}")
        print(f"  - Variance explained by PC2: {pca_results['explained_variance_ratio'][1]:.1%}")
        print(f"  - Total variance (5 PCs): {total_variance:.1%}")
    
    print("\n" + "=" * 60)
    print("ANALYSIS COMPLETE!")
    print("Check the generated plots in the './example_plots/' directory.")
    print("=" * 60)

if __name__ == "__main__":
    main()