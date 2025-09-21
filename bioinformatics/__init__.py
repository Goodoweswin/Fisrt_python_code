"""
Bioinformatics Learning Package

A comprehensive Python package for learning bioinformatics concepts including:
- Data access from databases like GEO
- Quality control of genomic data
- Statistical analysis
- Data visualization

Author: Bioinformatics Learning Project
"""

__version__ = "1.0.0"
__author__ = "Bioinformatics Learning Project"

# Import main classes for easy access
from .data_access.geo_downloader import GEODownloader
from .quality_control.qc_metrics import QualityController
from .analysis.statistical_analysis import StatisticalAnalyzer
from .visualization.plots import BioinformaticsPlotter

__all__ = ['GEODownloader', 'QualityController', 'StatisticalAnalyzer', 'BioinformaticsPlotter']