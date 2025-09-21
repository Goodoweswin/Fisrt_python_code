"""
GEO Dataset Downloader

This module provides functionality to download datasets from the Gene Expression Omnibus (GEO) database.
"""

import pandas as pd
import numpy as np
import os
import logging
from typing import Optional, Dict, Any
import requests
import time

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class GEODownloader:
    """
    A class to download and process datasets from the GEO database.
    
    This class provides methods to:
    - Download GEO datasets
    - Parse metadata
    - Extract expression data
    - Save data locally
    """
    
    def __init__(self, cache_dir: str = "./data_cache"):
        """
        Initialize the GEO downloader.
        
        Args:
            cache_dir (str): Directory to cache downloaded data
        """
        self.cache_dir = cache_dir
        self.base_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
        
        # Create cache directory if it doesn't exist
        os.makedirs(cache_dir, exist_ok=True)
        
        logger.info(f"GEO Downloader initialized with cache directory: {cache_dir}")
    
    def download_dataset(self, geo_id: str, format_type: str = "txt") -> Optional[str]:
        """
        Download a dataset from GEO.
        
        Args:
            geo_id (str): GEO accession ID (e.g., 'GSE12345')
            format_type (str): Format for download ('txt', 'soft', 'miniml')
            
        Returns:
            Optional[str]: Path to downloaded file or None if failed
        """
        try:
            # Check if already cached
            cache_file = os.path.join(self.cache_dir, f"{geo_id}.{format_type}")
            if os.path.exists(cache_file):
                logger.info(f"Using cached file: {cache_file}")
                return cache_file
            
            # Prepare download URL
            params = {
                'acc': geo_id,
                'format': format_type,
                'targ': 'self'
            }
            
            logger.info(f"Downloading {geo_id} from GEO...")
            
            # Download the dataset
            response = requests.get(self.base_url, params=params, stream=True)
            response.raise_for_status()
            
            # Save to cache
            with open(cache_file, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
            
            logger.info(f"Successfully downloaded {geo_id} to {cache_file}")
            return cache_file
            
        except requests.RequestException as e:
            logger.error(f"Failed to download {geo_id}: {str(e)}")
            return None
        except Exception as e:
            logger.error(f"Unexpected error downloading {geo_id}: {str(e)}")
            return None
    
    def parse_soft_file(self, file_path: str) -> Dict[str, Any]:
        """
        Parse a SOFT format file from GEO.
        
        Args:
            file_path (str): Path to the SOFT file
            
        Returns:
            Dict[str, Any]: Parsed data containing metadata and expression data
        """
        try:
            with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
                lines = f.readlines()
            
            metadata = {}
            expression_data = []
            current_section = None
            
            for line in lines:
                line = line.strip()
                
                if line.startswith('^'):
                    current_section = line[1:]
                    metadata[current_section] = {}
                elif line.startswith('!'):
                    if current_section and '=' in line:
                        key, value = line[1:].split('=', 1)
                        key = key.strip()
                        value = value.strip()
                        
                        if key in metadata[current_section]:
                            # Handle multiple values
                            if isinstance(metadata[current_section][key], list):
                                metadata[current_section][key].append(value)
                            else:
                                metadata[current_section][key] = [metadata[current_section][key], value]
                        else:
                            metadata[current_section][key] = value
                elif line.startswith('#') and 'ID_REF' in line:
                    # Expression data header
                    headers = line[1:].split('\t')
                    continue
                elif line and not line.startswith(('!', '^', '#')):
                    # Expression data
                    if '\t' in line:
                        expression_data.append(line.split('\t'))
            
            # Convert expression data to DataFrame if available
            if expression_data and len(expression_data) > 0:
                if 'headers' in locals():
                    df = pd.DataFrame(expression_data, columns=headers)
                else:
                    df = pd.DataFrame(expression_data)
                metadata['expression_data'] = df
            
            logger.info(f"Successfully parsed SOFT file with {len(metadata)} sections")
            return metadata
            
        except Exception as e:
            logger.error(f"Failed to parse SOFT file {file_path}: {str(e)}")
            return {}
    
    def create_sample_dataset(self, n_genes: int = 1000, n_samples: int = 50) -> pd.DataFrame:
        """
        Create a sample gene expression dataset for learning purposes.
        
        Args:
            n_genes (int): Number of genes
            n_samples (int): Number of samples
            
        Returns:
            pd.DataFrame: Sample expression data
        """
        np.random.seed(42)  # For reproducibility
        
        # Generate sample data
        data = np.random.lognormal(mean=5, sigma=2, size=(n_genes, n_samples))
        
        # Create gene names
        gene_names = [f"Gene_{i:04d}" for i in range(n_genes)]
        
        # Create sample names
        sample_names = [f"Sample_{i:02d}" for i in range(n_samples)]
        
        # Create DataFrame
        df = pd.DataFrame(data, index=gene_names, columns=sample_names)
        
        logger.info(f"Created sample dataset with {n_genes} genes and {n_samples} samples")
        return df
    
    def save_dataset(self, data: pd.DataFrame, filename: str, format_type: str = "csv") -> bool:
        """
        Save dataset to file.
        
        Args:
            data (pd.DataFrame): Data to save
            filename (str): Output filename
            format_type (str): File format ('csv', 'excel', 'pickle')
            
        Returns:
            bool: Success status
        """
        try:
            filepath = os.path.join(self.cache_dir, filename)
            
            if format_type.lower() == "csv":
                data.to_csv(filepath)
            elif format_type.lower() == "excel":
                data.to_excel(filepath)
            elif format_type.lower() == "pickle":
                data.to_pickle(filepath)
            else:
                logger.error(f"Unsupported format: {format_type}")
                return False
            
            logger.info(f"Dataset saved to {filepath}")
            return True
            
        except Exception as e:
            logger.error(f"Failed to save dataset: {str(e)}")
            return False