#!/usr/bin/env python3
"""
Test script to verify the bioinformatics package installation and basic functionality.
"""

import sys
import os
import warnings
warnings.filterwarnings('ignore')

def test_imports():
    """Test that all modules can be imported successfully."""
    print("🧬 Testing package imports...")
    
    try:
        from bioinformatics.data_access.geo_downloader import GEODownloader
        print("  ✅ GEODownloader imported successfully")
    except ImportError as e:
        print(f"  ❌ Failed to import GEODownloader: {e}")
        return False
    
    try:
        from bioinformatics.quality_control.qc_metrics import QualityController
        print("  ✅ QualityController imported successfully")
    except ImportError as e:
        print(f"  ❌ Failed to import QualityController: {e}")
        return False
    
    try:
        from bioinformatics.analysis.statistical_analysis import StatisticalAnalyzer
        print("  ✅ StatisticalAnalyzer imported successfully")
    except ImportError as e:
        print(f"  ❌ Failed to import StatisticalAnalyzer: {e}")
        return False
    
    try:
        from bioinformatics.visualization.plots import BioinformaticsPlotter
        print("  ✅ BioinformaticsPlotter imported successfully")
    except ImportError as e:
        print(f"  ❌ Failed to import BioinformaticsPlotter: {e}")
        return False
    
    # Test main package import
    try:
        from bioinformatics import GEODownloader, QualityController, StatisticalAnalyzer, BioinformaticsPlotter
        print("  ✅ Main package imports working correctly")
    except ImportError as e:
        print(f"  ❌ Failed to import from main package: {e}")
        return False
    
    return True

def test_basic_functionality():
    """Test basic functionality of each module."""
    print("\n📊 Testing basic functionality...")
    
    try:
        from bioinformatics import GEODownloader, QualityController, StatisticalAnalyzer, BioinformaticsPlotter
        
        # Test data generation
        downloader = GEODownloader(cache_dir="./test_cache")
        data = downloader.create_sample_dataset(n_genes=100, n_samples=6)
        print(f"  ✅ Sample dataset created: {data.shape}")
        
        # Test quality control
        qc = QualityController(data)
        basic_stats = qc.basic_statistics()
        print(f"  ✅ Quality control basic stats calculated")
        
        # Test statistical analysis
        analyzer = StatisticalAnalyzer(data)
        summary_stats = analyzer.summary_statistics()
        print(f"  ✅ Statistical analysis summary calculated")
        
        # Test visualization (without actually displaying plots)
        plotter = BioinformaticsPlotter()
        print(f"  ✅ Visualization plotter initialized")
        
        return True
        
    except Exception as e:
        print(f"  ❌ Basic functionality test failed: {e}")
        return False

def test_workflow():
    """Test a complete mini workflow."""
    print("\n🔬 Testing complete workflow...")
    
    try:
        from bioinformatics import GEODownloader, QualityController, StatisticalAnalyzer
        
        # Step 1: Create data
        downloader = GEODownloader(cache_dir="./test_cache")
        data = downloader.create_sample_dataset(n_genes=200, n_samples=12)
        
        # Step 2: Quality control
        qc = QualityController(data)
        qc_report = qc.generate_qc_report()
        
        # Step 3: Statistical analysis
        analyzer = StatisticalAnalyzer(data)
        de_results = analyzer.differential_expression(
            group1_samples=list(data.columns[:6]),
            group2_samples=list(data.columns[6:]),
            test_method='ttest'
        )
        
        print(f"  ✅ Complete workflow executed successfully")
        print(f"      - Dataset: {data.shape[0]} genes, {data.shape[1]} samples")
        print(f"      - QC completed with {len(qc_report['recommendations'])} recommendations")
        print(f"      - DE analysis found {de_results['significant'].sum() if not de_results.empty else 0} significant genes")
        
        return True
        
    except Exception as e:
        print(f"  ❌ Workflow test failed: {e}")
        return False

def main():
    """Run all tests."""
    print("=" * 60)
    print("BIOINFORMATICS PACKAGE INSTALLATION TEST")
    print("=" * 60)
    
    # Test imports
    import_success = test_imports()
    
    if not import_success:
        print("\n❌ Import tests failed. Please check your installation.")
        return
    
    # Test basic functionality
    functionality_success = test_basic_functionality()
    
    if not functionality_success:
        print("\n❌ Basic functionality tests failed.")
        return
    
    # Test complete workflow
    workflow_success = test_workflow()
    
    if not workflow_success:
        print("\n❌ Workflow test failed.")
        return
    
    # Final summary
    print("\n" + "=" * 60)
    print("✅ ALL TESTS PASSED!")
    print("🎉 Bioinformatics package is ready to use!")
    print("=" * 60)
    print("\nNext steps:")
    print("1. Try running: python bioinformatics/examples/basic_analysis_example.py")
    print("2. Open the Jupyter notebook: jupyter notebook example_workflow.ipynb")
    print("3. Explore the documentation in README.md")
    
    # Clean up test files
    import shutil
    if os.path.exists("./test_cache"):
        shutil.rmtree("./test_cache")
        print("\n🧹 Test cache cleaned up")

if __name__ == "__main__":
    main()