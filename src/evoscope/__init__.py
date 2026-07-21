"""
EvoScope: Comparative Genomics Enrichment & Visualization Toolkit

A comprehensive pipeline for GO enrichment analysis and multi-species
trend visualization in comparative genomics studies.

Modules
-------
part1_enrichment_analysis : GO enrichment and avoidance analysis
part2_species_trend_bar   : Species trend ratio bar charts
part3_species_trend_line  : Odd ratio distribution line plots
part4_pathway_tree        : Hierarchical GO pathway tree visualization
part5_sankey_diagram      : Biological Sankey flow diagrams
part6_radar_plot          : Multi-species GO enrichment radar charts
part7_hierarchical_clustering : Species clustering by enrichment patterns
run_pipeline              : Unified pipeline runner for all steps
data_generator            : Test data generation utility
"""

__version__ = "1.0.0"
__author__ = "EvoScope Team"
__license__ = "MIT"

from .conf import Config

__all__ = ["Config"]
