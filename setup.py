"""
EvoScope Setup Script

EvoScope is a comparative genomics toolkit for GO enrichment analysis
and multi-species trend visualization.
"""

from setuptools import setup, find_packages

with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

with open("requirements.txt", "r", encoding="utf-8") as fh:
    requirements = [line.strip() for line in fh if line.strip() and not line.startswith("#")]

setup(
    name="evoscope",
    version="1.0.0",
    author="EvoScope Team",
    author_email="evoscope@example.com",
    description="Comparative Genomics Enrichment & Visualization Toolkit",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/yourusername/evoscope",
    package_dir={"": "src"},
    packages=find_packages(where="src"),
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
    ],
    python_requires=">=3.8",
    install_requires=requirements,
    entry_points={
        "console_scripts": [
            "evoscope-enrich=evoscope.part1_enrichment_analysis:main",
            "evoscope-bar=evoscope.part2_species_trend_bar:main",
            "evoscope-line=evoscope.part3_species_trend_line:main",
            "evoscope-tree=evoscope.part4_pathway_tree:main",
            "evoscope-sankey=evoscope.part5_sankey_diagram:main",
            "evoscope-radar=evoscope.part6_radar_plot:main",
            "evoscope-cluster=evoscope.part7_hierarchical_clustering:main",
            "evoscope-run=evoscope.run_pipeline:main",
        ],
    },
)
