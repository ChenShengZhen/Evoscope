"""
EvoScope Configuration Module

Centralized configuration for the EvoScope pipeline.
All default paths, parameters, and constants are defined here.
"""

import os
from pathlib import Path


class Config:
    """
    Centralized configuration class for EvoScope pipeline.
    
    Attributes
    ----------
    RESULT_DIR : str
        Default output directory for analysis results.
    ANNOTATION_FILE : str
        Default EggNOG annotation file path.
    FASTA_DIR : str
        Default directory containing species FASTA files.
    SPECIES_INFO : str
        Default species classification TSV file.
    GO_COLUMN : str
        Default GO annotation column name in annotation file.
    OBO_FILE : str
        Default GO OBO ontology file.
    GO_TERM_FILE : str
        Default file containing target GO terms.
    SPECIES_TERM_FILE : str
        Default file containing target species list.
    RADAR_OUTPUT : str
        Default output filename for radar plot.
    ES_WEIGHTS : dict
        Enrichment score calculation weights.
    HYPERGEOM_ALPHA : float
        Significance threshold for hypergeometric test.
    CHUNK_SIZE : int
        Chunk size for processing large annotation files.
    """

    # =========================================================
    # Directory & File Paths
    # =========================================================
    RESULT_DIR = "result"
    ANNOTATION_FILE = "eggnog/merge.emapper.annotations"
    FASTA_DIR = "pep"
    SPECIES_INFO = "info_datadownload.tsv"
    GO_COLUMN = "GOs"
    OBO_FILE = "go-basic.obo"
    GO_TERM_FILE = "GO_term.txt"
    SPECIES_TERM_FILE = "species_term.txt"
    RADAR_OUTPUT = "radar_output.html"

    # =========================================================
    # Enrichment Score Weights
    # =========================================================
    # wp: Weight for significance score (p-value)
    # wOR: Weight for odds ratio score
    # wg: Weight for gene support score
    ES_WEIGHTS = {
        "wp": 0.5,
        "wOR": 0.3,
        "wg": 0.2,
    }

    # =========================================================
    # Statistical Parameters
    # =========================================================
    HYPERGEOM_ALPHA = 0.05
    EPSILON = 1e-300

    # =========================================================
    # Processing Parameters
    # =========================================================
    CHUNK_SIZE = 10000

    # =========================================================
    # Hierarchical Clustering Parameters
    # =========================================================
    HIER_BATCH = "species"
    HIER_N_COLORS = 16

    # =========================================================
    # Visualization Defaults
    # =========================================================
    DEFAULT_GO_TERM = "lignin metabolic process"
    TREE_OUTPUT_DIR = "tree_result"
    SANKEY_OUTPUT_DIR = "sankey_result"

    # =========================================================
    # Classification Columns
    # =========================================================
    FAMILY_COLUMNS = [
        "family_e_1",
        "family_e_2",
        "family_e_3",
        "species"
    ]

    # =========================================================
    # Output Columns for Merged DataFrame
    # =========================================================
    MERGED_COLUMNS = [
        "gene_name",
        "GOs",
        "family_e_1",
        "family_e_2",
        "family_e_3",
        "species"
    ]

    @classmethod
    def ensure_dirs(cls):
        """Create necessary output directories."""
        Path(cls.RESULT_DIR).mkdir(parents=True, exist_ok=True)
        Path(cls.TREE_OUTPUT_DIR).mkdir(parents=True, exist_ok=True)
        Path(cls.SANKEY_OUTPUT_DIR).mkdir(parents=True, exist_ok=True)

    @classmethod
    def get_result_path(cls, subpath=""):
        """Get a path under the result directory."""
        return os.path.join(cls.RESULT_DIR, subpath)
