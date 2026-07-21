import argparse
import subprocess
import sys
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PYTHON = sys.executable


def run_script(script_name, args):
    script_path = SCRIPT_DIR / script_name
    command = [PYTHON, str(script_path)] + args
    print("\n=== Running {} ===".format(script_name))
    print("Command: {}\n".format(" ".join(command)))
    subprocess.run(command, check=True)


def main():
    parser = argparse.ArgumentParser(
        description="Run the full code pipeline for parts 1-7 in the code folder."
    )

    parser.add_argument(
        "--path",
        type=str,
        default="result",
        help="Root result directory"
    )

    parser.add_argument(
        "--anno",
        type=str,
        default="eggnog/merge.emapper.annotations",
        help="EggNOG annotation file"
    )

    parser.add_argument(
        "--folder_path",
        type=str,
        default="pep",
        help="Folder containing FASTA files"
    )

    parser.add_argument(
        "--species_family",
        type=str,
        default="info_datadownload.tsv",
        help="Species classification file"
    )

    parser.add_argument(
        "--column",
        type=str,
        default="GOs",
        help="GO annotation column name"
    )

    parser.add_argument(
        "--obo",
        type=str,
        default="go-basic.obo",
        help="GO OBO file"
    )

    parser.add_argument(
        "--species_info",
        type=str,
        default="info_datadownload.tsv",
        help="Species classification file used by visualization scripts"
    )

    parser.add_argument(
        "--go_term_name",
        type=str,
        default="lignin metabolic process",
        help="Target GO term name for tree and sankey visualizations"
    )

    parser.add_argument(
        "--go_term_file",
        type=str,
        default="GO_term.txt",
        help="GO term file used by radar plot"
    )

    parser.add_argument(
        "--species_term_file",
        type=str,
        default="species_term.txt",
        help="Species term file used by radar plot"
    )

    parser.add_argument(
        "--radar_output",
        type=str,
        default="radar_lipid.html",
        help="Output HTML file for radar plot"
    )

    parser.add_argument(
        "--hier_batch",
        type=str,
        default="species",
        help="Batch folder name for hierarchical clustering"
    )

    parser.add_argument(
        "--hier_n_colors",
        type=int,
        default=16,
        help="Number of cluster colors for hierarchical clustering"
    )

    args = parser.parse_args()

    steps = [
        (
            "Part 1: Enrichment analysis",
            "main_code_part1_enrichment_analysis.py",
            [
                "--anno",
                args.anno,
                "--folder_path",
                args.folder_path,
                "--species_family",
                args.species_family,
                "--column",
                args.column,
            ],
        ),
        (
            "Part 2: Species trend ratio bar",
            "main_code_part2_species_trend_ratio_bar.py",
            ["--path", args.path],
        ),
        (
            "Part 3: Species trend line",
            "main_code_part3_species_trend_line.py",
            ["--path", args.path],
        ),
        (
            "Part 4: Pathway tree",
            "main_code_part4_pathway_tree.py",
            [
                "--path",
                args.path,
                "--obo",
                args.obo,
                "--species_info",
                args.species_info,
                "--go_term",
                args.go_term_name,
            ],
        ),
        (
            "Part 5: Sankey diagram",
            "main_code_part5_sankey_diagram.py",
            [
                "--path",
                args.path,
                "--obo",
                args.obo,
                "--species_info",
                args.species_info,
                "--go_term",
                args.go_term_name,
            ],
        ),
        (
            "Part 6: Radar plot",
            "main_code_part6_radar_plot.py",
            [
                "--path",
                args.path,
                "--go_term",
                args.go_term_file,
                "--species_term",
                args.species_term_file,
                "--output",
                args.radar_output,
            ],
        ),
        (
            "Part 7: Hierarchical clustering",
            "main_code_part7_hierarchical_clustering.py",
            [
                "--path",
                args.path,
                "--batch",
                args.hier_batch,
                "--n_colors",
                str(args.hier_n_colors),
            ],
        ),
    ]

    for step_name, script_name, script_args in steps:
        print(f"\n>>> {step_name}")
        run_script(script_name, script_args)

    print("\nAll steps completed successfully.")


if __name__ == "__main__":
    main()
