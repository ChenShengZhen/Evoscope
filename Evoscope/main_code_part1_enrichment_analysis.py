import os
import re
import argparse
from io import StringIO
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy.stats import hypergeom
from tqdm import tqdm


# =========================================================
# OBO Parser
# =========================================================
def parse_obo_to_dataframe(obo_path):
    """
    Parse an OBO file and extract term information.

    Parameters
    ----------
    obo_path : str
        Path to the OBO file.

    Returns
    -------
    pandas.DataFrame
        DataFrame containing:
        - id
        - name
        - namespace
    """

    terms = []

    with open(obo_path, 'r', encoding='utf-8') as file:
        current_term = {}

        for line in file:
            line = line.strip()

            if line.startswith('[Term]'):
                if current_term:
                    terms.append(current_term)
                current_term = {}

            else:
                match = re.match(r'(\w+): (.+)', line)

                if match:
                    key, value = match.groups()

                    if key in ['id', 'name', 'namespace']:
                        current_term[key] = value

        if current_term:
            terms.append(current_term)

    df = pd.DataFrame(
        terms,
        columns=['id', 'name', 'namespace']
    )

    return df


# =========================================================
# FASTA Reader
# =========================================================
def read_fasta_files_to_dataframe(folder_path):
    """
    Read all FASTA files in a folder and convert them into a DataFrame.

    Parameters
    ----------
    folder_path : str
        Folder containing FASTA files.

    Returns
    -------
    pandas.DataFrame
        DataFrame containing:
        - species
        - gene_name
    """

    data = []

    for filename in os.listdir(folder_path):

        if filename.endswith('.fasta'):

            species_name = os.path.splitext(filename)[0]
            file_path = os.path.join(folder_path, filename)

            try:
                for record in SeqIO.parse(file_path, 'fasta'):

                    gene_name = record.description.split()[0]

                    data.append({
                        'species': species_name,
                        'gene_name': gene_name
                    })

            except Exception as e:
                print(f"Error reading {filename}: {str(e)}")

    return pd.DataFrame(data)


# =========================================================
# Annotation File Reader
# =========================================================
def read_annotation_file(file_path):
    """
    Read annotation file.

    Features
    --------
    - Skip lines beginning with '##'
    - Use the first line beginning with '#'
      as the header
    - Detect duplicated IDs in the first column

    Parameters
    ----------
    file_path : str
        Annotation file path.

    Returns
    -------
    pandas.DataFrame
    """

    with open(file_path, 'r', encoding='utf-8') as file:
        lines = file.readlines()

    column_names = None
    data_lines = []

    for line in lines:

        stripped_line = line.strip()

        if stripped_line.startswith('##'):
            continue

        elif stripped_line.startswith('#') and column_names is None:
            column_names = stripped_line[1:].strip().split()

        else:
            data_lines.append(line)

    data_buffer = StringIO(''.join(data_lines))

    df = pd.read_csv(
        data_buffer,
        header=None,
        sep="\t"
    )

    if column_names:
        df.columns = column_names[:len(df.columns)]

    # Check duplicated IDs
    if not df.empty and len(df.columns) >= 1:

        first_col = df.iloc[:, 0]

        duplicates = first_col[first_col.duplicated(keep=False)]

        if not duplicates.empty:

            print(f"⚠️ Duplicate Report for '{df.columns[0]}'")

            print(
                duplicates.value_counts()
                .sort_values(ascending=False)
                .to_string()
            )

        else:
            print(f"✅ No duplicates in '{df.columns[0]}'")

    return df


# =========================================================
# Hypergeometric Enrichment Test
# =========================================================
def calculate_hypergeometric_pvalues(
    M,
    N,
    n,
    k,
    alpha=0.05
):
    """
    Perform hypergeometric enrichment and avoidance tests.

    Parameters
    ----------
    M : int
        Number of genes associated with the GO term
        in the background.

    N : int
        Total number of background genes.

    n : int
        Number of genes in the foreground set.

    k : int
        Number of foreground genes associated
        with the GO term.

    alpha : float
        Significance threshold.

    Returns
    -------
    dict
        Dictionary containing:
        - p_enrichment
        - p_avoidance
        - trend
        - Expectation
    """

    if M > N or n > N or k > min(M, n):

        raise ValueError(
            f"Invalid parameters: "
            f"M={M}, N={N}, n={n}, k={k}"
        )

    rv = hypergeom(N, M, n)

    # Right-tail test
    p_enrichment = rv.sf(k - 1)

    # Left-tail test
    p_avoidance = rv.cdf(k)

    if p_enrichment < alpha and p_enrichment < p_avoidance:
        trend = "enrichment"

    elif p_avoidance < alpha and p_avoidance < p_enrichment:
        trend = "avoidance"

    else:
        trend = "not significant"

    return {
        "p_enrichment": p_enrichment,
        "p_avoidance": p_avoidance,
        "trend": trend,
        "Expectation": (M / N) * n
    }


# =========================================================
# Count Statistics
# =========================================================
def count_gene_species_go(df, go_column):
    """
    Count genes, species/groups, and GO terms.

    Parameters
    ----------
    df : pandas.DataFrame

    go_column : str
        GO annotation column name.

    Returns
    -------
    tuple
        gene_count_df,
        species_count_df,
        go_count_df
    """

    group_column = list(df)[1]

    # Gene count
    gene_count_df = (
        df["gene_name"]
        .value_counts()
        .reset_index()
    )

    gene_count_df.columns = ["gene_name", "count"]

    # Group count
    species_count_df = (
        df[group_column]
        .value_counts()
        .reset_index()
    )

    species_count_df.columns = [group_column, "count"]

    # GO count
    if isinstance(df[go_column].iloc[0], list):
        go_exploded = df.explode(go_column)
    else:
        go_exploded = df

    go_count_df = (
        go_exploded[go_column]
        .value_counts()
        .reset_index()
    )

    go_count_df.columns = ["GO_term", "count"]

    return (
        gene_count_df,
        species_count_df,
        go_count_df
    )


# =========================================================
# Enrichment and Avoidance Analysis
# =========================================================
def enrichment_avoidance_all_species(
    merged_df,
    go_column,
    output_file=None
):
    """
    Perform GO enrichment and avoidance analysis
    for all groups/species.

    Parameters
    ----------
    merged_df : pandas.DataFrame

    go_column : str
        GO annotation column name.

    output_file : str or None
        Output file path.

    Returns
    -------
    pandas.DataFrame
    """

    (
        total_gene_count,
        total_species_count,
        total_go_count
    ) = count_gene_species_go(
        merged_df,
        go_column
    )

    N = len(total_gene_count)

    group_column = list(merged_df)[1]

    results = []

    species_list = merged_df[group_column].unique()

    all_go_terms = total_go_count["GO_term"].unique()

    print(
        f"Detected {len(species_list)} groups. "
        f"Starting enrichment analysis..."
    )

    for species_name in tqdm(
        species_list,
        desc="Processing"
    ):

        species_df = merged_df[
            merged_df[group_column] == species_name
        ]

        (
            species_gene_count,
            species_species_count,
            species_go_count
        ) = count_gene_species_go(
            species_df,
            go_column
        )

        n = len(species_gene_count)

        go_dict = dict(
            zip(
                species_go_count["GO_term"],
                species_go_count["count"]
            )
        )

        for go_term in all_go_terms:

            m = go_dict.get(go_term, 0)

            M = total_go_count.loc[
                total_go_count["GO_term"] == go_term,
                "count"
            ].values[0]

            p_values = calculate_hypergeometric_pvalues(
                M,
                N,
                n,
                m
            )

            results.append({
                "species": species_name,
                "GO_term": go_term,
                "N_total_genes": N,
                "M_total_genes": M,
                "n_species_genes": n,
                "m_species_genes": m,
                "p_enrichment": p_values["p_enrichment"],
                "p_avoidance": p_values["p_avoidance"],
                "trend": p_values["trend"],
                "Expectation": p_values["Expectation"]
            })

    result_df = pd.DataFrame(results)

    if output_file:

        result_df.to_csv(
            output_file,
            index=False,
            sep=","
        )

        print(f"✅ Result saved to: {output_file}")

    return result_df


# =========================================================
# Enrichment Score Calculation
# =========================================================
def calculate_enrichment_score(
    df,
    p_col='p_enrichment',
    or_col='Odd ratio',
    g_col='m_species_genes',
    wp=0.5,
    wOR=0.3,
    wg=0.2,
    epsilon=1e-300
):
    """
    Calculate enrichment scores.

    Parameters
    ----------
    df : pandas.DataFrame

    p_col : str
        P-value column.

    or_col : str
        Odds ratio column.

    g_col : str
        Gene count column.

    wp : float
        Weight for significance.

    wOR : float
        Weight for odds ratio.

    wg : float
        Weight for gene count support.

    epsilon : float
        Small constant to avoid log(0).

    Returns
    -------
    pandas.DataFrame
    """

    df = df.copy()

    # -------------------------
    # Significance score
    # -------------------------
    df['Sp'] = -np.log10(
        df[p_col] + epsilon
    )

    Sp_min = df['Sp'].min()
    Sp_max = df['Sp'].max()

    if Sp_max == Sp_min:

        df['Sp_norm'] = 0

    else:

        df['Sp_norm'] = (
            (df['Sp'] - Sp_min) /
            (Sp_max - Sp_min)
        )

    # -------------------------
    # Odds ratio score
    # -------------------------
    df['SOR'] = np.log2(
        df[or_col] + epsilon
    )

    SOR_min = df['SOR'].min()
    SOR_max = df['SOR'].max()

    if SOR_max == SOR_min:

        df['SOR_norm'] = 0

    else:

        df['SOR_norm'] = (
            2 * (
                (df['SOR'] - SOR_min) /
                (SOR_max - SOR_min)
            ) - 1
        )

    # -------------------------
    # Gene support score
    # -------------------------
    g_max = df[g_col].max()

    df['Sg'] = (
        np.log2(df[g_col] + 1) /
        np.log2(g_max + 1)
    )

    # -------------------------
    # Composite enrichment score
    # -------------------------
    df['ES'] = (
        wp * df['Sp_norm'] +
        wOR * df['SOR_norm'] +
        wg * df['Sg']
    )

    # -------------------------
    # Simplified enrichment score
    # -------------------------
    df['ES_star'] = (
        (-np.log10(df[p_col] + epsilon)) *
        np.log2(df[or_col] + epsilon) *
        np.log2(df[g_col] + 1)
    )

    return df


# =========================================================
# Main
# =========================================================
def main():

    parser = argparse.ArgumentParser(
        description="GO enrichment analysis pipeline"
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

    # ES weights
    parser.add_argument(
        "--wp",
        type=float,
        default=0.5,
        help="Weight for significance score"
    )

    parser.add_argument(
        "--wOR",
        type=float,
        default=0.3,
        help="Weight for odds ratio score"
    )

    parser.add_argument(
        "--wg",
        type=float,
        default=0.2,
        help="Weight for gene support score"
    )

    args = parser.parse_args()

    # -----------------------------------------------------
    # Read FASTA information
    # -----------------------------------------------------
    result_df = read_fasta_files_to_dataframe(
        args.folder_path
    )

    species_family = pd.read_csv(
        args.species_family,
        sep="\t"
    )[
        [
            "species",
            "family_e_1",
            "family_e_2",
            "family_e_3"
        ]
    ]

    result_df = pd.merge(
        result_df,
        species_family,
        on='species',
        how='left'
    )

    # -----------------------------------------------------
    # Read annotation data
    # -----------------------------------------------------
    anno_data = read_annotation_file(args.anno)

    merged_df = pd.merge(
        anno_data,
        result_df,
        left_on='query',
        right_on='gene_name',
        how='inner'
    )

    os.makedirs("result", exist_ok=True)

    merged_df[
        [
            "gene_name",
            args.column,
            "family_e_1",
            "family_e_2",
            "family_e_3",
            "species"
        ]
    ].to_csv(
        "merged_df.tsv",
        sep="\t",
        index=False
    )

    # -----------------------------------------------------
    # Generate grouped GO tables
    # -----------------------------------------------------
    chunk_size = 10000

    for family in [
        "family_e_1",
        "family_e_2",
        "family_e_3",
        "species"
    ]:

        final_df = pd.DataFrame()

        for i in range(0, len(merged_df), chunk_size):

            chunk = merged_df.iloc[i:i + chunk_size]

            temp_df = chunk[
                [
                    "gene_name",
                    family,
                    args.column
                ]
            ].copy()

            temp_df = temp_df[
                temp_df[args.column] != "-"
            ]

            temp_df[args.column] = (
                temp_df[args.column]
                .str.split(",")
            )

            temp_df = (
                temp_df
                .explode(args.column)
                .reset_index(drop=True)
            )

            temp_df[args.column] = (
                temp_df[args.column]
                .str.strip()
            )

            final_df = pd.concat(
                [final_df, temp_df],
                ignore_index=True
            )

        output_path = os.path.join(
            "result",
            f"{family}.csv"
        )

        final_df.to_csv(
            output_path,
            index=False
        )

    # -----------------------------------------------------
    # Enrichment analysis
    # -----------------------------------------------------
    for file_name in os.listdir("result"):

        if file_name.endswith(".csv"):

            data = pd.read_csv(
                f"result/{file_name}",
                sep=","
            )

            path = f"result/{file_name[:-4]}"

            os.makedirs(path, exist_ok=True)

            enrichment_avoidance_all_species(
                data,
                args.column,
                output_file=f"{path}/test.csv"
            )

    # -----------------------------------------------------
    # Calculate ES scores
    # -----------------------------------------------------
    for group_name in [
        "family_e_1",
        "family_e_2",
        "family_e_3",
        "species"
    ]:

        file_path = f"result/{group_name}/test.csv"

        df = pd.read_csv(file_path)

        df["Odd ratio"] = (
            (
                df["m_species_genes"] /
                df["n_species_genes"]
            ) /
            (
                df["M_total_genes"] /
                df["N_total_genes"]
            )
        )

        df = calculate_enrichment_score(
            df,
            wp=args.wp,
            wOR=args.wOR,
            wg=args.wg
        )

        df.to_csv(
            file_path,
            sep=",",
            index=False
        )

        print(f"✅ ES calculation completed: {file_path}")


# =========================================================
# Entry
# =========================================================
if __name__ == "__main__":
    main()