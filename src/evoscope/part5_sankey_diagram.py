import os
import re
import argparse

import numpy as np
import pandas as pd

from pyecharts import options as opts
from pyecharts.charts import Sankey


# =========================================================
# Parse OBO File
# =========================================================
def parse_obo_to_dataframe(obo_path):
    """
    Parse an OBO file and extract GO term information.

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

    return pd.DataFrame(
        terms,
        columns=['id', 'name', 'namespace']
    )


# =========================================================
# Argument Parser
# =========================================================
parser = argparse.ArgumentParser(
    description="Generate biological Sankey diagram"
)

parser.add_argument(
    "--path",
    type=str,
    default="result",
    help="Root result directory"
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
    help="Species classification file"
)

parser.add_argument(
    "--go_term",
    type=str,
    default="lignin metabolic process",
    help="Target GO term name"
)

args = parser.parse_args()

path = args.path


# =========================================================
# Read Enrichment Results
# =========================================================
family_e_1 = pd.read_csv(
    f"{path}/family_e_1/test.csv",
    sep=","
)

family_e_2 = pd.read_csv(
    f"{path}/family_e_2/test.csv",
    sep=","
)

family_e_3 = pd.read_csv(
    f"{path}/family_e_3/test.csv",
    sep=","
)

species = pd.read_csv(
    f"{path}/species/test.csv",
    sep=","
)


# =========================================================
# Read GO Annotation Information
# =========================================================
id_name = parse_obo_to_dataframe(
    args.obo
)


# =========================================================
# Merge GO Information
# =========================================================
family_e_1 = pd.merge(
    family_e_1,
    id_name,
    left_on='GO_term',
    right_on='id',
    how='inner'
)

family_e_2 = pd.merge(
    family_e_2,
    id_name,
    left_on='GO_term',
    right_on='id',
    how='inner'
)

family_e_3 = pd.merge(
    family_e_3,
    id_name,
    left_on='GO_term',
    right_on='id',
    how='inner'
)

species = pd.merge(
    species,
    id_name,
    left_on='GO_term',
    right_on='id',
    how='inner'
)


# =========================================================
# Filter Target GO Term
# =========================================================
GO_term = [args.go_term]

species = species[
    species["name"].isin(GO_term)
]

family_e_1 = family_e_1[
    family_e_1["name"].isin(GO_term)
]

family_e_2 = family_e_2[
    family_e_2["name"].isin(GO_term)
]

family_e_3 = family_e_3[
    family_e_3["name"].isin(GO_term)
]


# =========================================================
# Read Species Classification Information
# =========================================================
species_family = pd.read_csv(
    args.species_info,
    sep="\t",
    encoding="utf-8"
)[
    [
        "species",
        "中文名",
        "family_e_1",
        "family_1",
        "family_e_2",
        "family_2",
        "family_e_3",
        "family_3",
        "分类"
    ]
]

species_family = species_family[
    species_family["species"].isin(
        species["species"]
    )
]


# =========================================================
# Merge Species Information
# =========================================================
draw_data = pd.merge(
    species,
    species_family,
    on='species',
    how='inner'
)


# =========================================================
# Export Species Table
# =========================================================
draw_data[
    [
        "family_e_1",
        "family_1",
        "family_e_2",
        "family_2",
        "family_e_3",
        "family_3",
        "species"
    ]
].to_csv(
    "species.tsv",
    index=False,
    sep="\t",
    encoding="utf-8"
)


# =========================================================
# Prepare Sankey Data
# =========================================================
df = draw_data[
    [
        "family_e_1",
        "family_e_2",
        "family_e_3",
        "species",
        "m_species_genes"
    ]
].copy()

df.columns = [
    "Order",
    "Family",
    "Genus",
    "Species",
    "species_genes"
]


# =========================================================
# Generate Nodes
# =========================================================
nodes = []

for i in range(4):

    unique_values = (
        df.iloc[:, i]
        .dropna()
        .unique()
    )

    for value in unique_values:

        nodes.append({
            "name": str(value)
        })


# =========================================================
# Generate Layer Links
# =========================================================
layers_links = []

layer_pairs = [
    ("Order", "Family"),
    ("Family", "Genus"),
    ("Genus", "Species")
]

for source_col, target_col in layer_pairs:

    layer_df = (
        df.groupby(
            [source_col, target_col]
        )["species_genes"]
        .sum()
        .reset_index()
    )

    for _, row in layer_df.iterrows():

        if row["species_genes"] > 0:

            layers_links.append({

                "source": str(
                    row[source_col]
                ),

                "target": str(
                    row[target_col]
                ),

                "value": row["species_genes"]
            })


# =========================================================
# Create Sankey Diagram
# =========================================================
sankey = (
    Sankey(
        init_opts=opts.InitOpts(
            width="800px",
            height="900px",
            bg_color="white"
        )
    )

    .add(
        series_name="",

        nodes=nodes,

        links=layers_links,

        node_gap=6,

        node_width=12,

        node_align="left",

        linestyle_opt=opts.LineStyleOpts(
            opacity=0.2,
            curve=0.4,
            color="source"
        ),

        label_opts=opts.LabelOpts(
            font_size=13,
            position="right",
            color="#000000",
            margin=12
        )
    )

    .set_global_opts(

        title_opts=opts.TitleOpts(
            title="Order → Family → Genus → Species",
            subtitle="",
            pos_left="center"
        ),

        toolbox_opts=opts.ToolboxOpts(

            is_show=True,

            feature={

                "saveAsImage": {

                    "title": "Save as PNG",

                    "name": "Biology_Sankey",

                    "backgroundColor": "#ffffff",

                    "pixelRatio": 3,

                    "excludeComponents": [
                        "toolbox",
                        "dataZoom",
                        "grid"
                    ]
                },

                "dataView": {},

                "dataZoom": {},

                "restore": {}
            }
        )
    )
)


# =========================================================
# Create Output Directory
# =========================================================
os.makedirs(
    "sankey_result",
    exist_ok=True
)


# =========================================================
# Export HTML
# =========================================================
html_output = (
    f"sankey_result/"
    f"({GO_term[0]})_biology_sankey.html"
)

sankey.render(html_output)

print(f"Sankey diagram saved to: {html_output}")