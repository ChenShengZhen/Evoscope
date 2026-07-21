import os
import re
import argparse

import numpy as np
import pandas as pd

from pyecharts import options as opts
from pyecharts.charts import Tree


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
    description="Generate hierarchical GO tree visualization"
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
id_name = parse_obo_to_dataframe(args.obo)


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
# Store Node Values
# =========================================================
node_values = {}

dfs = [
    family_e_1,
    family_e_2,
    family_e_3,
    species
]

for df in dfs:

    for _, row in df.iterrows():

        species_name = row['species']

        p_avoidance = row['p_avoidance']

        node_values[species_name] = p_avoidance

# Root node value
node_values['total'] = 0.5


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
        "family_e_1",
        "family_e_2",
        "family_e_3"
    ]
]

species_family = species_family[
    species_family["species"].isin(
        species["species"]
    )
]


# =========================================================
# Build Hierarchical Edges
# =========================================================
edges = []

for _, row in species_family.iterrows():

    edges.append(
        ("total", row['family_e_1'])
    )

    edges.append(
        (row['family_e_1'], row['family_e_2'])
    )

    edges.append(
        (row['family_e_2'], row['family_e_3'])
    )

    edges.append(
        (row['family_e_3'], row['species'])
    )

edges = list(set(edges))


# =========================================================
# Node Color Mapping
# =========================================================
def value_to_color(value):
    """
    Convert node value into RGB color.

    Rules
    -----
    value > 0.5:
        Red gradient

    value < 0.5:
        Blue gradient

    value ≈ 0.5:
        Gray
    """

    if abs(value - 0.5) < 0.01:

        return "rgb(169,169,169)"

    elif value > 0.5:

        intensity = min(
            1.0,
            (value - 0.5) * 2
        )

        r = int(200 + 55 * intensity)
        g = int(150 - 80 * intensity)
        b = int(150 - 80 * intensity)

        return f"rgb({r},{g},{b})"

    else:

        intensity = min(
            1.0,
            (0.5 - value) * 2
        )

        r = int(150 - 80 * intensity)
        g = int(150 - 80 * intensity)
        b = int(200 + 55 * intensity)

        return f"rgb({r},{g},{b})"


# =========================================================
# Edge Color Mapping
# =========================================================
def edge_color_by_diff(
    parent_val,
    child_val
):
    """
    Generate edge color based on
    child-parent difference.
    """

    diff = child_val - parent_val

    if abs(diff) < 0.01:

        return "rgb(169,169,169)"

    elif diff < 0:

        intensity = min(
            1.0,
            abs(diff) * 2
        )

        r = int(100 * intensity)
        g = int(100 * intensity)
        b = int(200 + 55 * intensity)

        return f"rgb({r},{g},{b})"

    else:

        intensity = min(
            1.0,
            diff * 2
        )

        r = int(200 + 55 * intensity)
        g = int(100 * intensity)
        b = int(100 * intensity)

        return f"rgb({r},{g},{b})"


# =========================================================
# Fixed Edge Width
# =========================================================
def get_line_width():
    """
    Return fixed edge width.
    """

    return 3


# =========================================================
# Build Tree Structure
# =========================================================
def build_tree(edges):
    """
    Recursively build hierarchical tree structure.
    """

    tree_dict = {}

    for parent, child in edges:

        if parent not in tree_dict:
            tree_dict[parent] = []

        tree_dict[parent].append(child)

    def recursive_build(parent):

        children = tree_dict.get(parent, [])

        val = node_values.get(parent, 0)

        label = f"{parent} ({val:.2f})"

        node = {
            "name": label,

            "symbolSize": 30,

            "itemStyle": {
                "color": value_to_color(val)
            },

            "label": {
                "position": "bottom",
                "verticalAlign": "top",
                "fontSize": 14,
                "offset": [0, -15]
            }
        }

        if children:

            node["children"] = []

            for child in children:

                child_val = node_values.get(
                    child,
                    0
                )

                child_node = recursive_build(child)

                edge_color = edge_color_by_diff(
                    val,
                    child_val
                )

                line_width = get_line_width()

                child_node["lineStyle"] = {
                    "color": edge_color,
                    "width": line_width
                }

                node["children"].append(
                    child_node
                )

        return node

    root_nodes = (
        set(parent for parent, _ in edges)
        -
        set(child for _, child in edges)
    )

    return [
        recursive_build(root)
        for root in root_nodes
    ]


# =========================================================
# Generate Tree Data
# =========================================================
tree_data = build_tree(edges)


# =========================================================
# Create Tree Visualization
# =========================================================
tree = Tree(
    init_opts=opts.InitOpts(
        width="1200px",
        height="1800px",
        bg_color="white"
    )
)

tree.add(
    "Tree",
    tree_data,
    orient="LR",
    label_opts=opts.LabelOpts(
        font_size=14
    )
)


# =========================================================
# Toolbox Configuration
# =========================================================
toolbox_feature = {

    "saveAsImage": {
        "show": True,
        "title": "Save as PNG",
        "type": "png",
        "backgroundColor": "white"
    },

    "restore": {
        "show": True
    },

    "dataView": {
        "show": False
    },

    "dataZoom": {
        "show": False
    }
}


# =========================================================
# Global Plot Settings
# =========================================================
tree.set_global_opts(

    title_opts=opts.TitleOpts(
        title=f"({GO_term[0]}) Hierarchical Tree"
    ),

    tooltip_opts=opts.TooltipOpts(
        trigger="item",
        formatter="{b}"
    ),

    toolbox_opts=opts.ToolboxOpts(
        is_show=True,
        feature=toolbox_feature
    )
)


# =========================================================
# Create Output Directory
# =========================================================
os.makedirs(
    "tree_result",
    exist_ok=True
)


# =========================================================
# Export HTML
# =========================================================
html_path = (
    f"tree_result/"
    f"({GO_term[0]})_hierarchical_tree.html"
)

tree.render(html_path)

print(f"HTML saved to: {html_path}")


# =========================================================
# Optional PNG Export
# =========================================================
try:

    from pyecharts.render import make_snapshot
    from snapshot_selenium import snapshot

    png_path = (
        f"tree_result/"
        f"({GO_term[0]})_hierarchical_tree.png"
    )

    make_snapshot(
        snapshot,
        html_path,
        png_path
    )

    print(f"PNG saved to: {png_path}")

except Exception as e:

    print(
        "PNG export failed. "
        "Please install snapshot-selenium "
        "or export PNG manually from the browser."
    )

    print(e)