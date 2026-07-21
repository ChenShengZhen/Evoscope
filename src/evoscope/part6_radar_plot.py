import os
import re
import argparse
import random

import numpy as np
import pandas as pd

from pyecharts import options as opts
from pyecharts.charts import Radar


# =========================================================
# Parse OBO File
# =========================================================
def parse_obo_to_dataframe(obo_path):
    """
    Parse an OBO file and extract GO term information.
    """
    terms = []

    with open(obo_path, "r", encoding="utf-8") as file:

        current_term = {}

        for line in file:

            line = line.strip()

            if line.startswith("[Term]"):

                if current_term:
                    terms.append(current_term)

                current_term = {}

            else:

                match = re.match(r"(\w+): (.+)", line)

                if match:

                    key, value = match.groups()

                    if key in ["id", "name", "namespace"]:
                        current_term[key] = value

        if current_term:
            terms.append(current_term)

    return pd.DataFrame(terms, columns=["id", "name", "namespace"])


# =========================================================
# Argument Parser
# =========================================================
parser = argparse.ArgumentParser(
    description="Generate GO-term radar plot for species enrichment trends"
)

parser.add_argument(
    "--path",
    type=str,
    default="result",
    help="Root result directory"
)

parser.add_argument(
    "--go_term",
    type=str,
    default="GO_term.txt",
    help="File containing GO terms (one per line)"
)

parser.add_argument(
    "--species_term",
    type=str,
    default="species_term.txt",
    help="File containing species list (one per line)"
)

parser.add_argument(
    "--output",
    type=str,
    default="radar_output.html",
    help="Output HTML file name"
)

args = parser.parse_args()

path = args.path


# =========================================================
# Load GO terms
# =========================================================
with open(args.go_term, "r", encoding="utf-8") as f:
    GO_term = [line.strip() for line in f if line.strip()]

# =========================================================
# Load species terms
# =========================================================
with open(args.species_term, "r", encoding="utf-8") as f:
    species_term = [line.strip() for line in f if line.strip()]


# =========================================================
# Read Enrichment Results
# =========================================================
species = pd.read_csv(f"{path}/species/test.csv", sep=",")


# =========================================================
# Build radar data
# =========================================================
value_a = {}

for sp in species_term:
    value_a[sp] = [[]]

    for go in GO_term:

        filtered_data = species[
            (species["species"] == sp) &
            (species["name"] == go)
        ]

        if len(filtered_data) == 0:
            value = 0
        else:
            value = filtered_data["p_avoidance"].values[0]

        value_a[sp][0].append(value)


# =========================================================
# Colors
# =========================================================
colors = {
    sp: f"rgb({random.randint(0,255)}, {random.randint(0,255)}, {random.randint(0,255)})"
    for sp in species_term
}


# =========================================================
# Radar schema
# =========================================================
c_schema = [
    {"name": go, "max": 1, "min": 0}
    for go in GO_term
]


# =========================================================
# Plot
# =========================================================
radar = Radar()
radar.add_schema(schema=c_schema, shape="circle")

for sp in species_term:
    radar.add(
        series_name=sp,
        data=value_a[sp],
        color=colors[sp],
        label_opts=opts.LabelOpts(is_show=False),
    )

radar.set_global_opts(
    title_opts=opts.TitleOpts(title="GO Enrichment Radar Plot"),
    legend_opts=opts.LegendOpts(
        pos_bottom="0%",
        orient="horizontal"
    )
)

radar.render(args.output)

print(f"Saved to: {args.output}")