import os
import argparse

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from scipy.cluster.hierarchy import dendrogram, linkage, set_link_color_palette
from sklearn.preprocessing import StandardScaler


# =========================================================
# Argument Parser
# =========================================================
parser = argparse.ArgumentParser(
    description="Hierarchical clustering dendrogram for species GO enrichment"
)

parser.add_argument(
    "--path",
    type=str,
    default="result",
    help="Root result directory"
)

parser.add_argument(
    "--batch",
    type=str,
    default="species",
    help="Batch folder name (e.g. species, family_e_1)"
)

parser.add_argument(
    "--n_colors",
    type=int,
    default=16,
    help="Number of cluster colors"
)

args = parser.parse_args()

path = args.path
batch = args.batch
n_colors = args.n_colors


# =========================================================
# Load Data
# =========================================================
test = pd.read_csv(f"{path}/{batch}/test.csv", sep=",")

subset = test[["species", "GO_term", "p_enrichment"]]

pivot_df = subset.pivot_table(
    index="GO_term",
    columns="species",
    values="p_enrichment"
)


# =========================================================
# Color generator
# =========================================================
def generate_hex_colors(n):
    if n > 32:
        raise ValueError("Maximum 32 colors supported")

    cmap = plt.get_cmap('tab20')
    colors = [cmap(i % 20 / 20) for i in range(n)]
    return [mcolors.rgb2hex(c[:3]) for c in colors]


# =========================================================
# Normalize (species-wise)
# =========================================================
scaler = StandardScaler()
pivot_scaled = pd.DataFrame(
    scaler.fit_transform(pivot_df.fillna(0).T),
    index=pivot_df.columns,
    columns=pivot_df.index
)

# =========================================================
# Hierarchical clustering
# =========================================================
Z = linkage(pivot_scaled, method='ward')


# =========================================================
# Color threshold (stable clustering)
# =========================================================
if len(Z) >= n_colors:
    color_threshold = Z[-(n_colors - 1), 2]
else:
    color_threshold = Z[-1, 2]

print("color_threshold:", color_threshold)


# =========================================================
# Set colors
# =========================================================
colors = generate_hex_colors(n_colors)
set_link_color_palette(colors)


# =========================================================
# Plot dendrogram
# =========================================================
plt.figure(figsize=(10, 18))

dendrogram(
    Z,
    labels=pivot_df.columns,
    color_threshold=color_threshold,
    leaf_rotation=0,
    leaf_font_size=12,
    orientation='right'
)

plt.yticks(fontstyle='italic', fontsize=12)

plt.title("Hierarchical Clustering of Species (GO Enrichment)")
plt.xlabel("Distance")
plt.ylabel("Species")

# =========================================================
# Save output
# =========================================================
os.makedirs(f"result/{batch}", exist_ok=True)

output_path = f"result/{batch}/dendrogram.pdf"
plt.savefig(output_path, format='pdf', bbox_inches='tight', dpi=300)

plt.show()

print(f"Saved to: {output_path}")