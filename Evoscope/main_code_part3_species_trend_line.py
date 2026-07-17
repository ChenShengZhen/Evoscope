import argparse
import os

import numpy as np
import pandas as pd

from pyecharts.charts import Line
from pyecharts import options as opts
from pyecharts.globals import ThemeType


# =========================================================
# Argument Parser
# =========================================================
parser = argparse.ArgumentParser(
    description="Generate odd ratio distribution visualization"
)

parser.add_argument(
    "--path",
    type=str,
    default="result",
    help="Root result directory"
)

args = parser.parse_args()

path = args.path


# =========================================================
# Read Data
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
# Prepare Odd Ratio Data
# =========================================================
df = species.copy()

df['Odd ratio'] = pd.to_numeric(
    df['Odd ratio'],
    errors='coerce'
)

df = df.dropna(
    subset=['Odd ratio']
)


# =========================================================
# Generate Distribution Table
# =========================================================
species_data = {}

results = []

x_axis = (
    [f"{i:.1f}-{i + 0.1:.1f}" for i in np.arange(0, 5, 0.1)]
    + [">5.0"]
)

for sp in df['species'].unique():

    sub = df[
        df['species'] == sp
    ]['Odd ratio']

    bins_0_5 = np.arange(0, 5.1, 0.1)

    hist_0_5, _ = np.histogram(
        sub,
        bins=bins_0_5
    )

    count_gt5 = (sub > 5).sum()

    hist_total = np.append(
        hist_0_5,
        count_gt5
    )

    for interval, count in zip(
        x_axis,
        hist_total
    ):

        results.append({
            'species': sp,
            'interval': interval,
            'count': int(count)
        })

    species_data[sp] = hist_total.tolist()


# =========================================================
# Save Distribution Table
# =========================================================
result_df = (
    pd.DataFrame(results)
    .sort_values(['species', 'interval'])
    .reset_index(drop=True)
)

table_output = os.path.join(
    path,
    "species_odd_ratio_distribution_table.csv"
)

result_df.to_csv(
    table_output,
    index=False
)

print(f"Distribution table saved to: {table_output}")


# =========================================================
# Create Line Plot
# =========================================================
line = (
    Line(
        init_opts=opts.InitOpts(
            width="1400px",
            height="600px",
            theme=ThemeType.WHITE,
            bg_color="#ffffff"
        )
    )
    .add_xaxis(x_axis)
)

for sp, y_data in species_data.items():

    line.add_yaxis(
        series_name=sp,
        y_axis=y_data,
        is_symbol_show=False,
        linestyle_opts=opts.LineStyleOpts(
            width=2
        ),
        areastyle_opts=opts.AreaStyleOpts(
            opacity=0.3
        )
    )


# =========================================================
# Global Plot Settings
# =========================================================
line.set_global_opts(

    title_opts=opts.TitleOpts(
        title="Comparison of Odd Ratio Distributions Among Species",
        pos_left="5%",
        pos_top="0%"
    ),

    xaxis_opts=opts.AxisOpts(
        name="Odd Ratio Interval",
        axislabel_opts=opts.LabelOpts(
            rotate=45,
            font_size=10
        )
    ),

    yaxis_opts=opts.AxisOpts(
        name="Frequency"
    ),

    legend_opts=opts.LegendOpts(
        pos_bottom="20%",
        pos_left="50%",
        orient="vertical",
        item_width=60,
        item_height=12
    ),

    toolbox_opts=opts.ToolboxOpts(
        is_show=True,
        feature={

            "saveAsImage": {
                "title": "Save as PNG",
                "name": "OddRatio_WhiteBG",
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
    ),

    datazoom_opts=[
        opts.DataZoomOpts()
    ]
)


# =========================================================
# Export HTML
# =========================================================
html_output = os.path.join(
    path,
    "species_odd_ratio_distribution_white.html"
)

line.render(html_output)

print(f"Visualization saved to: {html_output}")