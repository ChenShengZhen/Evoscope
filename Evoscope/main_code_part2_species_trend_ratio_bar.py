import os
import argparse
import pandas as pd

from pyecharts.charts import Bar, Page
from pyecharts import options as opts


# =========================================================
# Argument Parser
# =========================================================
parser = argparse.ArgumentParser(
    description="Generate species trend visualization"
)

parser.add_argument(
    "--path",
    type=str,
    default="result",
    help="Root result directory path"
)

args = parser.parse_args()

path = args.path


# =========================================================
# Read Data
# =========================================================
family_e_1 = pd.read_csv(
    os.path.join(path, "family_e_1/test.csv"),
    sep=","
)

family_e_2 = pd.read_csv(
    os.path.join(path, "family_e_2/test.csv"),
    sep=","
)

family_e_3 = pd.read_csv(
    os.path.join(path, "family_e_3/test.csv"),
    sep=","
)

species = pd.read_csv(
    os.path.join(path, "species/test.csv"),
    sep=","
)


# =========================================================
# Count Trend Types
# =========================================================
trend_counts = (
    species.groupby(['species', 'trend'])
    .size()
    .unstack(fill_value=0)
    .reindex(
        columns=[
            'avoidance',
            'not significant',
            'enrichment'
        ],
        fill_value=0
    )
)

# Total GO term number per species
species_total = trend_counts.sum(axis=1)

species_list = trend_counts.index.tolist()

avoidance_counts = (
    trend_counts['avoidance']
    .tolist()
)

not_sig_counts = (
    trend_counts['not significant']
    .tolist()
)

enrich_counts = (
    trend_counts['enrichment']
    .tolist()
)

# =========================================================
# Calculate Ratios
# =========================================================
avoidance_ratio = (
    trend_counts['avoidance'] / species_total
).fillna(0).round(4).tolist()

not_sig_ratio = (
    trend_counts['not significant'] / species_total
).fillna(0).round(4).tolist()

enrich_ratio = (
    trend_counts['enrichment'] / species_total
).fillna(0).round(4).tolist()


# =========================================================
# Visualization Function
# =========================================================
def make_single_bar(
    counts,
    ratios,
    title,
    color
):
    """
    Create a bar chart with:
    - left Y-axis: counts
    - right Y-axis: ratios
    """

    bar = (
        Bar(
            init_opts=opts.InitOpts(
                width="900px",
                height="350px",
                theme="white"
            )
        )

        .add_xaxis(species_list)

        # Count bar
        .add_yaxis(
            series_name=f"{title} count",
            y_axis=counts,
            category_gap="40%",
            color=color,
            yaxis_index=0
        )

        # Ratio bar
        .add_yaxis(
            series_name=f"{title} ratio",
            y_axis=ratios,
            category_gap="40%",
            color="#ffa500",
            yaxis_index=1
        )

        .extend_axis(
            yaxis=opts.AxisOpts(
                name="Ratio",
                min_=0,
                max_=1,
                axislabel_opts=opts.LabelOpts(
                    formatter="{value}"
                ),
                splitline_opts=opts.SplitLineOpts(
                    is_show=False
                )
            )
        )

        .set_global_opts(
            title_opts=opts.TitleOpts(
                title=title
            ),

            legend_opts=opts.LegendOpts(
                pos_top="2%"
            ),

            xaxis_opts=opts.AxisOpts(
                name="Species",
                axislabel_opts=opts.LabelOpts(
                    rotate=25
                )
            ),

            yaxis_opts=opts.AxisOpts(
                name="Term Number",
                splitline_opts=opts.SplitLineOpts(
                    is_show=True
                )
            ),

            toolbox_opts=opts.ToolboxOpts(
                feature={
                    "saveAsImage": {
                        "backgroundColor": "#ffffff",
                        "pixelRatio": 3,
                        "name": f"{title}_WhiteBG"
                    }
                }
            )
        )

        .set_series_opts(
            label_opts=opts.LabelOpts(
                is_show=False
            )
        )
    )

    return bar


# =========================================================
# Generate Charts
# =========================================================
bar_avoid = make_single_bar(
    avoidance_counts,
    avoidance_ratio,
    "avoidance",
    "#5470C6"
)

bar_not_sig = make_single_bar(
    not_sig_counts,
    not_sig_ratio,
    "not significant",
    "#91CC75"
)

bar_enrich = make_single_bar(
    enrich_counts,
    enrich_ratio,
    "enrichment",
    "#EE6666"
)


# =========================================================
# Combine Charts
# =========================================================
page = Page(
    layout=Page.DraggablePageLayout
)

page.add(
    bar_avoid,
    bar_not_sig,
    bar_enrich
)


# =========================================================
# Export HTML
# =========================================================
output_html = os.path.join(
    path,
    "species_trend_three_modules_with_ratio.html"
)

page.render(output_html)

print(f"✅ Visualization saved to: {output_html}")