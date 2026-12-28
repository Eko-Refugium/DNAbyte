
import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# --------------------------------------------------
# 1. Load and prepare the dataset
# --------------------------------------------------

CSV_FILE = "./simulations/simulation_results_E2/E2_summary_20261007_131807.csv"  # Change to your CSV filename
OUTPUT_DIR = "dna_recovery_graphs"


os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(f"{OUTPUT_DIR}/heatmaps", exist_ok=True)

df = pd.read_csv(CSV_FILE)

# Recovery in the supplied dataset is a proportion from 0 to 1.
df["recovery_pct"] = pd.to_numeric(
    df["recovery_rate"], errors="coerce"
) * 100

df["total_error_rate"] = pd.to_numeric(
    df["total_error_rate"], errors="coerce"
)

df["dna_cost_nt_per_bit"] = pd.to_numeric(
    df["dna_cost_nt_per_bit"], errors="coerce"
)

sns.set_theme(style="whitegrid", context="notebook")

encodings = sorted(df["encoding"].dropna().unique())
profiles = sorted(df["error_profile"].dropna().unique())

# A distinct row for each encoding/configuration combination
df["method"] = (
    df["encoding"].astype(str)
    + " | "
    + df["configuration"].astype(str)
)



# ============================================================
# RECOVERY VS ERROR RATE: ALL ENCODING CONFIGURATIONS
# ============================================================

for profile in profiles:

    sub = df[
        (df["error_profile"] == profile)
        & (df["total_error_rate"] > 0)
        & df["recovery_pct"].notna()
    ].copy()

    if sub.empty:
        continue

    fig, ax = plt.subplots(figsize=(12, 8))

    # Each line represents one encoding/configuration.
    # Repeated measurements at the same error rate are averaged.
    for (encoding, config), group in sub.groupby(
        ["encoding", "configuration"]
    ):
        curve = (
            group.groupby("total_error_rate", as_index=False)
            ["recovery_pct"]
            .mean()
            .sort_values("total_error_rate")
        )

        ax.plot(
            curve["total_error_rate"],
            curve["recovery_pct"],
            marker="o",
            markersize=3,
            linewidth=1.2,
            alpha=0.75,
            label=f"{encoding} | {config}"
        )

    ax.set_xscale("log")
    ax.set_ylim(-2, 102)

    ax.set_xlabel("Total error rate (log scale)")
    ax.set_ylabel("Recovery rate (%)")
    ax.set_title(
        f"Recovery vs Total Error Rate — All Configurations\n"
        f"Error profile: {profile}"
    )

    ax.grid(True, which="major", alpha=0.25)
    ax.grid(True, which="minor", alpha=0.10)

    # Put the legend outside the plotting area
    ax.legend(
        title="Encoding | Configuration",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        fontsize=7,
        ncol=1
    )

    plt.tight_layout()

    safe_profile = (
        str(profile).lower()
        .replace(" ", "_")
        .replace("+", "plus")
    )

    fig.savefig(
        f"{OUTPUT_DIR}/recovery_vs_error_all_{safe_profile}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)


# ============================================================
# HEATMAPS: SOFTER, COLOUR-BLIND-FRIENDLY COLOURS
# ============================================================

for profile in profiles:
    sub = df[df["error_profile"] == profile].copy()

    heatmap = sub.pivot_table(
        index="method",
        columns="total_error_rate",
        values="recovery_pct",
        aggfunc="mean"
    )

    heatmap = heatmap.reindex(
        columns=sorted(heatmap.columns)
    )

    row_order = (
        sub[["method", "encoding", "configuration"]]
        .drop_duplicates()
        .sort_values(["encoding", "configuration"])["method"]
        .tolist()
    )

    heatmap = heatmap.reindex(
        index=[m for m in row_order if m in heatmap.index]
    )

    # Extract redundancy information for each method
    method_redundancy = {}
    for method in heatmap.index:
        config = sub[sub["method"] == method]["configuration"].iloc[0] if any(sub["method"] == method) else ""
        redundancy_match = re.search(r"add_redundancy=(True|False)", str(config), re.IGNORECASE)
        has_redundancy = redundancy_match and redundancy_match.group(1).lower() == "true"
        method_redundancy[method] = has_redundancy

    fig_height = max(7, 0.28 * len(heatmap))

    fig, ax = plt.subplots(
        figsize=(18, fig_height)
    )

    sns.heatmap(
        heatmap,
        ax=ax,
        cmap="viridis",
        vmin=0,
        vmax=100,
        mask=heatmap.isna(),
        linewidths=0,
        cbar_kws={
            "label": "Recovery rate (%)",
            "shrink": 0.8
        }
    )
    
    # Group labels by encoding - show encoding name spanning multiple rows with visual grouping
    encoding_positions = {}
    encoding_ranges = {}
    current_encoding = None
    current_start = None
    
    for i, label in enumerate(heatmap.index):
        encoding = label.split(" | ")[0].strip()
        
        if encoding != current_encoding:
            if current_encoding is not None:
                encoding_ranges[current_encoding] = (current_start, i - 1)
            current_encoding = encoding
            current_start = i
            encoding_positions[encoding] = i
    
    # Finish the last encoding group
    if current_encoding is not None:
        encoding_ranges[current_encoding] = (current_start, len(heatmap.index) - 1)
    
    # Remove all y-axis ticks and labels first
    ax.set_yticks([])
    ax.set_yticklabels([])
    
    # Add spanning labels for each encoding group with visual connection
    for encoding, (start, end) in encoding_ranges.items():
        mid = (start + end) / 2
        
        # Draw vertical line connecting to the group
        ax.plot(
            [-1.2, -1.0],
            [start - 0.5, start - 0.5],
            'gray',
            linewidth=1.5,
            clip_on=False
        )
        ax.plot(
            [-1.2, -1.0],
            [end + 0.5, end + 0.5],
            'gray',
            linewidth=1.5,
            clip_on=False
        )
        ax.plot(
            [-1.2, -1.2],
            [start - 0.5, end + 0.5],
            'gray',
            linewidth=1.5,
            clip_on=False
        )
        
        # Add label that spans the group
        ax.text(
            -1.5, mid,
            encoding,
            fontsize=11,
            rotation=0,
            weight='bold',
            ha='right',
            va='center',
            clip_on=False
        )
    
    # Add redundancy indicators (colored rectangle) for methods with redundancy enabled
    # Position them on the left edge of the heatmap area, within the visible region
    for i, method in enumerate(heatmap.index):
        if method_redundancy.get(method, False):
            # Draw a red rectangle patch to indicate redundancy
            from matplotlib.patches import Rectangle
            rect = Rectangle(
                (0.1, i + 0.1), 0.8, 0.8,
                linewidth=2,
                edgecolor='red',
                facecolor='none',
                zorder=10
            )
            ax.add_patch(rect)

    ax.set_title(
        f"Recovery Across Error Rates\nError profile: {profile}\n[Red box] = Redundancy Enabled",
        fontsize=12
    )
    ax.set_xlabel("Total error rate")
    ax.set_ylabel("Encoding | Configuration")

    n_rates = len(heatmap.columns)
    step = max(1, int(np.ceil(n_rates / 15)))

    for i, label in enumerate(ax.get_xticklabels()):
        if i % step == 0:
            label.set_rotation(45)
            label.set_ha("right")
        else:
            label.set_visible(False)

    plt.tight_layout()

    safe_profile = (
        str(profile).lower()
        .replace(" ", "_")
        .replace("+", "plus")
    )

    fig.savefig(
        f"{OUTPUT_DIR}/heatmaps/heatmap_{safe_profile}.png",
        dpi=300,
        bbox_inches="tight"
    )
    plt.close(fig)

# ============================================================
# 3. FIND THE LAST ERROR RATE ABOVE A RECOVERY THRESHOLD
# ============================================================

def find_recovery_frontier(data, threshold):
    """
    For each encoding, configuration and error profile,
    find the highest tested total error rate where recovery
    is at least the specified threshold.

    threshold is expressed as a percentage, e.g. 90 or 100.
    """

    group_cols = [
        "encoding",
        "configuration",
        "error_profile"
    ]

    eligible = data[
        data["recovery_pct"] >= threshold
    ].copy()

    # Keep the highest error rate that meets the threshold
    idx = eligible.groupby(group_cols)[
        "total_error_rate"
    ].idxmax()

    result = eligible.loc[idx].copy()

    # Preserve parsed configuration parameters for plotting
    parameter_cols = [
        col for col in ["redundancy", "rs_num", "coderate",
                        "reed_solo_percentage", "c1"]
        if col in result.columns
    ]

    result = result.rename(
        columns={
            "total_error_rate": "max_error_rate_at_threshold",
            "recovery_pct": "recovery_at_frontier_pct",
            "dna_cost_nt_per_bit": "dna_cost_nt_per_bit"
        }
    )

    result["recovery_threshold_pct"] = threshold

    return result[
        [
            "encoding",
            "configuration",
            "error_profile",
            "recovery_threshold_pct",
            "max_error_rate_at_threshold",
            "recovery_at_frontier_pct",
            "dna_cost_nt_per_bit",
            "successful_runs",
            "total_runs"
        ] + parameter_cols
    ]


# Calculate the 100% and 90% frontiers separately
# Include points where error rate = 0 (perfect recovery with no tolerance)
frontier_100 = find_recovery_frontier(df, 100)

# Add points from error_rate=0 for 100% recovery
df_zero = df[(df["total_error_rate"] == 0) & (df["recovery_pct"] == 100)].copy()
if not df_zero.empty:
    df_zero_frontier = df_zero[[
        "encoding",
        "configuration",
        "error_profile",
        "recovery_pct",
        "dna_cost_nt_per_bit",
        "successful_runs",
        "total_runs"
    ]].drop_duplicates().copy()
    
    df_zero_frontier.columns = [
        "encoding",
        "configuration",
        "error_profile",
        "recovery_at_frontier_pct",
        "dna_cost_nt_per_bit",
        "successful_runs",
        "total_runs"
    ]
    
    df_zero_frontier["recovery_threshold_pct"] = 100
    df_zero_frontier["max_error_rate_at_threshold"] = 0
    
    # Combine with main frontier
    frontier_100 = pd.concat([
        frontier_100,
        df_zero_frontier[[col for col in frontier_100.columns if col in df_zero_frontier.columns]]
    ], ignore_index=True)
    
    # Remove duplicates keeping one entry per unique encoding/configuration/error_profile
    frontier_100 = frontier_100.drop_duplicates(
        subset=["encoding", "configuration", "error_profile"],
        keep="first"
    )

frontier_90 = find_recovery_frontier(df, 90)

frontier_100.to_csv(
    f"{OUTPUT_DIR}/frontier_100_percent.csv",
    index=False
)

frontier_90.to_csv(
    f"{OUTPUT_DIR}/frontier_90_percent.csv",
    index=False
)
# ============================================================
# SIMPLIFIED SCATTER: DNA COST VS ERROR TOLERANCE
# Emphasise configuration strength, not redundancy details
# ============================================================


from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

# --------------------------------------------------
# Scatterplot: encoding colour + strength intensity
# --------------------------------------------------

import re

def parse_configuration(config):
    """Extract parameters stored in the configuration string."""
    config = str(config)

    result = {}

    # Extract Boolean redundancy setting
    redundancy = re.search(
        r"add_redundancy=(True|False)", config, re.IGNORECASE
    )
    result["redundancy"] = (
        redundancy.group(1).lower() == "true"
        if redundancy else None
    )

    # Extract numeric parameter values
    for name, value in re.findall(
        r"([a-zA-Z_]+)=(-?\d+(?:\.\d+)?)", config
    ):
        result[name.lower()] = float(value)

    return result


parsed = df["configuration"].apply(parse_configuration)
config_params = pd.DataFrame(parsed.tolist(), index=df.index)

df = pd.concat([df, config_params], axis=1)

import re
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

def plot_frontier_scatter(frontier, threshold):

    plot_data = frontier.dropna(
        subset=[
            "dna_cost_nt_per_bit",
            "max_error_rate_at_threshold",
            "encoding",
            "configuration"
        ]
    ).copy()

    # Separate points with zero error tolerance from the rest
    zero_error_points = plot_data[plot_data["max_error_rate_at_threshold"] == 0].copy()
    plot_data = plot_data[plot_data["dna_cost_nt_per_bit"] > 0].copy()

    if plot_data.empty and zero_error_points.empty:
        print(f"No valid data for {threshold}% recovery.")
        return

    # Extract configuration parameters from the string
    def get_param(config, param):
        match = re.search(
            rf"(?:^|_){re.escape(param)}=(-?\d+(?:\.\d+)?)",
            str(config),
            re.IGNORECASE
        )
        return float(match.group(1)) if match else np.nan

    def get_redundancy(config):
        match = re.search(
            r"add_redundancy=(True|False)",
            str(config),
            re.IGNORECASE
        )
        if match is None:
            return "Not specified"
        return "With redundancy" if match.group(1).lower() == "true" \
            else "Without redundancy"

    # Process both regular and zero-error points
    for data in [plot_data, zero_error_points]:
        if data.empty:
            continue
        data["rs_num"] = data["configuration"].apply(
            lambda x: get_param(x, "rs_num")
        )
        data["coderate"] = data["configuration"].apply(
            lambda x: get_param(x, "coderate")
        )
        data["redundancy_label"] = data["configuration"].apply(
            get_redundancy
        )

    # Select the relevant strength parameter for each encoding.
    # Higher values are treated as stronger, as confirmed.

    def strength_value(row):
        encoding = str(row["encoding"]).lower()

        # Map each encoding to its own configuration parameter
        parameter_map = {
            "church": "rs_num",
            "hedges": "coderate",
            "no_homopolymer": "reed_solo_percentage",
            "max_density": "reed_solo_percentage",
            "gcplus": "c1",
            "goldman": "mean",
            "yinyang": "mean",
            "wukong": "rs_num"
        }

        parameter = parameter_map.get(encoding)

        if parameter is None or parameter not in row.index:
            return np.nan

        return pd.to_numeric(row[parameter], errors="coerce")


    plot_data["strength"] = plot_data.apply(strength_value, axis=1)
    zero_error_points["strength"] = zero_error_points.apply(strength_value, axis=1)

    # Rank strengths within each encoding so that each encoding
    # uses its own light-to-dark colour scale.
    plot_data["strength_norm"] = np.nan
    zero_error_points["strength_norm"] = np.nan

    for encoding, indices in plot_data.groupby("encoding").groups.items():
        vals = plot_data.loc[indices, "strength"]
        valid = vals.notna()

        if valid.sum() == 0:
            continue

        ranks = vals[valid].rank(method="average", pct=True)
        plot_data.loc[ranks.index, "strength_norm"] = ranks

    for encoding, indices in zero_error_points.groupby("encoding").groups.items():
        vals = zero_error_points.loc[indices, "strength"]
        valid = vals.notna()

        if valid.sum() == 0:
            continue

        ranks = vals[valid].rank(method="average", pct=True)
        zero_error_points.loc[ranks.index, "strength_norm"] = ranks

    # Other encodings without a defined strength parameter use
    # a neutral middle intensity until their parameter is mapped.
    plot_data["strength_norm"] = plot_data["strength_norm"].fillna(0.5)
    zero_error_points["strength_norm"] = zero_error_points["strength_norm"].fillna(0.5)

    encodings_present = sorted(plot_data["encoding"].unique())
        
    from matplotlib.colors import to_rgb

    # Generate a distinct base colour for EVERY encoding in the data
    encodings_present = sorted(plot_data["encoding"].dropna().unique())

    base_colours = sns.color_palette(
        "husl",
        n_colors=len(encodings_present)
    )

    palette = dict(zip(encodings_present, base_colours))


    marker_map = {
        "With redundancy": "s",
        "Without redundancy": "o",
        "Not specified": "D"
    }

        
    fig, ax = plt.subplots(figsize=(12, 8))

    for _, point in plot_data.iterrows():

        # Get the base colour for this encoding
        base = np.array(to_rgb(palette[point["encoding"]]))

        # Weak = pale; strong = saturated
        intensity = 0.08 + 0.92 * point["strength_norm"]
        colour = 1 - intensity * (1 - base)

        # Select marker according to redundancy
        marker = marker_map.get(
            point["redundancy_label"], "D"
        )

        ax.scatter(
            point["dna_cost_nt_per_bit"],
            point["max_error_rate_at_threshold"],
            color=colour,
            marker=marker,
            s=90,
            edgecolors="black",
            linewidths=0.5,
            alpha=0.95
        )

    # Plot zero-error tolerance points in the same format
    if not zero_error_points.empty:
        # Process zero-error points the same way
        for _, point in zero_error_points.iterrows():
            
            # Get the base colour for this encoding
            base = np.array(to_rgb(palette[point["encoding"]]))
            
            # Weak = pale; strong = saturated (treat all zero-error points as neutral strength)
            intensity = 0.08 + 0.92 * point["strength_norm"]
            colour = 1 - intensity * (1 - base)
            
            # Select marker according to redundancy
            marker = marker_map.get(
                point.get("redundancy_label", "Not specified"), "D"
            )
            
            # Plot at y = 1e-6 (very small but visible on log scale)
            ax.scatter(
                point["dna_cost_nt_per_bit"],
                1e-6,
                color=colour,
                marker=marker,
                s=90,
                edgecolors="black",
                linewidths=0.5,
                alpha=0.95
            )


    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("DNA cost (nucleotides per bit, log scale)")
    ax.set_ylabel("Maximum tolerated error rate (log scale)")
    ax.set_title(f"DNA Cost vs Error Tolerance — {threshold}% Recovery")

    # Encoding legend
    encoding_handles = [
        Line2D(
            [0], [0], marker="o", linestyle="",
            color=palette[e], markeredgecolor="black",
            markersize=8, label=e
        )
        for e in encodings_present
    ]
    legend1 = ax.legend(
        handles=encoding_handles, title="Encoding",
        loc="upper left", bbox_to_anchor=(1.02, 1)
    )
    ax.add_artist(legend1)

    # Redundancy legend
    redundancy_handles = [
        Line2D(
            [0], [0], marker=m, linestyle="", color="grey",
            markeredgecolor="black", markersize=8, label=l
        )
        for l, m in marker_map.items()
    ]
    
    ax.legend(
        handles=redundancy_handles, title="Redundancy",
        loc="upper left", bbox_to_anchor=(1.02, 0.55)
    )

    ax.grid(True, which="major", alpha=0.25)
    ax.grid(True, which="minor", alpha=0.10)
    plt.tight_layout()

    fig.savefig(
        f"{OUTPUT_DIR}/scatter_frontier_{threshold}_percent.png",
        dpi=300,
        bbox_inches="tight"
    )
    plt.close(fig)


plot_frontier_scatter(frontier_100, 100)
plot_frontier_scatter(frontier_90, 90)

# ============================================================
# 5. OPTIONAL: COMPARE 90% AND 100% FRONTIERS
# ============================================================

comparison = pd.concat(
    [frontier_100, frontier_90],
    ignore_index=True
)

comparison.to_csv(
    f"{OUTPUT_DIR}/all_recovery_frontiers.csv",
    index=False
)

print("\nAnalysis complete.")
print(f"Heatmaps: {OUTPUT_DIR}/heatmaps/")
print(f"100% frontier points: {len(frontier_100)}")
print(f"90% frontier points: {len(frontier_90)}")
print(f"All results saved to: {OUTPUT_DIR}/")
