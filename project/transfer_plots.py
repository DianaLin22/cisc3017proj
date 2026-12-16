"""Manuscript figures for 03_transfer.py. All values come from the exported tables."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator, StrMethodFormatter
import numpy as np

INK, MUTED, RULE = "#142D42", "#42596C", "#D9E1E7"
STYLE = {
    "inclass": ("In-class", "#274E91", "o"),
    "outclass": ("Full out-of-class", "#00786F", "s"),
    "outonly": ("Out-only", "#BB4E12", "D"),
}
LABELS = {"epitope": "Epitope", "reference": "Reference", "score": "Score",
          "epitope_species": "Epitope species", "gene": "Gene", "mhc_class": "MHC class"}


def canvas(title, note, labels, height, left, right):
    fig = plt.figure(figsize=(10, height), facecolor="white")
    fig.text(.025, 1 - .31 / height, title, fontsize=17, weight="bold", color=INK)
    fig.text(.025, .08 / height, note, fontsize=11.5, color=MUTED, va="bottom")
    ax = fig.add_axes([left, .87 / height, right - left, 1 - 1.89 / height])
    ax.set_ylim(len(labels) - .5, -.5)
    ax.set_yticks(range(len(labels)), labels)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=RULE, lw=.8, zorder=0)
    ax.tick_params(axis="both", length=0, labelsize=12, colors=INK, pad=7)
    for i in range(len(labels) + 1):
        ax.axhline(i - .5, color=RULE, lw=.8)
    return fig, ax


def save(fig, path):
    fig.savefig(path, dpi=260, facecolor="white")
    plt.close(fig)


def plot_shift(table, folder):
    data = table.pivot(index="field", columns="dataset", values="tv_pct")
    data = data.sort_values("outonly", ascending=False)
    fig, ax = canvas("Changes in composition relative to the in-class data",
                     "Total variation is half the sum of absolute percentage-point changes across all levels of a field.",
                     [LABELS[k] for k in data.index], 5.25, .215, .965)
    y = np.arange(len(data))
    for k, dy in [("outclass", -.168), ("outonly", .168)]:
        label, color, _ = STYLE[k]
        rects = ax.barh(y + dy, data[k], .27, color=color, label=f"{label} vs in-class")
        ax.bar_label(rects, fmt="%.2f", padding=4, fontsize=11.5, color=INK)
    ax.set_xlim(0, data.to_numpy().max() * 1.15)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6, min_n_ticks=4))
    ax.set_xlabel("Total variation distance (%)", labelpad=6, fontsize=12, color=INK)
    fig.legend(loc="center left", bbox_to_anchor=(.015, 1 - .66 / 5.25), ncols=2,
               fontsize=12, labelcolor=INK, frameon=False, handlelength=1.3)
    save(fig, folder / "fig06_transfer_composition.png")


def interval_plot(table, flow, labels, value, title, xlabel, note, filename, folder,
                  decimals=3, posthoc=False):
    height = 2.1 + .69 * len(labels)
    left = .312 if posthoc else .259 if value == "estimate" else .173
    fig, ax = canvas(title, note, labels, height, left, .96)
    if value != "mean":
        ax.axvline(0, color=MUTED, lw=1.35, linestyle="--")
    ticks = np.arange(len(labels))
    legend = []
    for (key, (label, color, marker)), offset in zip(STYLE.items(), (-.26, 0, .26)):
        df = table[table.dataset == key]
        lo, hi, x = df.ci_low.to_numpy(), df.ci_high.to_numpy(), df[value].to_numpy()
        yy = ticks + offset
        ax.hlines(yy, lo, hi, color=color, lw=2)
        ax.vlines(np.r_[lo, hi], np.tile(yy, 2) - .051, np.tile(yy, 2) + .051,
                  color=color, lw=1.3)
        solid = df.p_holm.to_numpy() < .05 if posthoc else np.ones(len(df), dtype=bool)
        ax.scatter(x, yy, s=51, marker=marker, facecolors=np.where(solid, color, "white"),
                   edgecolors=color, linewidths=1.6, zorder=3)
        for y, start, end, val in zip(yy, lo, hi, x):
            on_left = value == "estimate" and val < 0
            ax.annotate(f"{val:.{decimals}f}".replace("-", "−"), (start if on_left else end, y),
                        xytext=(-6 if on_left else 6, 0), ha="right" if on_left else "left",
                        textcoords="offset points", va="center", fontsize=11, color=color,
                        bbox=dict(facecolor="white", edgecolor="none", pad=.35))
        legend.append(Line2D([], [], ls="none", marker=marker, markersize=8, color=color,
                             label=f"{label}  (n = {flow[key]:,})"))
    fig.legend(handles=legend, loc="center left", bbox_to_anchor=(.013, 1 - .66 / height),
               ncols=3, frameon=False, fontsize=11.5, labelcolor=INK, columnspacing=1.45,
               handlelength=1.1, handletextpad=.3)
    low, high = ax.get_xlim()
    span = high - low
    ax.set_xlim(low - (.14 * span if value == "estimate" else 0), high + span * .13)
    step = {"mean": .05, "mean_diff": .1, "estimate": .2}[value]
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:.2f}" if value == "mean" else "{x:.1f}"))
    ax.set_xlabel(xlabel, fontsize=12, labelpad=6, color=INK)
    save(fig, folder / filename)


def make_figures(tables, folder):
    flow = tables["10_flow"].set_index("dataset").n_pairs
    plot_shift(tables["14_shift"], folder)
    desc = tables["15_descriptive"]
    interval_plot(
        desc, flow, desc.loc[desc.dataset == "inclass", "epitope_species"].tolist(), "mean",
        "Mean CDR3 length by viral epitope species", "Mean length (amino acids) with 95% CI",
        "The full sample contains the in-class pairs. Out-only excludes all pairs found in the in-class file.",
        "fig07_transfer_means.png", folder, decimals=2,
    )
    post = tables["17_posthoc"]
    labels = [f"{a} − {b}" for a, b in post.loc[post.dataset == "inclass", ["group1", "group2"]].values]
    interval_plot(
        post, flow, labels, "mean_diff", "Pairwise differences in mean CDR3 length",
        "First group minus second (amino acids) with 95% CI",
        "Filled markers indicate Holm-adjusted p < 0.05 within each set of six tests. Welch intervals are unadjusted.",
        "fig08_transfer_posthoc.png", folder, posthoc=True,
    )
    reg = tables["18_regression"].query("term != 'Intercept'")
    interval_plot(
        reg, flow, reg.loc[reg.dataset == "inclass", "contrast"].tolist(), "estimate",
        "Adjusted differences in CDR3 length", "OLS coefficient (amino acids) with HC3 95% CI",
        "Each fit adjusts for epitope species, chain and MHC class. Reference categories are CMV, TRA and MHCI.",
        "fig09_transfer_regression.png", folder,
    )
