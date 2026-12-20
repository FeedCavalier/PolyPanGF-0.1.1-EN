"""Shared visual style for standard and post-run PolyPanGF figures."""

import numpy as np

INK = "#20303B"
TEAL = "#197D78"
VIOLET = "#775FA0"
OCHRE = "#BD7A32"
BLUE = "#4A77A2"
MUTED = "#596A76"
MISSING = "#DAD6E4"
PAPER = "#F2F5F4"
COLORS = {
    "Core": TEAL, "Softcore": VIOLET, "Shell": OCHRE, "Specific": BLUE,
    "Not evaluable": "#81778E", "Not detected": "#BCC7C9", "Unassigned": "#80909B",
}
FORMATS = ("pdf", "svg", "png")


def plotting():
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8,
        "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK,
        "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlepad": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#B9C6C7", "axes.linewidth": .6,
        "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 300,
    })
    return plt


def save_figure(plt, fig, dest, name):
    for suffix in FORMATS:
        fig.savefig(dest / f"{name}.{suffix}", bbox_inches="tight", pad_inches=.10)
    plt.close(fig)


def heatmap(ax, matrix, *, discrete=None, vmin=0, vmax=None, colors=None):
    """Use vector cells when practical and preserve exact matrix grid positions."""
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap

    values = np.ma.masked_invalid(matrix)
    palette = (ListedColormap(discrete) if discrete else
               LinearSegmentedColormap.from_list("PolyPanGF", colors or
                   ["#F2F6F4", "#B3D8CB", "#458F8A", "#194A62", "#373354"]))
    palette.set_bad(MISSING)
    nrows, ncols = values.shape
    cells = ax.pcolormesh(
        np.arange(ncols + 1) - .5, np.arange(nrows + 1) - .5, values,
        cmap=palette, vmin=vmin, vmax=vmax,
        linewidth=.42 if values.size <= 800 else 0,
        edgecolors="white" if values.size <= 800 else "none",
        rasterized=values.size > 30_000,
    )
    ax.set(xlim=(-.5, ncols - .5), ylim=(nrows - .5, -.5))
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return cells


def half_box(ax, samples, labels, colors, ylabel, *, mirrored=False):
    """Combine a box with an optional one-sided or mirrored density."""
    from scipy.stats import gaussian_kde

    for position, (values, color) in enumerate(zip(samples, colors)):
        values = np.asarray(values, dtype=float)
        box_position = position if mirrored else position - .10
        if values.size >= 5 and np.unique(values).size >= 3:
            grid = np.linspace(values.min(), values.max(), 100)
            density = gaussian_kde(values)(grid)
            width = .34 * density / density.max()
            inner = position - width if mirrored else position
            ax.fill_betweenx(grid, inner, position + width,
                             color=color, alpha=.35, linewidth=0)
        ax.boxplot(
            [values], positions=[box_position], widths=.18, patch_artist=True,
            manage_ticks=False, whis=1.5,
            boxprops={"facecolor": color, "edgecolor": color, "alpha": .82},
            medianprops={"color": INK, "linewidth": 1.1},
            whiskerprops={"color": color}, capprops={"color": color},
            flierprops={"marker": "s", "markersize": 2, "markerfacecolor": color,
                        "markeredgecolor": color, "alpha": .6},
        )
    ax.set(xticks=range(len(labels)), xlim=(-.55, len(labels) - .45), ylabel=ylabel)
    ax.set_xticklabels(labels, fontsize=7)
    ax.grid(axis="y", color=PAPER, linewidth=.75)
    ax.set_axisbelow(True)
