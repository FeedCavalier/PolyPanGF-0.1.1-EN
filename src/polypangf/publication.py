"""Publication layouts with shared panel geometry and explicit annotations."""

from collections import Counter
from math import comb

import numpy as np

from .visuals import COLORS, MISSING, PAPER, TEAL
from .visuals import heatmap, plotting, save_figure


def accumulation_rows(presence):
    """Exact expected counts for equally likely subsets of each size."""
    eligible = [sum(value == 1 for value in row) for row in presence.T if np.all(np.isfinite(row))]
    units = presence.shape[0]
    counts = Counter(eligible)
    rows = []
    for size in range(1, units + 1):
        denom = comb(units, size)
        rows.append({
            "units": size,
            "expected_pan": sum(n * (1 - comb(units - k, size) / denom) for k, n in counts.items()),
            "expected_core": sum(n * comb(k, size) / denom for k, n in counts.items()),
        })
    return rows


def pan_family_atlas(dest, *, presence, copy_values, units, datasets, classes,
                     curve, unit_label):
    """Pair presence and copy matrices on the same ordered orthogroup columns."""
    from matplotlib.patches import Patch

    plt = plotting()
    present_rows, group_count = presence.shape
    copy_rows = copy_values.shape[0]
    fig = plt.figure(figsize=(7.2, max(6.2, 3.6 + .14 * (present_rows + copy_rows))))
    sheet = fig.add_gridspec(
        3, 1, left=.12, right=.92, top=.95, bottom=.08, hspace=.68,
        height_ratios=[2.05, max(1.1, present_rows * .135), max(1.1, copy_rows * .135)],
    )
    top = sheet[0].subgridspec(1, 2, width_ratios=[1.1, 1], wspace=.50)
    occupancy = sheet[1].subgridspec(1, 2, width_ratios=[14, 1.65], wspace=.04)
    dosage = sheet[2].subgridspec(1, 2, width_ratios=[14, 1.65], wspace=.04)
    a = fig.add_subplot(top[0])
    b = fig.add_subplot(top[1])
    c = fig.add_subplot(occupancy[0])
    strip = c.inset_axes([0, 1.045, 1, .06])
    totals = fig.add_subplot(occupancy[1])
    d = fig.add_subplot(dosage[0])
    cbar = fig.add_subplot(dosage[1])
    handles = fig.add_axes([.06, .002, .88, .030])
    handles.set_axis_off()

    x = np.array([int(row["units"]) for row in curve])
    lower = np.array([float(row["expected_core"]) for row in curve])
    upper = np.array([float(row["expected_pan"]) for row in curve])
    edges = np.r_[x - .5, x[-1] + .5]
    a.stairs(lower, edges, fill=True, color=TEAL, linewidth=0, label="Shared in subset")
    a.stairs(upper, edges, baseline=lower, fill=True, color="#BDADD6",
             linewidth=0, label="Subset-variable")
    a.set(xlabel=f"Sampled {unit_label} units", ylabel="Expected groups",
          xlim=(.5, x[-1]+.5), ylim=(0, max(1, upper.max(initial=0) * 1.25)))
    a.xaxis.get_major_locator().set_params(integer=True)
    a.legend(frameon=False, fontsize=6.7, loc="upper left")
    a.set_title("A   Sampling accumulation", loc="left")

    counts = Counter(classes)
    order = [label for label in COLORS if label in counts]
    b.barh(order, [counts[label] for label in order], color=[COLORS[label] for label in order], height=.68)
    top = max(counts.values())
    for i, label in enumerate(order):
        b.text(counts[label] + .026 * top, i, str(counts[label]), va="center", fontsize=8)
    b.invert_yaxis()
    b.set(xlim=(0, top * 1.2), xlabel="Orthogroups")
    b.tick_params(axis="y", length=0)
    b.set_title("B   Coverage classes", loc="left")

    strip.set_axis_off()
    for i, label in enumerate(classes):
        strip.axvspan(i-.5, i+.5, color=COLORS.get(label, MISSING), linewidth=0)
    strip.set(xlim=(-.5, group_count-.5), ylim=(0, 1))
    strip.set_title(f"C   Occupancy across {len(units)} {unit_label} units", loc="left", pad=4)

    heatmap(c, presence, discrete=[PAPER, TEAL], vmax=1)
    c.set(xticks=[], yticks=range(present_rows), yticklabels=units)
    present_totals = np.nansum(presence, axis=1).astype(int)
    totals.barh(range(present_rows), present_totals, height=.65, color="#778C91")
    totals.set(ylim=(present_rows-.5, -.5), xlim=(0, group_count * 1.27), xticks=[], yticks=[])
    totals.set_axis_off()
    totals.set_title("Detected", fontsize=6.5, pad=3)
    for i, count in enumerate(present_totals):
        totals.text(count + group_count * .035, i, str(count), va="center", fontsize=6.5)

    mesh = heatmap(d, copy_values)
    d.set(yticks=range(copy_rows), yticklabels=datasets, xticks=[], xlabel="Same orthogroup order as panel C")
    d.set_title("D   Representation-adjusted copy number", loc="left", pad=5)
    scale = cbar.inset_axes([.12, .06, .18, .87])
    cbar.set_axis_off()
    fig.colorbar(mesh, cax=scale, label="Copies per set")
    breaks = [i-.5 for i in range(1, group_count) if classes[i] != classes[i-1]]
    for ax in (c, d):
        for boundary in breaks:
            ax.axvline(boundary, color="white", linewidth=1.0)
        ax.tick_params(axis="y", labelsize=6.5)

    keys = [Patch(color=COLORS[label], label=label) for label in order]
    keys += [Patch(facecolor=PAPER, edgecolor="#A8B7B9", label="Not detected"),
             Patch(facecolor=MISSING, label="Unevaluable")]
    handles.legend(handles=keys, frameon=False, loc="center", ncol=min(len(keys), 7), fontsize=6.5)
    save_figure(plt, fig, dest, "pan_family_atlas")
