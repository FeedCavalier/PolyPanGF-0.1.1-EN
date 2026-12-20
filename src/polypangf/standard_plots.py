"""Standard plots for pan-family outputs."""

from collections import defaultdict
import json
from pathlib import Path
from textwrap import fill

import numpy as np

from .core import read_tsv, save_json
from .pan import CLASSES
from .publication import pan_family_atlas
from .visuals import COLORS, INK, MISSING, PAPER, TEAL, VIOLET
from .visuals import half_box, heatmap, plotting, save_figure

SHORT = {
    "Core": "Core", "Softcore": "Soft", "Shell": "Shell", "Specific": "Spec.",
    "Unassigned": "Unasg.", "Not evaluable": "N/E", "Not detected": "Absent",
}


def category_runs(labels):
    start = 0
    for i in range(1, len(labels) + 1):
        if i == len(labels) or labels[i] != labels[start]:
            yield start, i, labels[start]
            start = i


def class_strip(ax, classes, *, vertical=False):
    if not classes:
        return
    strip = ax.inset_axes([-.035, 0, .025, 1] if vertical else [0, 1.02, 1, .035])
    strip.set_axis_off()
    for start, stop, category in category_runs(classes):
        low, high = start / len(classes), stop / len(classes)
        if vertical:
            strip.axhspan(1 - high, 1 - low, color=COLORS.get(category, MISSING), linewidth=0)
            ax.axhline(stop - .5, color="white", linewidth=.85)
        else:
            strip.axvspan(low, high, color=COLORS.get(category, MISSING), linewidth=0)
            ax.axvline(stop - .5, color="white", linewidth=.85)
    strip.set(xlim=(0, 1), ylim=(0, 1))


def class_legend(ax, classes, *, status=False):
    from matplotlib.patches import Patch

    handles = [Patch(color=COLORS[x], label=x) for x in CLASSES if x in classes]
    if status:
        handles += [Patch(facecolor=PAPER, edgecolor="#B9C6C7", label="Not detected"),
                    Patch(facecolor=MISSING, label="Unevaluable")]
    if handles:
        ax.legend(handles=handles, frameon=False, fontsize=6.5, loc="upper left",
                  bbox_to_anchor=(0, -0.22), ncol=min(4, len(handles)))


def plot(cfg, dest):
    plt = plotting()
    root = Path(cfg["output"])
    figures = []

    def save(fig, name, title):
        save_figure(plt, fig, dest, name)
        figures.append({"file": name, "title": title})

    summary = json.loads((root / "pan/summary.json").read_text())
    classes = [c for c in CLASSES if summary["classes"].get(c)]
    fig, (strip, labels) = plt.subplots(
        2, 1, figsize=(7.2, 1.7), layout="constrained",
        gridspec_kw={"height_ratios": [1, 1.2]},
    )
    cursor = 0
    total = sum(summary["classes"].values())
    for i, category in enumerate(classes):
        count = summary["classes"][category]
        strip.barh(0, count, left=cursor, height=.55, color=COLORS[category],
                   edgecolor="white", linewidth=1)
        cursor += count
        x = (i + .5) / len(classes)
        labels.text(x, .63, f"{count:,}", color=COLORS[category], fontsize=15,
                    fontweight="bold", ha="center")
        labels.text(x, .16, category, ha="center", fontsize=7)
    strip.set(xlim=(0, max(1, total)), ylim=(-.42, .42))
    strip.set_axis_off()
    labels.set_axis_off()
    if not classes:
        labels.text(.5, .5, "No orthogroups", ha="center")
    strip.set_title(f"Pan-family composition  /  {total:,} orthogroups", loc="left")
    save(fig, "coverage_classes", "Pan-family composition")

    curve = read_tsv(root / "pan/accumulation.tsv")
    x = [int(row["units"]) for row in curve]
    upper = [float(row["expected_pan"]) for row in curve]
    shared = [float(row["expected_core"]) for row in curve]
    fig, ax = plt.subplots(figsize=(5.2, 3), layout="constrained")
    ax.fill_between(x, 0, shared, step="mid", color=TEAL, label="Shared by all sampled units")
    ax.fill_between(x, shared, upper, step="mid", color="#B6ACD2", label="Detected in part of the subset")
    ax.set(xlabel=f"Number of {summary['unit']} units", ylabel="Expected orthogroups",
           ylim=(0, max(1, max(upper, default=0) * 1.06)))
    ax.xaxis.get_major_locator().set_params(integer=True)
    ax.legend(frameon=False, loc="best", fontsize=7)
    ax.set_title("Expected accumulation", loc="left")
    save(fig, "accumulation", "Exact expected accumulation")

    group_info = {row["group"]: row for row in read_tsv(root / "pan/groups.tsv")}
    group_order = sorted(group_info, key=lambda g: (
        CLASSES.index(group_info[g]["class"]), -float(group_info[g]["occupancy"]), g,
    ))
    group_classes = [group_info[g]["class"] for g in group_order]
    presence = {row["group"]: row for row in read_tsv(root / "pan/presence.tsv")}
    if presence:
        columns = [key for key in next(iter(presence.values())) if key != "group"]
        presence_values = np.array([[float(presence[g][c] or "nan") for g in group_order] for c in columns])
        matrix = presence_values
        fig, ax = plt.subplots(figsize=(7.2, max(2, len(columns) * .23 + 1.3)), layout="constrained")
        heatmap(ax, matrix, discrete=[PAPER, TEAL], vmax=1)
        ax.set(yticks=range(len(columns)), yticklabels=columns, xticks=[], xlabel="Orthogroups")
        class_strip(ax, group_classes)
        class_legend(ax, group_classes, status=True)
        save(fig, "presence_matrix", "Family occupancy")

    copy_rows = read_tsv(root / "pan/copy_representation.tsv")
    if copy_rows:
        datasets = list(dict.fromkeys(row["dataset"] for row in copy_rows))
        lookup = {(row["dataset"], row["group"]): float(row["copies_per_represented_set"] or "nan")
                  for row in copy_rows}
        matrix = np.array([[lookup[(dataset, g)] for g in group_order] for dataset in datasets])
        fig, ax = plt.subplots(figsize=(7.2, max(2, len(datasets) * .23 + 1.3)), layout="constrained")
        mappable = heatmap(ax, matrix)
        ax.set(yticks=range(len(datasets)), yticklabels=datasets, xticks=[], xlabel="Orthogroups")
        class_strip(ax, group_classes)
        class_legend(ax, group_classes)
        fig.colorbar(mappable, ax=ax, label="Copies per represented set", shrink=.8)
        save(fig, "copy_representation", "Representation-adjusted descriptive copy counts")
        if presence and curve:
            pan_family_atlas(dest, presence=presence_values, copy_values=matrix,
                             units=columns, datasets=datasets, classes=group_classes,
                             curve=curve, unit_label=summary["unit"])
            figures.insert(0, {"file": "pan_family_atlas", "title": "Pan-family composition and retention"})

    properties = root / "properties/protein_properties.tsv"
    if properties.is_file():
        rows = read_tsv(properties)
        assignments = {row["uid"]: row["coverage_class"] for row in read_tsv(root / "pan/loci.tsv")}
        fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), layout="constrained")
        definitions = [("length_aa", "Protein length (aa)"), ("pI", "Theoretical pI"), ("GRAVY", "GRAVY")]
        for letter, ax, (key, label) in zip("ABC", axes, definitions):
            by_class = defaultdict(list)
            for row in rows:
                if row[key] != "" and row["uid"] in assignments:
                    by_class[assignments[row["uid"]]].append(float(row[key]))
            order = [c for c in CLASSES if by_class[c]]
            if order:
                half_box(ax, [by_class[c] for c in order],
                         [f"{SHORT[c]}\n{len(by_class[c])}" for c in order], [COLORS[c] for c in order], label)
                ax.set_xlabel("Class / loci")
            ax.set_title(letter, loc="left")
        save(fig, "protein_properties", "Protein properties by occupancy class")

    expression_file = root / "expression/locus_stage_expression.tsv"
    if cfg.get("expression") is not None and expression_file.is_file():
        rows = [row for row in read_tsv(expression_file) if row["status"] == "matched"]
        stages = json.loads((root / "expression/summary.json").read_text())["stages"]
        if rows:
            rows.sort(key=lambda row: (CLASSES.index(row["class"]),
                                       int(np.argmax([float(row[s]) for s in stages])), row["gene_id"]))
            matrix = np.log2(1 + np.array([[float(row[s]) for s in stages] for row in rows]))
            fig, ax = plt.subplots(figsize=(6, max(2.6, min(12, len(rows) * .2 + 1.1))), layout="constrained")
            image = heatmap(ax, matrix)
            ax.set(xticks=range(len(stages)), xticklabels=stages, xlabel="Stage")
            ax.tick_params(axis="x", labelrotation=40)
            gene_labels = [row["gene_id"] for row in rows] if len(rows) <= 40 else []
            ax.set(yticks=range(len(gene_labels)), yticklabels=gene_labels)
            ax.yaxis.tick_right()
            class_strip(ax, [row["class"] for row in rows], vertical=True)
            class_legend(ax, [row["class"] for row in rows])
            fig.colorbar(image, ax=ax, label="log2(stage mean + 1)", shrink=.78)
            save(fig, "expression", "Stage-average expression")

    enrich_file = root / "enrichment/significant.tsv"
    if cfg.get("enrichment") is not None and enrich_file.is_file():
        rows = sorted(read_tsv(enrich_file), key=lambda r: (float(r["qvalue"]), r["category"], r["term"]))
        if rows:
            label = [fill(f'{r["description"] or r["term"]}  [{r["category"]}]', 35) for r in rows]
            fractions = [int(r["overlap"]) / int(r["foreground"]) for r in rows]
            significance = [-np.log10(max(float(r["qvalue"]), 1e-300)) for r in rows]
            fig, (ax, qax) = plt.subplots(1, 2, figsize=(7.2, max(2.2, len(rows) * .29 + 1)),
                                          sharey=True, layout="constrained",
                                          gridspec_kw={"width_ratios": [3, 1]})
            ax.barh(range(len(rows)), fractions, color=[COLORS.get(r["category"], TEAL) for r in rows], height=.56)
            ax.set(yticks=range(len(rows)), yticklabels=label, xlabel="Annotated foreground fraction", xlim=(0, 1.10))
            for i, value in enumerate(fractions):
                ax.text(value+.015, i, str(rows[i]["overlap"]), fontsize=7, va="center", color=INK)
            ax.set_title("A   Gene fraction and count", loc="left")
            ax.invert_yaxis()
            image = heatmap(qax, np.asarray(significance)[:, None], colors=["#F5F1F8", "#A690C0", "#4C3A72"])
            qax.tick_params(labelleft=False)
            qax.set(xticks=[])
            qax.set_title("B   Significance", loc="left")
            fig.colorbar(image, ax=qax, label="-log10(FDR)", shrink=.72)
            save(fig, "enrichment", "Significant functional enrichment")

    te_file = root / "te/profiles.tsv"
    if cfg.get("te") is not None and te_file.is_file():
        values = defaultdict(list)
        for row in read_tsv(te_file):
            if row["coverage"]:
                values[row["kind"], int(row["bin"])].append(float(row["coverage"]))
        bins = int(cfg["te"].get("bins_per_region", 30))
        if values:
            kinds = ["family", "background"]
            mean = np.array([[np.mean(values[k, i]) if values[k, i] else np.nan
                              for i in range(1, 3 * bins + 1)] for k in kinds])
            fig, axes = plt.subplots(2, 1, figsize=(7.2, 2.7), layout="constrained")
            first = heatmap(axes[0], mean, vmax=max(.01, float(np.nanmax(mean))))
            both = mean[0] - mean[1]
            limit = max(.01, np.max(np.abs(both[np.isfinite(both)]), initial=0))
            contrast = heatmap(axes[1], both[None, :], vmin=-limit, vmax=limit,
                               colors=[VIOLET, "#F5F4F2", TEAL])
            for ax, tick_labels in zip(axes, (["Family", "Background"], ["Family − background"])):
                ax.set(yticks=range(len(tick_labels)), yticklabels=tick_labels,
                       xticks=[(i + .5) * bins - .5 for i in range(3)],
                       xticklabels=["Upstream", "Gene body", "Downstream"])
                for edge in [bins - .5, 2 * bins - .5]:
                    ax.axvline(edge, color=INK, linewidth=.7)
            fig.colorbar(first, ax=axes[0], label="Mean TE fraction")
            fig.colorbar(contrast, ax=axes[1], label="Difference")
            save(fig, "te_environment", "TE environment with matched background")

    marker_file = root / "markers/breadth.tsv"
    if cfg.get("markers") is not None and marker_file.is_file():
        rows = read_tsv(marker_file)
        if rows:
            assays = sorted({row["assay"] for row in rows})
            counts = {(row["uid"], row["assay"]): int(row["stage_cluster_count"]) for row in rows}
            uids = sorted({row["uid"] for row in rows},
                          key=lambda uid: (-sum(counts.get((uid, a), 0) for a in assays), uid))
            matrix = np.array([[counts.get((uid, assay), 0) for assay in assays] for uid in uids])
            fig, ax = plt.subplots(figsize=(5.2, max(2.5, min(16, .19 * len(uids) + 1.3))), layout="constrained")
            image = heatmap(ax, matrix)
            labels = uids if len(uids) <= 60 else []
            ax.set(yticks=range(len(labels)), yticklabels=labels, xticks=range(len(assays)), xticklabels=assays)
            if matrix.size <= 100:
                for i, row in enumerate(matrix):
                    for j, count in enumerate(row):
                        if count:
                            ax.text(j, i, str(count), color="white" if count > .55 * matrix.max() else INK,
                                    ha="center", va="center", fontsize=7)
            fig.colorbar(image, ax=ax, label="Significant stage–cluster records")
            save(fig, "marker_breadth", "Author marker breadth")

    kaks_file = root / "kaks/group_medians.tsv"
    if cfg.get("kaks") is not None and kaks_file.is_file():
        by_class = defaultdict(list)
        for row in read_tsv(kaks_file):
            if row["median_omega"]:
                by_class[row["class"]].append(float(row["median_omega"]))
        order = [category for category in CLASSES if by_class[category]]
        if order:
            fig, ax = plt.subplots(figsize=(5.2, 3), layout="constrained")
            half_box(ax, [by_class[c] for c in order],
                     [f"{SHORT[c]}\n{len(by_class[c])}" for c in order],
                     [COLORS[c] for c in order], "Group-median Ka/Ks", mirrored=True)
            ax.axhline(1, color="#687782", linewidth=.8, linestyle="--", label="Ka/Ks = 1")
            ax.set_xlabel("Class / orthogroups")
            ax.legend(frameon=False, fontsize=7)
            save(fig, "kaks_constraint", "Group-level sequence constraint")

    save_json(dest / "figures.json", figures)
    return {"figures": len(figures), "formats": ["PDF", "SVG", "300 dpi PNG"]}
