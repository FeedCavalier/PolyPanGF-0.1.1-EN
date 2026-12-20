"""Post-run audits and publication-ready profiles for individual orthogroups."""

from collections import Counter, defaultdict
from math import comb
from pathlib import Path

from .core import InputError, read_tsv, write_tsv
from .family import parse_groups
from .pan import classify

from .visuals import (
    BLUE, COLORS, FORMATS, INK, MISSING, TEAL, VIOLET, half_box, heatmap, plotting, save_figure,
)


def table(dest, name, rows, fields=None):
    write_tsv(dest / (name + ".tsv"), rows, fields or list(rows[0]))


def category(present, evaluated, threshold):
    if evaluated < 2:
        return "Not evaluable"
    return classify(present, evaluated, threshold) if present else "Not detected"


def tally(states, threshold):
    present = states.count("1")
    evaluated = len(states) - states.count("")
    return present, evaluated, category(present, evaluated, threshold)


def stability(root, dest, unit, threshold):
    """Measure missing-data bounds and sensitivity while holding membership fixed."""
    presence = read_tsv(root / "pan/presence.tsv", ["group"])
    copies = read_tsv(root / "pan/copy_representation.tsv", ["group", "dataset", "species", "observed_copies"])
    if not presence:
        raise InputError("No grouped loci are available for a stability audit")
    units = [key for key in presence[0] if key != "group"]
    assemblies = defaultdict(set)
    states = {}
    for row in copies:
        assemblies[row["species"]].add(row["dataset"])
        count = row["observed_copies"]
        states[row["group"], row["dataset"]] = str(int(int(count) > 0)) if count else ""

    bounds, scenarios = [], []
    for row in presence:
        group = row["group"]
        observed = [row[name] for name in units]
        present, evaluated, baseline = tally(observed, threshold)
        missing = len(units) - evaluated
        possible = list(dict.fromkeys(
            category(count, len(units), threshold)
            for count in range(present, present + missing + 1)
        ))
        variants = [
            ("leave_one_out", name, observed[:i] + observed[i + 1:])
            for i, name in enumerate(units) if len(units) > 2
        ]
        if unit == "species":
            for i, species in enumerate(units):
                alternatives = assemblies[species]
                if len(alternatives) > 1:
                    variants.extend(
                        ("single_assembly", dataset,
                         observed[:i] + [states[group, dataset]] + observed[i + 1:])
                        for dataset in sorted(alternatives)
                    )
        changes = Counter()
        for mode, target, values in variants:
            hits, usable, label = tally(values, threshold)
            changed = label != baseline
            changes[mode] += changed
            scenarios.append({
                "group": group, "scenario": mode, "target": target, "class": label,
                "baseline_class": baseline, "changed": int(changed),
                "present_units": hits, "evaluable_units": usable, "panel_units": len(values),
            })
        bounds.append({
            "group": group, "observed_class": baseline, "present_units": present,
            "evaluable_units": evaluated, "panel_units": len(units),
            "minimum_panel_occupancy": present / len(units),
            "maximum_panel_occupancy": (present + missing) / len(units),
            "possible_complete_panel_classes": ";".join(possible),
            "leave_one_out_changes": changes["leave_one_out"],
            "single_assembly_changes": changes["single_assembly"],
        })
    table(dest, "group_stability", bounds)
    table(dest, "scenario_classes", scenarios, [
        "group", "scenario", "target", "class", "baseline_class", "changed",
        "present_units", "evaluable_units", "panel_units",
    ])
    plot_stability(dest, bounds, scenarios)
    return {"groups": len(bounds), "scenarios": len(scenarios),
            "groups_with_ambiguous_bounds": sum(";" in row["possible_complete_panel_classes"] for row in bounds)}



def plot_stability(dest, bounds, scenarios):
    plt = plotting()
    fig, (ax, changes) = plt.subplots(1, 2, figsize=(7.2, 3.2), layout="constrained")
    ordered = sorted(bounds, key=lambda row: (row["minimum_panel_occupancy"], row["maximum_panel_occupancy"]))
    ranks = list(range(1, len(ordered) + 1))
    low = [row["minimum_panel_occupancy"] for row in ordered]
    high = [row["maximum_panel_occupancy"] for row in ordered]
    ax.bar(ranks, low, width=1, color=TEAL, label="Detected fraction")
    ax.bar(ranks, [h - l for h, l in zip(high, low)], bottom=low, width=1,
           color=MISSING, label="Unevaluable fraction")
    ax.set(xlabel="Orthogroups ranked by lower bound", ylabel="Panel occupancy",
           ylim=(0, 1.05), xlim=(.5, len(ordered) + .5))
    ax.legend(frameon=False, fontsize=7)
    ax.set_title("A   Occupancy bounds", loc="left")

    totals = Counter((row["scenario"], row["target"]) for row in scenarios)
    altered = Counter((row["scenario"], row["target"]) for row in scenarios if row["changed"])
    modes = [("leave_one_out", "Omit unit", TEAL), ("single_assembly", "One assembly", VIOLET)]
    series = [
        ([100 * altered[key] / totals[key] for key in sorted(totals) if key[0] == mode], label, color)
        for mode, label, color in modes if any(key[0] == mode for key in totals)
    ]
    if series:
        half_box(changes, [values for values, _, _ in series],
                 [f"{label}\n(n={len(values)})" for values, label, _ in series],
                 [color for _, _, color in series], "Groups changing class (%)")
        changes.set_ylim(-2, 102)
    else:
        changes.text(.5, .5, "No eligible scenarios", transform=changes.transAxes, ha="center")
        changes.set_axis_off()
    changes.set_title("B   Scenario sensitivity", loc="left")
    save_figure(plt, fig, dest, "occupancy_stability")

def compare(root, dest, alternate):
    """Compare memberships on a common target-family locus inventory."""
    loci = read_tsv(root / "pan/loci.tsv", ["uid", "dataset", "gene_id", "protein_id", "group"])
    if not loci:
        raise InputError("No target-family loci were found")
    _, external, _ = parse_groups(alternate, loci)
    baseline_sizes = Counter(row["group"] for row in loci if row["group"])
    alternate_sizes = Counter(external.values())
    overlaps = Counter()
    left_partners, right_partners = defaultdict(set), defaultdict(set)
    rows = []
    for row in loci:
        left, right = row["group"], external.get(row["uid"], "")
        rows.append({key: row[key] for key in ("uid", "dataset", "gene_id")} |
                    {"baseline_group": left, "alternate_group": right})
        if left and right:
            overlaps[left, right] += 1
            left_partners[left].add(right)
            right_partners[right].add(left)

    links = []
    for (left, right), shared in sorted(overlaps.items()):
        n_left, n_right = baseline_sizes[left], alternate_sizes[right]
        links.append({
            "baseline_group": left, "alternate_group": right, "shared_loci": shared,
            "baseline_size": n_left, "alternate_size": n_right,
            "jaccard": shared / (n_left + n_right - shared),
            "exact_membership": int(shared == n_left == n_right),
        })
    groups = []
    for side, sizes, partners in (
        ("baseline", baseline_sizes, left_partners), ("alternate", alternate_sizes, right_partners)
    ):
        for group, size in sorted(sizes.items()):
            partners_for_group = sorted(partners[group])
            shared = sum(
                overlaps[group, other] if side == "baseline" else overlaps[other, group]
                for other in partners_for_group
            )
            groups.append({
                "side": side, "group": group, "loci": size, "cross_assigned_loci": shared,
                "unassigned_in_other": size - shared,
                "partner_groups": len(partners_for_group), "partners": ";".join(partners_for_group),
                "pattern": ("no_overlap" if not partners_for_group else
                            ("split" if side == "baseline" else "merge") if len(partners_for_group) > 1
                            else "one_partner"),
            })
    pairs = sum(comb(size, 2) for size in overlaps.values())
    totals = {label: sum(comb(n, 2) for n in counts.values())
              for label, counts in (("baseline", baseline_sizes), ("alternate", alternate_sizes))}
    summary = {
        "loci": len(loci), "assigned_baseline": sum(baseline_sizes.values()),
        "assigned_alternate": sum(alternate_sizes.values()),
        "assigned_both": sum(overlaps.values()), "shared_same_group_pairs": pairs,
        "baseline_only_same_group_pairs": totals["baseline"] - pairs,
        "alternate_only_same_group_pairs": totals["alternate"] - pairs,
        "exact_matches": sum(row["exact_membership"] for row in links),
    }
    table(dest, "locus_comparison", rows)
    table(dest, "group_overlap", links, [
        "baseline_group", "alternate_group", "shared_loci", "baseline_size",
        "alternate_size", "jaccard", "exact_membership",
    ])
    table(dest, "group_patterns", groups, [
        "side", "group", "loci", "cross_assigned_loci", "unassigned_in_other",
        "partner_groups", "partners", "pattern",
    ])
    table(dest, "comparison_summary", [summary])
    plot_comparison(dest, summary, groups, links)
    return summary


def plot_comparison(dest, summary, groups, links):
    plt = plotting()
    if links:
        import numpy as np

        fig = plt.figure(figsize=(7.2, 5.5), layout="constrained")
        grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.5])
        axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])]
        matrix_ax = fig.add_subplot(grid[1, :])
        baseline_sizes = {row["baseline_group"]: row["baseline_size"] for row in links}
        alternate_sizes = {row["alternate_group"]: row["alternate_size"] for row in links}
        baseline = sorted(baseline_sizes, key=lambda key: (-baseline_sizes[key], key))[:12]
        alternate = sorted(alternate_sizes, key=lambda key: (-alternate_sizes[key], key))[:12]
        shared = {(row["baseline_group"], row["alternate_group"]): row["shared_loci"] for row in links}
        data = np.array([[shared.get((first, second), 0) for second in alternate] for first in baseline])
        image = heatmap(matrix_ax, data)
        matrix_ax.set(yticks=range(len(baseline)), yticklabels=baseline,
                      xticks=range(len(alternate)), xticklabels=alternate,
                      xlabel="Alternate groups", ylabel="Baseline groups")
        matrix_ax.tick_params(axis="both", labelsize=6)
        matrix_ax.tick_params(axis="x", labelrotation=40)
        matrix_ax.set_title("C   Shared membership" + (
            " (largest 12 per method)" if max(len(baseline_sizes), len(alternate_sizes)) > 12 else ""
        ), loc="left")
        fig.colorbar(image, ax=matrix_ax, label="Shared loci", shrink=.82)
    else:
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
    counts = Counter(row["pattern"] for row in groups)
    for ax, title, labels, values in [
        (axes[0], "A   Group correspondence", ["Exact match", "Split", "Merge"],
         [summary["exact_matches"], counts["split"], counts["merge"]]),
        (axes[1], "B   Co-assigned locus pairs", ["Shared", "Baseline only", "Alternate only"],
         [summary["shared_same_group_pairs"], summary["baseline_only_same_group_pairs"],
          summary["alternate_only_same_group_pairs"]]),
    ]:
        ax.barh(labels, values, height=.52, color=[TEAL, VIOLET, BLUE])
        span = max(1, max(values))
        ax.set_xlim(0, 1.24 * span)
        for row, value in enumerate(values):
            ax.text(value + .035 * span, row, f"{value:,}", va="center", fontsize=8)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.invert_yaxis()
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlabel("Count")
    save_figure(plt, fig, dest, "group_comparison")


def profile(root, dest, gene=None, group=None, dataset=None, anchors=None):
    """Export a standard figure with the data behind every panel."""
    loci = read_tsv(root / "pan/loci.tsv", ["uid", "dataset", "gene_id", "protein_id", "group"])
    focal = None
    if gene:
        matches = [row for row in loci if (not dataset or row["dataset"] == dataset)
                   and gene in (row["uid"], row["gene_id"], row["protein_id"])]
        if len(matches) != 1:
            raise InputError(f"Gene query matched {len(matches)} loci. Supply --dataset or use the unique UID.")
        focal = matches[0]["uid"]
        group = matches[0]["group"]
        if not group:
            raise InputError(f"{gene} has no assigned group")
    members = sorted(
        (row for row in loci if row["group"] == group),
        key=lambda row: (int(float(row["ploidy"])), row["dataset"], row["chrom"],
                         int(row["start"] or 0), row["uid"]),
    )
    if not members:
        raise InputError(f"Unknown orthogroup: {group}")
    group_copies = [row for row in read_tsv(root / "pan/copy_representation.tsv")
                    if row["group"] == group]
    if not group_copies:
        raise InputError(f"No copy-count records found for group {group}")

    member_uids = {row["uid"] for row in members}
    support = Counter()
    linked = set()
    if anchors:
        genome_uids = {row["uid"] for row in loci}
        for row in read_tsv(anchors, ["uid_a", "uid_b"]):
            a, b = row["uid_a"], row["uid_b"]
            if a == b or not {a, b} <= genome_uids:
                raise InputError(f"Invalid anchor endpoints: {a}, {b}")
            if {a, b} <= member_uids:
                linked.add(tuple(sorted((a, b))))
        for a, b in linked:
            support.update((a, b))
        table(dest, "profile_anchors", [{"uid_a": a, "uid_b": b} for a, b in sorted(linked)],
              ["uid_a", "uid_b"])

    rows = [row | {
        "query_locus": int(row["uid"] == focal),
        "direct_same_group_anchors": support[row["uid"]] if anchors else "",
    } for row in members]
    table(dest, "profile_members", rows)
    table(dest, "profile_copy_counts", group_copies)

    expression_path = root / "expression/locus_stage_expression.tsv"
    profiles, stages = [], []
    if expression_path.is_file():
        expression = read_tsv(expression_path, ["uid", "status"])
        profiles = [row for row in expression if row["uid"] in member_uids and row["status"] == "matched"]
        if profiles:
            stages = [key for key in profiles[0] if key not in ("uid", "gene_id", "group", "class", "status", "tau")]
            table(dest, "profile_expression", profiles)

    plot_profile(dest, group, rows, group_copies, profiles, stages, focal, linked if anchors else None)
    return {"group": group, "query_uid": focal, "members": len(rows),
            "expression_profiles": len(profiles), "anchor_table_used": bool(anchors),
            "figure": "group_profile", "formats": list(FORMATS)}


def plot_profile(dest, group, members, copies, profiles, stages, focal, anchors):
    import numpy as np
    from matplotlib.patches import Patch

    plt = plotting()
    has_expression = bool(profiles and stages)
    tracks = 2 + int(has_expression) + int(anchors is not None)
    widths = [1.0, 2.7] + ([1.45] if anchors is not None else []) + ([1.5] if has_expression else [])
    fig, axes = plt.subplots(
        1, tracks, figsize=(7.2, max(3.0, .19 * max(len(copies), len(members)) + 1.15)),
        gridspec_kw={"width_ratios": widths},
        layout="constrained",
    )
    fig.suptitle(group, fontsize=10, fontweight="bold")
    a, b = axes[:2]
    copy_rows = sorted(copies, key=lambda row: (int(float(row["ploidy"])), row["dataset"]))
    copy_values = np.array([[float(row["observed_copies"] or "nan")] for row in copy_rows])
    max_copies = float(np.max(copy_values[np.isfinite(copy_values)], initial=1))
    heatmap(a, copy_values, vmax=max_copies, colors=["#EDF5F1", TEAL, "#194A62"])
    for i, row in enumerate(copy_rows):
        count = row["observed_copies"]
        color = "white" if count and float(count) >= .45 * max_copies else INK
        a.text(0, i, count or "N/E", color=color, ha="center", va="center", fontsize=7)
    a.set(yticks=range(len(copy_rows)),
          yticklabels=[f'{r["dataset"]} ({r["ploidy"]}x)' for r in copy_rows],
          xticks=[], xlabel="Observed copies")
    a.set_title("A   Copy counts", loc="left", fontweight="bold")

    maximum_end = max((int(row["end"] or 0) for row in members), default=0)
    scale, coordinate_unit = (1e6, "Mb") if maximum_end >= 1e6 else (
        (1e3, "kb") if maximum_end >= 1e3 else (1, "bp")
    )
    labels = []
    for i, row in enumerate(members):
        chrom = row["chrom"] or "unplaced"
        labels.append(f'{row["dataset"]} / {chrom}  {row["gene_id"]}')
        color = VIOLET if row["uid"] == focal else TEAL
        if row["start"] and row["end"] and row["chrom"]:
            lo, hi = int(row["start"]), int(row["end"])
            width = max(hi - lo + 1, 1) / scale
            b.barh(i, width, left=lo / scale, height=.40, color=color)
            b.vlines((lo + hi) / (2 * scale), i - .23, i + .23, color=color, linewidth=1.1)
        else:
            b.text(.02, i, "Unplaced", va="center", color=COLORS["Not evaluable"],
                   transform=b.get_yaxis_transform(), fontsize=6)
    b.set(yticks=range(len(members)), yticklabels=labels, xlabel=f"Genomic coordinate ({coordinate_unit})")
    b.set_ylim(len(members) - .5, -.5)
    b.tick_params(axis="y", labelsize=6, length=0)
    for i in range(1, len(members)):
        if members[i]["dataset"] != members[i-1]["dataset"]:
            b.axhline(i-.5, color="#E0E7E5", linewidth=.55, zorder=0)
    for tick, row in zip(b.get_yticklabels(), members):
        if row["uid"] == focal:
            tick.set_color(VIOLET)
            tick.set_fontweight("bold")
    b.set_title("B   Genomic position",
                loc="left", fontweight="bold")
    if anchors is not None:
        anchor_axis = axes[2]
        index = {row["uid"]: i for i, row in enumerate(members)}
        n = len(index)
        matrix = np.zeros((n, n))
        for first, second in anchors:
            i, j = index[first], index[second]
            matrix[i, j] = matrix[j, i] = 1
        np.fill_diagonal(matrix, np.nan)
        heatmap(anchor_axis, matrix, discrete=["#EFF3F1", VIOLET], vmax=1)
        anchor_axis.set(xticks=[], yticks=[], xlabel="Same order on both axes")
        anchor_axis.set_title("C   Direct anchors", loc="left")
        for i in range(1, n):
            if members[i]["dataset"] != members[i-1]["dataset"]:
                anchor_axis.axhline(i-.5, color="white", linewidth=.95)
                anchor_axis.axvline(i-.5, color="white", linewidth=.95)
        anchor_axis.legend(handles=[Patch(facecolor=VIOLET, label="Reported anchor"),
                                    Patch(facecolor=MISSING, label="Same locus")],
                           fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(0, -.11))
    if has_expression:
        c = axes[-1]
        by_uid = {row["uid"]: row for row in profiles}
        values = np.ma.masked_all((len(members), len(stages)), dtype=float)
        for i, row in enumerate(members):
            if row["uid"] in by_uid:
                values[i] = np.log2(1 + np.array([float(by_uid[row["uid"]][key]) for key in stages]))
        image = heatmap(c, values, vmax=max(float(values.max()), 1))
        c.set(xticks=range(len(stages)), xticklabels=stages, yticks=[], xlabel="Stage")
        c.tick_params(axis="x", labelrotation=45, labelsize=6)
        c.set_title(("D" if anchors is not None else "C") + "   Expression", loc="left")
        fig.colorbar(image, ax=c, shrink=.65, label="log2(1 + stage mean)")
        if np.any(values.mask):
            c.legend(handles=[Patch(facecolor=MISSING, label="Unavailable")],
                     frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(0, -.23))
    save_figure(plt, fig, dest, "group_profile")
