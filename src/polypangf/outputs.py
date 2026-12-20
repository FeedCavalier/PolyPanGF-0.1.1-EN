"""Standard figures, self-contained HTML reporting and portable result export."""

from pathlib import Path, PurePosixPath
import html
import json
import zipfile
import hashlib
import re

from . import __version__
from .core import InputError, read_tsv, save_json, sha256
from .privacy import PortableText
from .standard_plots import plot


AUDIT_REPORTS = {
    "stability": ("Coverage stability", "occupancy_stability", "group_stability.tsv"),
    "compare-groups": ("Orthogroup comparison", "group_comparison", "group_patterns.tsv"),
    "group-profile": ("Orthogroup profile", "group_profile", "profile_members.tsv"),
}


def audit_report_inputs(root):
    files = []
    for stage, (_, figure, table) in AUDIT_REPORTS.items():
        state_path = root / stage / "state.json"
        if not state_path.is_file():
            continue
        state = json.loads(state_path.read_text(encoding="utf-8"))
        recorded_inputs = state.get("fingerprint", {}).get("inputs", {})
        files.extend(path for path in map(Path, recorded_inputs) if path.is_file())
        files.extend(
            path for name in ("state.json", figure + ".png", figure + ".pdf", figure + ".svg", table)
            if (path := root / stage / name).is_file()
        )
    return files


SUMMARY_PANELS = {"coverage_classes", "accumulation", "presence_matrix", "copy_representation"}

REPORT_STYLE = """<style>
:root{color-scheme:light;--ink:#20343c;--muted:#54676f;--rule:#dbe5e3;--teal:#16665f}
*{box-sizing:border-box}
body{margin:0 auto;max-width:1120px;padding:32px clamp(18px,5vw,66px);
     color:var(--ink);background:#fbfcfb;font:15px/1.55 system-ui,sans-serif}
header{padding:0 0 20px;border-bottom:1px solid var(--rule)}
h1{font:600 clamp(28px,5vw,45px)/1.12 Georgia,serif;margin:6px 0 0}
h2{font:600 24px/1.25 Georgia,serif;margin:0}
h3{font-size:16px;margin:0}
p{margin:6px 0 0}.version,.legend{color:var(--muted)}
section,details{margin-top:28px}details{border-top:1px solid var(--rule);padding-top:12px}
summary{font-weight:600;cursor:pointer}
figure{margin:14px 0 0;padding:14px;background:white;border:1px solid var(--rule)}
figure img{display:block;width:100%;height:auto}
figcaption{margin-top:9px;color:var(--muted);font-size:13px}
a{color:var(--teal);text-underline-offset:3px}
pre{white-space:pre-wrap;background:#eef3f1;padding:12px;font-size:12px}
.figure-grid{display:grid;gap:16px;grid-template-columns:repeat(2,minmax(0,1fr))}
@media(max-width:700px){.figure-grid{grid-template-columns:1fr}}
@media print{body{background:white;padding:0}figure{break-inside:avoid}}
</style>"""


def image_block(directory, stem, title, *, svg=True):
    title = html.escape(title)
    base = f"../{directory}/{stem}"
    vector = f' · <a href="{base}.svg">SVG</a>' if svg else ""
    return (
        f'<figure><img src="{base}.png" alt="{title}">'
        f'<figcaption>{title} <a href="{base}.pdf">PDF</a>{vector}</figcaption></figure>'
    )


def report(cfg, dest):
    root = Path(cfg["output"])
    title = str(cfg.get("family", "Gene family")) + " pan-family analysis"
    sections = [f"# {title}", "", f"PolyPanGF {__version__}", ""]
    blocks = [
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1"><title>'
        + html.escape(title) + "</title>" + REPORT_STYLE + "</head><body>",
        f'<header><span class="version">PolyPanGF {__version__}</span>'
        f'<h1>{html.escape(title)}</h1></header>',
    ]
    metadata = []
    for stage in [
        "prepare",
        "identify",
        "synteny",
        "orthology",
        "pan",
        "properties",
        "tree",
        "motifs",
        "expression",
        "enrichment",
        "te",
        "kaks",
        "duplication",
        "markers",
    ]:
        if stage == "synteny" and (
            cfg.get("orthology", {}).get("backend") != "psonic"
            or cfg["orthology"].get("prefix")
        ):
            continue
        if (
            stage
            in [
                "tree",
                "motifs",
                "expression",
                "enrichment",
                "te",
                "kaks",
                "duplication",
                "markers",
            ]
            and cfg.get(stage) is None
        ):
            continue
        state_path = root / stage / "state.json"
        if state_path.exists():
            state = json.loads(state_path.read_text())
            summary = json.dumps(state["summary"], ensure_ascii=False, indent=2)
            sections += ["## " + stage, "", "```json", summary, "```", ""]
            metadata += ["<h3>" + stage + "</h3><pre>" + html.escape(summary) + "</pre>"]
    figures_path = root / "plot/figures.json"
    supplements = []
    if figures_path.is_file():
        entries = json.loads(figures_path.read_text(encoding="utf-8"))
        entries = [item for item in entries if re.fullmatch(r"[A-Za-z0-9_-]+", item["file"])]
        atlas = next((item for item in entries if item["file"] == "pan_family_atlas"), None)
        if atlas:
            blocks += [
                '<section id="pan-family"><h2>Pan-family overview</h2>',
                image_block("plot", atlas["file"], atlas["title"]), "</section>",
            ]
        primary = []
        for item in entries:
            if item is atlas:
                continue
            panel = image_block("plot", item["file"], item["title"])
            if atlas and item["file"] in SUMMARY_PANELS:
                supplements.append(panel)
            else:
                primary.append(panel)
        if primary:
            blocks += [
                '<section id="analysis"><h2>Analysis figures</h2><div class="figure-grid">',
                *primary, "</div></section>",
            ]
    reported_audits = []
    audit_blocks = []
    for stage, (heading, figure, table) in AUDIT_REPORTS.items():
        stage_dir = root / stage
        state_path = stage_dir / "state.json"
        if not state_path.is_file():
            continue
        state = json.loads(state_path.read_text(encoding="utf-8"))
        if state.get("status") != "complete":
            continue
        # Audit results depend on the locus inventory and other recorded inputs.
        # Keep older artifacts available locally while excluding superseded plots.
        recorded_inputs = state.get("fingerprint", {}).get("inputs", {})
        if not recorded_inputs or any(
            not Path(path).is_file() or sha256(path) != digest
            for path, digest in recorded_inputs.items()
        ):
            message = "Audit inputs changed or are unavailable. Rerun the audit to refresh its results."
            sections += [f"## {heading}", "", message, ""]
            audit_blocks += [f"<h3>{heading}</h3><p>{message}</p>"]
            continue
        paths = [table, figure + ".png", figure + ".pdf"]
        if not all(
            (stage_dir / path).is_file()
            and sha256(stage_dir / path) == state.get("outputs", {}).get(path)
            for path in paths
        ):
            message = "Audit report files are incomplete or changed. Rerun the audit to restore them."
            sections += [f"## {heading}", "", message, ""]
            audit_blocks += [f"<h3>{heading}</h3><p>{message}</p>"]
            continue
        reported_audits.append(stage)
        sections += [
            f"## {heading}", "", f"[Source table](../{stage}/{table})",
            f"[Vector PDF](../{stage}/{figure}.pdf)", "",
        ]
        audit_blocks += [
            f"<h3>{heading}</h3>", f'<p><a href="../{stage}/{table}">Source table</a></p>',
            image_block(stage, figure, heading, svg=(stage_dir / (figure + ".svg")).is_file()),
        ]
    if audit_blocks:
        blocks += ['<section id="audits"><h2>Orthogroup audits</h2>', *audit_blocks, "</section>"]
    if supplements:
        blocks += [
            '<details id="standalone-panels"><summary>Individual panels from the overview</summary>',
            '<div class="figure-grid">', *supplements, "</div></details>",
        ]
    if metadata:
        blocks += ['<details id="run-metadata"><summary>Run details</summary>', *metadata, "</details>"]

    notes = [
        "Species occupancy and dataset copy counts use separate statistical units.",
        "Copies per represented set are descriptive and depend on the declared assembly representation.",
        "Unassigned candidates are retained separately and are not automatically classified as Specific.",
        "Expression and marker modules use supplied processed values. Marker membership alone does not establish gene function.",
        "The pSONIC backend calls the official program using supplied whole-genome inputs. Imported groups retain their supplied provenance.",
    ]
    sections += ["## Interpretation", ""] + ["- " + note for note in notes]
    blocks.append(
        "<section><h2>Interpretation</h2><ul>"
        + "".join("<li>" + html.escape(note) + "</li>" for note in notes)
        + "</ul></section></body></html>"
    )
    (dest / "report.md").write_text("\n".join(sections) + "\n", encoding="utf-8")
    (dest / "report.html").write_text("\n".join(blocks), encoding="utf-8")
    save_json(
        dest / "configuration.json",
        {key: value for key, value in cfg.items() if not key.startswith("_")},
    )
    return {"report": "report.html", "markdown": "report.md",
            "network_assets": False, "audit_sections": reported_audits}


def export_result(root, archive):
    root = Path(root).resolve()
    archive = Path(archive).resolve()
    if archive.exists():
        raise InputError(f"Export already exists: {archive}")
    files = [
        path
        for path in root.rglob("*")
        if path.is_file()
        and path != archive
        and not any(
            part.startswith(".") or part == "failures"
            for part in path.relative_to(root).parts
        )
    ]
    if not files:
        raise InputError("No completed results to export")
    archive.parent.mkdir(parents=True, exist_ok=True)
    temporary = archive.with_name(archive.name + ".partial")
    try:
        portable = PortableText(root)
        with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED) as output:
            manifest = []
            for path in files:
                name = path.relative_to(root).as_posix()
                biological_suffixes = {
                    ".tsv",
                    ".csv",
                    ".fa",
                    ".faa",
                    ".fna",
                    ".fasta",
                    ".nwk",
                    ".phy",
                    ".aln",
                }
                data = portable.bytes(
                    path.read_bytes(),
                    heuristic_paths=path.suffix.lower() not in biological_suffixes,
                )
                output.writestr(name, data)
                manifest.append(hashlib.sha256(data).hexdigest() + "  " + name)
            note = {
                "format": 1,
                "paths": "Virtual example paths replace machine-specific locations.",
                "provenance": "Stage manifests retain execution-time hashes. EXPORT_SHA256SUMS.txt verifies distributed bytes.",
                "usage": "Use the local project directory for resumed analysis. Use this archive for review and sharing.",
            }
            data = (json.dumps(note, indent=2) + "\n").encode("utf-8")
            output.writestr("PORTABLE_EXPORT.json", data)
            manifest.append(hashlib.sha256(data).hexdigest() + "  PORTABLE_EXPORT.json")
            output.writestr("EXPORT_SHA256SUMS.txt", "\n".join(manifest) + "\n")
        with zipfile.ZipFile(temporary) as output:
            if output.testzip() is not None:
                raise InputError("Export ZIP failed CRC validation")
        temporary.rename(archive)
    finally:
        temporary.unlink(missing_ok=True)
    return {"archive": str(archive), "files": len(files), "sha256": sha256(archive)}


EXPORT_MANIFEST = "EXPORT_SHA256SUMS.txt"


def verify_export(archive):
    """Verify coverage and SHA256 checksums without extracting the archive."""
    try:
        with zipfile.ZipFile(archive) as bundle:
            seen = set()
            for member in bundle.infolist():
                name = member.filename
                parts = name.split("/")
                if (
                    name in seen or member.is_dir() or PurePosixPath(name).is_absolute()
                    or "\\" in name or ":" in name
                    or any(part in {"", ".", ".."} for part in parts)
                ):
                    raise InputError(f"Invalid or duplicate export member: {name}")
                seen.add(name)
            if EXPORT_MANIFEST not in seen or "PORTABLE_EXPORT.json" not in seen:
                raise InputError("Archive is missing the PolyPanGF export metadata")
            records = {}
            for line in bundle.read(EXPORT_MANIFEST).decode("utf-8").splitlines():
                match = re.fullmatch(r"([a-f0-9]{64})  (.+)", line)
                if not match or match[2] in records:
                    raise InputError("Malformed or duplicate export checksum entry")
                records[match[2]] = match[1]
            if records.keys() != seen - {EXPORT_MANIFEST}:
                raise InputError("Export checksum entries do not match archive contents")
            for name, expected in records.items():
                digest = hashlib.sha256()
                with bundle.open(name) as stream:
                    for block in iter(lambda: stream.read(1024 * 1024), b""):
                        digest.update(block)
                if digest.hexdigest() != expected:
                    raise InputError(f"Export checksum mismatch: {name}")
    except (zipfile.BadZipFile, UnicodeDecodeError, RuntimeError) as exc:
        raise InputError(f"Cannot verify export archive: {exc}") from exc
    return {"status": "verified", "members": len(records), "sha256": sha256(archive)}
