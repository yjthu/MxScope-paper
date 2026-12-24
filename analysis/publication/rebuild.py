from pathlib import Path
import sys, runpy, hashlib, csv, os

base = Path(__file__).resolve().parent
os.chdir(base)
root = base.parents[1]

# Scripts and their generated outputs (excluded from Inputs.csv).
RUNS = [
    ("fig1", "fig1.py"),
    ("draw", "draw.py"),
    ("render", "render.py"),
    ("Figure3", "Figure3/render.py"),
    ("Figure4", "Figure4/render.py"),
    ("GA", "GA/render.py"),
]
OUTPUT_DIRS = [base / "figures", base / "Figure3" / "figures", base / "Figure4" / "figures"]
OUTPUT_FILES = {
    base / "GA" / "graphical_abstract.pdf",
    base / "GA" / "graphical_abstract.png",
    base / "GA" / "graphical_abstract.svg",
    base / "GA" / "graphical_abstract.tif",
    base / "GA" / "check.png",
    base / "Figure4" / "G_spatial_bins.csv",
    base / "Figure4" / "H_thresholds.csv",
    base / "Figure4" / "H_vendor_rates.csv",
    base / "Figure4" / "fixed_vs_rerun.csv",
    base / "Figure4" / "label_agreement.csv",
    base / "Figure4" / "vendor_flags.csv",
    base / "Panel_sources.csv",
}

paths = set()
script = ""


def record(event, args):
    if event != "open" or not isinstance(args[0], str) or args[1] and "w" in args[1]:
        return
    p = Path(args[0]).absolute()
    if p in OUTPUT_FILES:
        return
    if any(p.is_relative_to(d) for d in OUTPUT_DIRS):
        return
    if (p.suffix.lower() in {".csv", ".json", ".h5ad", ".png", ".tsv", ".npz", ".h5", ".parquet"}
            or (p.suffix.lower() == ".gz" and Path(p.stem).suffix.lower() in {".csv", ".json", ".tsv"})):
        if p.is_relative_to(root) and ".venv" not in p.parts:
            paths.add((script, p))


sys.addaudithook(record)

# Run each script from the same default Matplotlib state it sees when executed
# directly (avoids rcParams leakage between panels/figures).
import matplotlib
for label, rel in RUNS:
    script = label
    matplotlib.rcdefaults()
    runpy.run_path(rel, run_name="__main__")

# Panel source paths declared in Panel_sources.csv are inputs by design.
script = "render"
for row in list(csv.DictReader(open(base / "Panel_sources.csv", encoding="utf-8-sig"))):
    for rel in row["relative_to_project"].split(" + "):
        paths.add(("render", root / rel.strip()))

# Large annotated h5ad objects used by draw.py / cards.py; record them as graph inputs
# even when the audit hook captured them through a library call.
for run in ["cortex6k_full_r20", "cortex6k_full"]:
    p = (root / "benchmark_data/runs" / run / "annot/adata_annotated.h5ad").absolute()
    paths.add(("draw", p))

with open(base / "Inputs.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["script", "project_relative_path", "bytes", "sha256"])
    for s, p in sorted(paths):
        if p.is_file():
            with p.open("rb") as h:
                w.writerow([s, p.relative_to(root), p.stat().st_size,
                            hashlib.file_digest(h, "sha256").hexdigest()])

print("Inputs.csv rows:", len({p for _, p in paths if p.is_file()}))
