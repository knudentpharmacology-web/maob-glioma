"""Assemble figures and tabular data."""

import sys, shutil
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
root = here.parents[1]
source = root / "intermediate"
counts = {"1": 5, "2": 4, "3": 6, "4": 5, "5": 5, "S1": 3, "S2": 2, "S3": 4, "S4": 3, "S5": 3, "S6": 2}


def contents(dir_, glob, expect):
    observed = {f.name for f in dir_.glob(glob)}
    if observed != expect:
        raise RuntimeError(
            f"{dir_.name} inventory: expected {sorted(expect - observed)}, unexpected {sorted(observed - expect)}"
        )


def publish_pdf(src, dst, old, new):
    """Preserve all artwork and synchronise the PDF title with the plate number."""
    original = src / f"Figure{old}.pdf"
    target = dst / f"Figure{new}.pdf"
    if old == new:
        shutil.copyfile(original, target)
        return
    import fitz

    with fitz.open(original) as doc:
        doc.set_metadata({**doc.metadata, "title": f"Glioma and MAOB | Figure {new}"})
        doc.save(target, no_new_id=True)


def main():
    for sub in ("source_data/csv", "tables", "figures"):
        (root / sub).mkdir(exist_ok=True, parents=True)
    for old, new in [("1", "1"), ("2", "2"), ("3", "3"), ("5", "5"), ("S9", "S3"), ("S12", "S4")]:
        publish_pdf(source / "figures", root / "figures", old, new)
        for k in "ABCDEF"[: counts[new]]:
            shutil.copyfile(
                source / f"source_data/csv/Figure{old}{k}.csv",
                root / f"source_data/csv/Figure{new}{k}.csv",
            )
    import profiles, methylation, maps, summaries

    for mod in [profiles, methylation, maps, summaries]:
        print("Building", mod.__name__, flush=True)
        mod.build(source, root)
    names = {
        "Figure" + name + panel + ".csv" for name, count in counts.items() for panel in "ABCDEF"[:count]
    }
    contents(root / "source_data/csv", "*.csv", names)
    contents(root / "tables", "Table*.csv", {f"TableS{i}.csv" for i in range(1, 5)})
    contents(root / "figures", "Figure*.pdf", {"Figure" + n + ".pdf" for n in counts})


if __name__ == "__main__":
    main()
