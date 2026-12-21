"""Set panel lettering and export 600 dpi figures from Matplotlib PDF plates."""

import argparse
import re
from pathlib import Path

import fitz


PANELS = {"1": 5, "2": 4, "3": 6, "4": 5, "5": 5, "S1": 3, "S2": 2, "S3": 4, "S4": 3, "S5": 3, "S6": 2}
DROP_PT = {"1": (10, 10, 10, 18, 18), "2": (14, 14, 23, 23), "S3": (19,) * 4}
SUBTITLES = {
    "1": (4, r"GSE182109, |[\d,]+ of [\d,]+ cells positive|\d+ ndGBMs, |Newly diagnosed GBM, "),
    "2": (4, r"Numbers above groups|GSE131928, "),
    "5": (3, r"PH test for|Square area is proportional|Groups are defined"),
    "S2": (2, r"Circle area indicates|Nominal P values compare"),
    "S3": (4, r"Upper tertile excluding|10x 3′ v3|Wildtype minus mutant, "),
}
TEXT = re.compile(rb"BT\n(.*?)\nET", re.S)
LITERAL = re.compile(rb"\(((?:\\.|[^\\)])*)\)", re.S)
LETTER = re.compile(rb"(1 0 -0 1 [\d.]+ )([\d.]+)( cm\nBT\n/F\d+ 10 Tf\n0 0 Td\n\[ \(\x00)([A-F])")


def label(block):
    parts = LITERAL.findall(block)
    return "".join(re.sub(rb"\\([()\\])", rb"\1", x).decode("utf-16-be") for x in parts)


def typeset(content, key):
    """Process text operators only. Keep the four map column labels in S4a."""
    count, pattern = SUBTITLES.get(key, (0, None))
    n_title = n_sub = 0

    def omit(match):
        nonlocal n_title, n_sub
        block = match[1]
        if re.search(rb"/F\d+ 8 Tf", block):
            if key == "S4" and label(block) in {
                "H&E",
                "RNA-based classification",
                "MAOB",
                "Astrocyte markers",
            }:
                return match[0]
            n_title += 1
            return b""
        if pattern and re.match(pattern, label(block)):
            n_sub += 1
            return b""
        return match[0]

    content = TEXT.sub(omit, content)
    # The S5a heading spans two text objects. S4a contains only column labels.
    if n_title != PANELS[key] + (key == "S5") - (key == "S4") or n_sub != count:
        raise ValueError(f"Figure {key}: unexpected heading layout ({n_title}, {n_sub})")

    letters = []

    def lower(match):
        y, letter = match[2], match[4]
        if key in DROP_PT:
            y = f"{float(y) - DROP_PT[key][len(letters)]:.10f}".encode()
        letters.append(letter)
        return match[1] + y + match[3] + letter.lower()

    content = LETTER.sub(lower, content)
    if b"".join(letters) != b"ABCDEF"[: PANELS[key]]:
        raise ValueError(f"Figure {key}: unexpected panel sequence {letters}")
    # Preserve the advance of uppercase B in the aligned group counts.
    if key == "5":
        content = content.replace(
            "panel B".encode("utf-16-be"), "panel b".encode("utf-16-be") + b") -111 ("
        )
    if key == "S5":
        content = content.replace("Fig. S4A".encode("utf-16-be"), "Fig. S4a".encode("utf-16-be"))
    return content


def build(source, out):
    if source.resolve() == out.resolve():
        raise ValueError("Choose a separate output directory")
    out.mkdir(parents=True, exist_ok=True)
    for key in PANELS:
        name = f"Figure{key}.pdf"
        with fitz.open(source / name) as doc:
            (page,) = doc
            (stream,) = page.get_contents()
            doc.update_stream(stream, typeset(page.read_contents(), key))
            doc.save(out / name, deflate=True, no_new_id=True)
        with fitz.open(out / name) as doc:
            doc[0].get_pixmap(dpi=600).save(out / f"Figure{key}.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    build(args.source, args.out)
