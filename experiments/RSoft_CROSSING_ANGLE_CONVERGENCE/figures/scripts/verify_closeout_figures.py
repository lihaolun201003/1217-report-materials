"""Verify the 14 closeout figure sets and optionally write a checksum inventory."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET

import pymupdf
from PIL import Image, ImageOps


EXTENSIONS = (".png", ".svg", ".pdf", ".csv")
SVG = "{http://www.w3.org/2000/svg}"


def check_png(path):
    with Image.open(path) as png:
        png.verify()
    with Image.open(path) as png:
        if png.format != "PNG" or min(png.size) < 900 or abs(png.info["dpi"][0] - 300) > 1:
            raise ValueError(f"Expected a 300 dpi PNG with at least 900 pixels per side: {path}")
        return f"{png.width}x{png.height}; 300 dpi"


def check_svg(path):
    root = ET.parse(path).getroot()
    if root.tag != SVG + "svg" or not root.findall(".//" + SVG + "path"):
        raise ValueError(f"Missing vector paths in {path}")
    if root.findall(".//" + SVG + "text") or root.findall(".//" + SVG + "image"):
        raise ValueError(f"Unexpected viewer-dependent text or raster element in {path}")
    return "vector; glyph outlines"


def check_pdf(path, review=None):
    with pymupdf.open(path) as pdf:
        if len(pdf) != 1:
            raise ValueError(f"Expected one page in {path}")
        page = pdf[0]
        if not page.get_text().strip() or not page.get_drawings():
            raise ValueError(f"Missing readable text or vector graphics in {path}")
        for xref, *_ in page.get_fonts():
            _, kind, _, embedded = pdf.extract_font(xref)
            if not embedded or kind not in {"ttf", "otf", "cff"}:
                raise ValueError(f"Expected embedded outline fonts in {path}")
        if review is not None:
            pix = page.get_pixmap(matrix=pymupdf.Matrix(1.1, 1.1), alpha=False)
            return Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    return "vector; embedded TrueType fonts"


def check_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream)
        if "source_csv" not in (reader.fieldnames or []):
            raise ValueError(f"Missing source CSV provenance in {path}")
        rows = list(reader)
    if not rows or any(not record.get("source_csv") for record in rows):
        raise ValueError(f"Missing figure data or provenance in {path}")
    for record in rows:
        text = record.get("angle_deg")
        if text and not 0 < float(text) <= 90:
            raise ValueError(f"Source assigns a value outside the positive angle domain: {path}")
    return f"{len(rows)} data rows"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--review", type=Path)
    args = parser.parse_args()
    figures = args.directory
    checks = {".png": check_png, ".svg": check_svg, ".pdf": check_pdf, ".csv": check_csv}
    paths = sorted(figures.glob("fig[0-9][0-9]_*.pdf"))
    if [int(path.name[3:5]) for path in paths] != list(range(1, 15)):
        raise ValueError("Expected one PDF for each figure numbered 01 through 14.")
    rows = []
    sheet = Image.new("RGB", (1320, 7 * 430), "white") if args.review else None
    for index, item in enumerate(paths):
        for extension in EXTENSIONS:
            path = item.with_suffix(extension)
            test = checks[extension](path)
            rows.append({
                "file": path.name, "bytes": path.stat().st_size,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "verification": test,
            })
        if sheet is not None:
            image = check_pdf(item, review=True)
            image.thumbnail((650, 420))
            sheet.paste(ImageOps.expand(image, border=1, fill="#bcc7d4"),
                        ((index % 2) * 660, (index // 2) * 430))
    if args.manifest:
        with args.manifest.open("w", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    if sheet is not None:
        sheet.save(args.review)
    print(f"Verified {len(paths)} figure sets, {len(rows)} files.")


if __name__ == "__main__":
    main()
