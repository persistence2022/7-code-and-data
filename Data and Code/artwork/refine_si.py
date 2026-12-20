from __future__ import annotations
import argparse
import os
from pathlib import Path
import re
import pymupdf as pdf

INK = tuple(c / 255 for c in (32, 37, 43))


def spans(page):
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]:
                yield span, line["dir"][1] < -0.9


def refine(i, source, target, paths, fonts):
    name = f"Figure_S{i}.pdf"
    doc = pdf.open(source / name)
    assert len(doc) == 1
    page = doc[0]
    path_count = len(page.get_drawings()) + (6 if i == 13 else 0)
    before = list(spans(page))
    panels = []
    queue = []

    def add(x, y, text, size, face="R", vertical=False, centred=False):
        if centred:
            half = fonts[face].text_length(text, fontsize=size) / 2
            if vertical:
                y += half
            else:
                x -= half
        queue.append((x, y, text, size, face, vertical))

    def drop(span):
        r = pdf.Rect(span["bbox"])
        r += (0.45, 0.45, -0.45, -0.45)
        page.add_redact_annot(r, fill=False, cross_out=False)

    def change(a, b, *, size=None, left=False, dx=0):
        hits = [(s, v) for s, v in before if s["text"].strip() == a]
        assert hits, (name, a)
        for s, vertical in hits:
            drop(s)
            x, y = s["origin"]
            if not left:
                r = pdf.Rect(s["bbox"])
                if vertical:
                    y = (r.y0 + r.y1) / 2
                else:
                    x = (r.x0 + r.x1) / 2
            if b:
                fs = size or s["size"]
                if "λ" in b:
                    runs = [(t, "I" if t == "λ" else "R") for t in re.split("(λ)", b) if t]
                    widths = [fonts[k].text_length(t, fontsize=fs) for t, k in runs]
                    x -= sum(widths) / 2
                    for (t, k), w in zip(runs, widths):
                        add(x, y, t, fs, k)
                        x += w
                else:
                    add(x + dx, y, b, fs, vertical=vertical, centred=not left)

    for s, vertical in before:
        label = s["text"].strip()
        if re.fullmatch(r"\([a-f]\)", label):
            panels.append(label)
            drop(s)
            x, y = s["origin"]
            add(15 if x < 250 else 267, y, label, 12.15, "B")
    assert sorted(panels) == list("(a) (b) (c) (d)".split()) + (
        ["(e)", "(f)"] if i in (1, 7) else [])

    if i in (5, 6, 11):
        for title in ("Plate all", "Plate leg"):
            change(title, title.replace(" ", "–"))

    if i == 2:
        change("Absolute action error", "Absolute weak-axis", size=9.9)
        change("(N mm)", "moment error (N mm)", size=9.9)
        change("B1 / B0 absolute weak", "B1 / B0 absolute")
        change("error", "moment error")
    elif i == 3:
        change("Observed weak error", "Weak-axis moment error", size=9.45)
        change("Matrix-defect contribution", "Projected chord defect")
        change("Mesh / assembly variant", "Joint assembly")
    elif i == 4:
        change("Dense grid", "Sampled", left=True, dx=6)
    elif i == 5:
        change("Index / 345 MPa index", "Ratio of maximum indices", size=9.4)
        change("Empirical fraction of", "Cumulative fraction")
        change("archive rows", "of members")
        change("Rows with positive", "Pairs with positive")
        change("Maximum-index upper", "Shared-sign bound")
    elif i == 6:
        change("Inherited same-point nominal index", "Signed index at 345 MPa")
        change("Empirical fraction of 912", "Cumulative fraction")
        change("rows", "of 912 pairs")
    elif i == 7:
        change("Norm", "Residual norm", size=8.2)
    elif i == 8:
        change("CTJ minimum", "min(A24, A20)", left=True)
        change("Transformed load", "Transformed load λ/(1 + λ)", size=9.35)
        change("Squared load multiplier", "Squared load multiplier λ²", size=9.35)
        change("Minimum lower bound (%)", "Minimum lower bound (%)", size=9.35)
    elif i == 9:
        change("Maximum extra upper", "Maximum excess over")
        change("bound (%)", "shared-sign bound (%)", size=9.5)
        change("Controlled spectrum transformation", "Treatment of bin means")
    elif i == 10:
        change("Damage fraction above", "Damage fraction at or", size=9.55)
        change("the S–N knee", "above the S–N knee", size=9.55)
        add(218, 190, "M", 10, "I")
        add(226.3, 192, "z", 8, "I")
        change("Absolute discrepancy", "Maximum absolute", size=9.7)
        change("(×10⁻⁹)", "elasticity error (×10⁻⁹)", size=9.7)
    elif i == 11:
        change("Release scheme", "Release model")
        change("Controlled spectrum transformation", "Treatment of bin means")
        change("Relabelled", "Relabelled positive", size=8.65, left=True)
        change("Shared-sign upper index", "Shared-sign upper bound", size=9.55)
    elif i == 12:
        change("Direct-reference nominal index", "Directly computed index")
    elif i == 13:
        change("Kernel / interval comparison configuration", "")
        ticks = [s for s, _ in before if s["text"].strip().isdigit()
                 and s["origin"][0] > 300 and 280 < s["origin"][1] < 290]
        assert [int(s["text"]) for s in ticks] == [1, 3, 5, 7, 9, 11]
        x0 = (ticks[0]["bbox"][0] + ticks[0]["bbox"][2]) / 2
        dx = ((ticks[-1]["bbox"][0] + ticks[-1]["bbox"][2]) / 2 - x0) / 10
        for j in range(2, 13, 2):
            x = x0 + (j - 1) * dx
            add(x, ticks[0]["origin"][1], str(j), ticks[0]["size"], centred=True)
            page.draw_line((x, 271.4), (x, 274.0), color=INK, width=0.62)
        for j, (ch, n) in enumerate([("y", 8), ("y", 228), ("z", 8), ("z", 228)]):
            x = x0 + (3*j + 1) * dx
            t = f" ({n} rows)"
            start = x - (10.0 + fonts["R"].text_length(t, fontsize=8.0)) / 2
            add(start, 296.2, "M", 8.7, "I")
            add(start + 7.2, 298.0, ch, 7.0, "I")
            add(start + 10.3, 296.2, t, 8.0)
        change("Reference / optimized", "Reference / optimised")
    elif i == 14:
        change("Relative discrepancy", "Max. relative discrepancy", size=9.0)
        change("Complete query (ms)", "Time per query (ms)", size=9.0)

    page.apply_redactions(images=0, graphics=0, text=0)
    for x, y, text, size, face, vertical in queue:
        page.insert_text((x, y), text, fontname=f"Suppl{face}",
                         fontfile=str(paths[face]), fontsize=size, color=INK,
                         rotate=90 if vertical else 0)
    doc.subset_fonts()
    doc.save(target / name, garbage=4, deflate=True)
    doc.close()
    with pdf.open(target / name) as result:
        txt = result[0].get_text()
        assert sorted(s['text'].strip() for s, _ in spans(result[0]) if s['text'].strip() in panels) == sorted(panels)
        assert len(result[0].get_images()) == 0
        assert len(result[0].get_drawings()) == path_count
        assert not any(l in txt for l in ("Plate all", "Plate leg", "CTJ minimum"))
        print(f"{name}: {len(queue)} labels, {len(panels)} panels")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("--fonts", type=Path, default=Path(os.getenv("WINDIR", "C:/Windows")) / "Fonts")
    args = parser.parse_args()
    if args.source.resolve() == args.target.resolve():
        parser.error("Use separate input and output directories.")
    args.target.mkdir(exist_ok=True, parents=True)
    paths = {k: args.fonts / f for k, f in
             [("R", "times.ttf"), ("I", "timesi.ttf"), ("B", "timesbd.ttf")]}
    fonts = {k: pdf.Font(fontfile=str(v)) for k, v in paths.items()}
    for i in range(1, 15):
        refine(i, args.source, args.target, paths, fonts)


if __name__ == "__main__":
    main()

