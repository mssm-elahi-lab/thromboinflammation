#!/usr/bin/env python
"""Assemble Extended Data Figs. 1-10 from their panel SVGs on a 183 mm page.

Places each panel at its drawn size in the grid set by LAYOUTS and adds lower-case panel
letters (Arial Bold 9.3 pt). Panels are not rescaled.
Writes SVG, PDF and 300 dpi PNG (rsvg-convert) to Results/Figures/Supplementary/Composites_journal/.
Usage: python Analysis/scripts/python/assemble_extended_data_journal.py [--only 6 7]
"""
import argparse
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "Results/Figures/Supplementary"
OUT = SUPP / "Composites_journal"
PT_PER_MM = 72 / 25.4
PAGE_W = 183 * PT_PER_MM
LETTER_PT, LETTER_BAND = 9.3, 3.6 * PT_PER_MM   # letter sits in a band above its panel
GAP = 2.0 * PT_PER_MM                            # horizontal gap between panels
ROW_GAP = 1.0 * PT_PER_MM

# rows of (letter, file-name key). Key matches 'Extended Data Figure N - <key> - *.svg';
# a key of None in the letter slot means "no letter" (e.g. a section header). A list in place of
# a (letter, key) pair is a stacked cell: those panels sit one above the other.
LAYOUTS = {
    1: [[("a", "A"), ("b", "B"), ("c", "C")]],
    2: [[("a", "A"), ("b", "B")], [("c", "C"), ("d", "D")]],
    3: [[("a", "A"), ("b", "B")], [("c", "C")], [("d", "E"), ("e", "G")]],
    4: [[("a", "A"), ("b", "B")], [("c", "C"), ("d", "D")]],
    5: [[("a", "A"), ("b", "B"), ("c", "C")], [("d", "D"), ("e", "E"), ("f", "F")],
        [("g", "G"), ("h", "H"), ("i", "I")], [("j", "J"), ("k", "K"), ("l", "L")]],
    6: [[("a", "A"), ("b", "B"), ("c", "C"), ("d", "D")], [("e", "E"), ("f", "F"), ("g", "G"), ("h", "H")],
        [("i", "I"), ("j", "J"), ("k", "K"), ("l", "L")]],
    7: [[("a", "A"), ("b", "B")], [("c", "C"), ("d", "D")], [("e", "E"), ("f", "F")]],
    8: [[("a", "A"), ("b", "B"), ("c", "C"), ("d", "D")], [("e", "E"), ("f", "F"), ("g", "G"), ("h", "H")],
        [("i", "I"), ("j", "J"), ("k", "K")]],
    9: [[("a", "A"), ("b", "B"), ("c", "C")], [("d", "D"), ("e", "E")]],
    10: [[("a", "A"), [("b", "B"), ("c", "C")]]],      # a tall on the left; b over c on the right
}
NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def find_panel(fig, key):
    pat = re.compile(rf"^Extended Data Figure {fig} - {re.escape(key)}\s+- .*\.svg$"
                     if len(key) <= 2 else rf"^Extended Data Figure {fig} - .*{re.escape(key)}.*\.svg$")
    hits = [p for p in SUPP.glob(f"Extended Data Figure {fig} - *.svg") if pat.match(p.name)]
    if not hits:
        raise SystemExit(f"ED{fig}: no panel file for {key!r}")
    return max(hits, key=lambda p: p.stat().st_mtime)      # newest match


def to_pt(v):
    m = re.match(rf"({NUM})\s*(pt|px|mm|in)?", v)
    x, u = float(m.group(1)), m.group(2) or "pt"
    return x * {"pt": 1, "px": 1, "mm": PT_PER_MM, "in": 72}[u]


def load(path, prefix):
    """Panel SVG -> (inner markup with ids made unique, viewBox, width pt, height pt)."""
    s = path.read_text()
    s = re.sub(r"<\?xml[^>]*\?>|<!DOCTYPE[^>]*>", "", s)
    m = re.search(r"<svg\b[^>]*>", s)
    head = m.group(0)
    w = to_pt(re.search(r"\swidth=[\"']([^\"']+)", head).group(1))
    h = to_pt(re.search(r"\sheight=[\"']([^\"']+)", head).group(1))
    vb = re.search(r"viewBox=[\"']([^\"']+)", head)
    vb = vb.group(1) if vb else f"0 0 {w} {h}"
    body = s[m.end(): s.rfind("</svg>")]
    ids = set(re.findall(r"\sid=[\"']([^\"']+)", body))
    for i in sorted(ids, key=len, reverse=True):
        body = re.sub(rf"(\sid=[\"']){re.escape(i)}([\"'])", rf"\g<1>{prefix}{i}\g<2>", body)
        body = body.replace(f"url(#{i})", f"url(#{prefix}{i})")
        body = re.sub(rf"(href=[\"'])#{re.escape(i)}([\"'])", rf"\g<1>#{prefix}{i}\g<2>", body)
    return body, vb, w, h


def assemble(fig):
    rows, y, parts, page_w = LAYOUTS[fig], 0.0, [], 0.0
    for r, row in enumerate(rows):
        cells = []                                   # each cell: list of (letter, path, body, vb, w, h)
        for c, item in enumerate(row):
            stack = item if isinstance(item, list) else [item]
            cells.append([(letter, p, *load(p, f"ed{fig}{r}{c}{k}_"))
                          for k, (letter, key) in enumerate(stack) for p in [find_panel(fig, key)]])
        band = LETTER_BAND if any(letter for cell in cells for letter, *_ in cell) else 0
        cw = [max(w for *_, w, _ in cell) for cell in cells]
        ch = [sum(band + h for *_, h in cell) + ROW_GAP * (len(cell) - 1) for cell in cells]
        sum_w = sum(cw)
        if sum_w > PAGE_W + 0.5:
            raise SystemExit(f"ED{fig} row {r + 1} panels are {sum_w / PT_PER_MM:.1f} mm wide (> 183)")
        gap = min(GAP, (PAGE_W - sum_w) / (len(cells) - 1)) if len(cells) > 1 else 0  # full rows close up
        x = 0.0
        for cell, w_cell in zip(cells, cw):
            yy = y
            for letter, p, body, vb, w, h in cell:
                if letter:
                    parts.append(f'<text x="{x + 0.5:.2f}" y="{yy + LETTER_PT * 0.95:.2f}" font-family="Arial" '
                                 f'font-weight="bold" font-size="{LETTER_PT}" fill="black">{letter}</text>')
                parts.append(f'<!-- {p.name} -->\n<svg x="{x:.2f}" y="{yy + band:.2f}" width="{w:.2f}" '
                             f'height="{h:.2f}" viewBox="{vb}" overflow="hidden">{body}</svg>')
                yy += band + h + ROW_GAP
            x += w_cell + gap
        page_w = max(page_w, x - gap)
        y += max(ch) + ROW_GAP
    PW = min(PAGE_W, page_w)                         # narrower figures (ED7, 120 mm) keep their width
    H = y - ROW_GAP
    svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '
           f'xmlns:xlink="http://www.w3.org/1999/xlink" width="{PW:.2f}pt" height="{H:.2f}pt" '
           f'viewBox="0 0 {PW:.2f} {H:.2f}">\n<rect width="100%" height="100%" fill="white"/>\n'
           + "\n".join(parts) + "\n</svg>\n")
    OUT.mkdir(parents=True, exist_ok=True)
    base = OUT / f"Extended Data Figure {fig}"
    base.with_suffix(".svg").write_text(svg)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(base) + ".pdf", str(base) + ".svg"], check=True)
    subprocess.run(["rsvg-convert", "-f", "png", "-z", f"{300 / 72:.4f}", "-o", str(base) + ".png",
                    str(base) + ".svg"], check=True)
    print(f"ED{fig}: {PW / PT_PER_MM:.0f} x {H / PT_PER_MM:.0f} mm, {sum(len(i) if isinstance(i, list) else 1 for r in rows for i in r)} panels -> {base.name}.svg/.pdf/.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", type=int)
    for f in ap.parse_args().only or LAYOUTS:
        assemble(f)
