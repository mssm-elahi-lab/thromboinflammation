"""Check the type in figure composites at print size.

For each composite SVG (fitted to the 183 mm page) it reports the fonts, effective text sizes, text drawn as
paths, embedded raster images and 'SOMAscan' spellings. Style: Arial; panel letters 9.3 pt bold; titles 6.5;
axis titles 5-5.5; ticks, legends and statistics 4.5; nothing below 4.5 except exponents.
Usage: python Analysis/scripts/python/check_figure_style.py [composite.svg ...]
"""
import re
import sys
from collections import Counter
from pathlib import Path
import xml.etree.ElementTree as ET

PAGE_PT = 183 / 25.4 * 72          # 518.7 pt
MIN_PT, EXP_MIN = 4.5, 2.5
COMP = Path("Results/Figures/Supplementary/Composites")
NUM = r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?"


def scale_of(transform):
    s = 1.0
    for kind, args in re.findall(r"(scale|matrix)\(([^)]*)\)", transform or ""):
        v = [float(x) for x in re.findall(NUM, args)]
        if kind == "scale":
            s *= v[0]
        else:                                   # matrix(a b c d e f): uniform part
            s *= (abs(v[0] * v[3] - v[1] * v[2])) ** 0.5
    return s


def length_pt(v):
    m = re.match(rf"({NUM})\s*(pt|px)?", v or "")
    return float(m.group(1)) if m else None


def text_props(el):
    style = el.get("style", "")
    m = re.search(rf"font:\s*(?:(\w+)\s+)?(?:(italic)\s+)?({NUM})p[xt]\s+'?([^',;]+)", style)
    if m:
        return float(m.group(3)), m.group(4).strip(), m.group(1) in ("bold", "700")
    fs = length_pt(el.get("font-size") or (re.search(r"font-size:\s*([^;]+)", style) or [None, None])[1])
    fam = el.get("font-family") or (re.search(r"font-family:\s*'?([^',;]+)", style) or [None, None])[1]
    bold = (el.get("font-weight") or "") in ("bold", "700")
    return fs, (fam or "?").strip("'\" "), bold


def walk(el, s, out):
    tag = el.tag.split("}")[-1]
    s *= scale_of(el.get("transform"))
    if tag == "svg" and el.get("viewBox") and el.get("width"):
        vb = [float(x) for x in re.findall(NUM, el.get("viewBox"))]
        w = length_pt(el.get("width"))
        if w and vb[2]:
            s *= w / vb[2]
    if tag == "text":
        fs, fam, bold = text_props(el)
        txt = "".join(el.itertext()).strip()
        if fs and txt:
            out["text"].append((fs * s, fam, bold, txt))
        elif txt:                                # mathtext: one tspan per glyph, sized per tspan
            for t in el.iter():
                if t is not el and (t.text or "").strip():
                    tfs, tfam, tb = text_props(t)
                    if tfs:
                        out["text"].append((tfs * s, tfam, tb, t.text.strip()))
        return
    if tag == "use" and "glyph" in str(el.attrib):
        out["glyph_uses"] += 1
    if tag == "image":
        out["images"] += 1
    for c in el:
        walk(c, s, out)


def check(path):
    raw = path.read_text(errors="ignore")
    root = ET.fromstring(raw.encode())
    w = length_pt(root.get("width"))
    page = 1.0 if w <= PAGE_PT + 1 else PAGE_PT / w     # built at print size (<= 183 mm): measure at 1x
    out = {"text": [], "glyph_uses": 0, "images": 0}
    walk(root, page, out)
    t = out["text"]
    fonts = Counter(f for _, f, _, _ in t)
    small = [(round(sz, 1), x[:20]) for sz, _, _, x in t
             if sz < MIN_PT - 0.05 and not re.fullmatch(r"[−\-]?\d*", x)]   # exponents (digits / minus) excluded
    tiny_exp = [(round(sz, 1), x) for sz, _, _, x in t if sz < EXP_MIN]
    big = [(round(sz, 1), x[:20]) for sz, _, b, x in t if sz > 7.0 and not (b and len(x) == 1)]
    letters = sorted({round(sz, 1) for sz, _, b, x in t if b and len(x) == 1 and x.isalpha()})
    bins = Counter(min(int(sz * 2) / 2, 10) for sz, *_ in t)
    print(f"== {path.name}: {length_pt(root.get('width')) / 72 * 25.4:.0f} mm wide -> measured at x{page:.2f}")
    print(f"   text {len(t)} | fonts {dict(fonts.most_common(4))} | glyph-path text {out['glyph_uses']} | raster images {out['images']}")
    print(f"   print sizes (pt: n) {dict(sorted(bins.items()))} | panel letters {letters}")
    print(f"   below {MIN_PT} pt (non-exponent) {len(small)} e.g. {small[:4]} | above 7 pt {len(big)} e.g. {big[:3]} | exponents < {EXP_MIN}: {len(tiny_exp)}")
    print(f"   non-Arial fonts {sum(n for f, n in fonts.items() if 'Arial' not in f)} | 'SOMAscan' {raw.count('SOMAscan')}")


if __name__ == "__main__":
    files = [Path(a) for a in sys.argv[1:]] or sorted(COMP.glob("Extended Data Figure *.svg"),
                                                     key=lambda p: (int(re.search(r"Figure (\d+)", p.name)[1]), p.name))
    for f in files:
        check(f)
