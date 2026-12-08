#!/usr/bin/env python3
"""
Render a MEGAN-style taxonomic tree per sample from the taxon_counts.tsv tables
written by blast_lca.py.

Layout follows the MEGAN tree view: root on the left, taxa branching to the
right, one circle per taxon with area scaled to reads, circle colour scaled
to reads, and "name  count" labels. Counts are cumulative (taxon plus all of
its descendants).

To keep the tree readable:
  - taxa with fewer than --min-reads cumulative reads are pruned; their reads
    are shown as an "other (n)" leaf under the nearest kept parent
  - taxa that have no reads of their own and only one child are collapsed
    (the child takes their place)

Inputs : blast-data/<SAMPLE>/taxon_counts.tsv, blast-data/<SAMPLE>/summary.json
Outputs: taxonomy-trees/<SAMPLE>.svg and taxonomy-trees/<SAMPLE>.html

Usage:
  ./build_taxonomy_viz.py [--data-dir blast-data] [--out-dir taxonomy-trees] [--min-reads 5] [--sample X]
"""
import argparse
import csv
import glob
import html
import json
import math
import os

KNOWN_SAMPLES = ["CT600-007R0002", "CT600-007R0003", "CT600-007R0004", "CT600-007R0005"]

# Brand tokens from theme/theme.json
ACCENT = "#fed95e"
BACKGROUND = "#f2e9dc"
COLOR_LOW = (0xFE, 0xD9, 0x5E)   # accent yellow
COLOR_HIGH = (0x2F, 0x5D, 0x62)  # deep teal for the largest taxa

ROW_H = 17          # px per leaf row
COL_W = 62          # px per tree level
LEFT = 24           # left margin
TOP = 30            # top margin
R_MIN, R_MAX = 3.0, 15.0
LABEL_GAP = 6
LABEL_H = 15        # min vertical spacing between label rows


def load_counts(path):
    nodes = {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tid = int(row["taxid"])
            nodes[tid] = {
                "name": row["name"],
                "rank": row["rank"],
                "parent": int(row["parent"]) if row["parent"] else None,
                "direct": int(row["direct"]),
                "cum": int(row["cumulative"]),
            }
    return nodes


class Tree:
    """Display tree built from the pruned, collapsed taxonomy."""

    def __init__(self, nodes, min_reads):
        self.nodes = nodes
        self.kids = {tid: [] for tid in nodes}
        root = None
        for tid, n in nodes.items():
            p = n["parent"]
            if p is None or p == tid or p not in nodes:
                root = tid if root is None or nodes[tid]["cum"] > nodes[root]["cum"] else root
            else:
                self.kids[p].append(tid)
        self.root = root
        self.min_reads = min_reads

    def kept_kids(self, tid):
        ks = [k for k in self.kids[tid] if self.nodes[k]["cum"] >= self.min_reads]
        return sorted(ks, key=lambda k: (-self.nodes[k]["cum"], k))

    def passthrough(self, tid):
        """No own reads and exactly one kept child: collapse into that child."""
        n = self.nodes[tid]
        ks = self.kept_kids(tid)
        return n["direct"] == 0 and len(ks) == 1

    def display_children(self, tid):
        out = []
        for k in self.kept_kids(tid):
            if self.passthrough(k):
                out.extend(self.display_children(k))
            else:
                out.append(k)
        return out

    def build(self, tid, depth=0):
        """Return a display node dict for tid (already known to be displayable)."""
        n = self.nodes[tid]
        kids = [self.build(k, depth + 1) for k in self.display_children(tid)]
        shown = sum(k["cum"] for k in kids)
        other = n["cum"] - n["direct"] - shown
        if kids and other > 0:
            kids.append({"name": "other", "rank": "", "cum": other, "direct": other,
                         "tid": None, "depth": depth + 1, "children": [], "other": True})
        return {"name": n["name"], "rank": n["rank"], "cum": n["cum"],
                "direct": n["direct"], "tid": tid, "depth": depth,
                "children": kids, "other": False}


def layout(root_node):
    """Assign row (leaf order) and y/x coordinates. Returns (rows, leaves)."""
    rows = {"next": 0}

    def place(node):
        if not node["children"]:
            node["row"] = rows["next"]
            rows["next"] += 1
        else:
            for c in node["children"]:
                place(c)
            node["row"] = (node["children"][0]["row"] + node["children"][-1]["row"]) / 2.0

    place(root_node)
    return rows["next"]


def walk(node):
    yield node
    for c in node["children"]:
        yield from walk(c)


def color_for(cum, max_cum):
    t = math.sqrt(cum / max_cum) if max_cum else 0
    rgb = [round(lo + (hi - lo) * t) for lo, hi in zip(COLOR_LOW, COLOR_HIGH)]
    return "#%02x%02x%02x" % tuple(rgb)


def radius_for(cum, max_cum):
    t = math.sqrt(cum / max_cum) if max_cum else 0
    return R_MIN + (R_MAX - R_MIN) * t


def make_svg(root_node, max_cum, n_leaves):
    max_depth = max(n["depth"] for n in walk(root_node))
    x_of = lambda d: LEFT + d * COL_W
    y_of = lambda row: TOP + row * ROW_H + ROW_H / 2.0
    label_x = x_of(max_depth) + 2 * R_MAX + 36

    # label rows: keep each label at its node's row, pushed down only where it would overlap
    ordered = sorted(walk(root_node), key=lambda n: n["row"])
    label_y = {}
    last = -1e9
    for node in ordered:
        y = max(y_of(node["row"]), last + LABEL_H)
        label_y[id(node)] = y
        last = y

    parts = []
    # connectors first so circles sit on top
    for node in walk(root_node):
        px, py = x_of(node["depth"]), y_of(node["row"])
        for c in node["children"]:
            cx, cy = x_of(c["depth"]), y_of(c["row"])
            mid = (px + cx) / 2.0
            parts.append(
                f'<path d="M{px:.1f},{py:.1f} H{mid:.1f} V{cy:.1f} H{cx:.1f}" '
                f'fill="none" stroke="#8a7f70" stroke-width="1"/>'
            )
    for node in walk(root_node):
        x, y = x_of(node["depth"]), y_of(node["row"])
        r = radius_for(node["cum"], max_cum)
        ly = label_y[id(node)]
        # dotted leader from the circle out to the label column
        parts.append(
            f'<path d="M{x + r + 2:.1f},{y:.1f} H{label_x - 10:.1f} L{label_x - 4:.1f},{ly:.1f}" '
            f'fill="none" stroke="#cfc5b4" stroke-width="0.8" stroke-dasharray="1 2"/>'
        )
        if node["other"]:
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{max(r, R_MIN):.1f}" fill="none" '
                f'stroke="#8a7f70" stroke-dasharray="2 2" stroke-width="1"/>'
            )
            label = f'<tspan class="other">other, smaller taxa</tspan> <tspan class="cnt">{node["cum"]}</tspan>'
        else:
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{color_for(node["cum"], max_cum)}" '
                f'stroke="#3b3024" stroke-width="0.6"/>'
            )
            rank = f' <tspan class="rank">{html.escape(node["rank"])}</tspan>' if node["rank"] not in ("", "no rank") else ""
            direct = f' <tspan class="direct">+{node["direct"]} own</tspan>' if node["direct"] and node["children"] else ""
            label = (f'<tspan class="name">{html.escape(node["name"])}</tspan>{rank} '
                     f'<tspan class="cnt">{node["cum"]}</tspan>{direct}')
        parts.append(
            f'<text x="{label_x:.1f}" y="{ly + 4:.1f}" class="lbl">{label}</text>'
        )
    height = max(max(label_y.values()) + LABEL_H, TOP + n_leaves * ROW_H) + 24
    width = label_x + 360

    style = (
        "<style>"
        ".lbl{font-family:Arial,Helvetica,sans-serif;font-size:12px;fill:#2a2118;"
        "paint-order:stroke;stroke:#f2e9dc;stroke-width:3px;stroke-linejoin:round}"
        ".rank{fill:#7a6e5f;font-size:10px}"
        ".cnt{fill:#0b5394;font-weight:600}"
        ".direct{fill:#7a6e5f;font-size:10px}"
        ".other{fill:#7a6e5f;font-style:italic}"
        "</style>"
    )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" '
        f'viewBox="0 0 {width:.0f} {height:.0f}">{style}{"".join(parts)}</svg>'
    )
    return svg, width, height


def legend_svg(max_cum):
    """Size and colour key: reads to radius/colour mapping."""
    steps = [n for n in (10, 100, 500, 1000) if n <= max_cum] or [max_cum]
    items = []
    x = 0
    for n in steps:
        r = radius_for(n, max_cum)
        items.append(
            f'<circle cx="{x + R_MAX:.1f}" cy="{R_MAX + 2:.1f}" r="{r:.1f}" fill="{color_for(n, max_cum)}" '
            f'stroke="#3b3024" stroke-width="0.6"/>'
            f'<text x="{x + 2 * R_MAX + 6:.1f}" y="{R_MAX + 6:.1f}" class="lbl">{n:,}</text>'
        )
        x += 2 * R_MAX + 60
    w = x
    h = 2 * R_MAX + 4
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.0f}" height="{h:.0f}" '
            f'viewBox="0 0 {w:.0f} {h:.0f}"><style>.lbl{{font-family:Arial,Helvetica,sans-serif;'
            f'font-size:12px;fill:#2a2118}}</style>{"".join(items)}</svg>')


# Site ribbon, same markup and classes as index.html / the report builders.
# Pages in taxonomy-trees/ link to the site root with "../".
RIBBON_CSS = """
.site-ribbon { display: flex; align-items: center; gap: 20px; background: #ffffff;
  border-bottom: 1px solid rgba(33,29,22,0.12); padding: 8px 24px; position: sticky; top: 0; z-index: 50; }
.site-ribbon .ribbon-home { display: flex; align-items: center; }
.site-ribbon .ribbon-home img { height: 32px; width: auto; display: block; }
.site-ribbon .ribbon-links { display: flex; align-items: center; gap: 6px; flex-wrap: wrap; font-size: 15px; }
.site-ribbon .ribbon-links > a { text-decoration: none; padding: 7px 15px; border-radius: 999px; color: #6b6459; }
.site-ribbon .ribbon-links > a:hover { background: rgba(33,29,22,0.06); }
.site-ribbon .ribbon-links > a.current { background: #fed95e; color: #4a3900; font-weight: bold; }
.site-ribbon .ribbon-divider { width: 1px; align-self: stretch; background: rgba(33,29,22,0.12); margin: 4px 2px; }
.ribbon-sample { position: relative; }
.ribbon-sample-btn { font: inherit; font-size: 15px; cursor: pointer; border: none; background: none;
  padding: 7px 15px; border-radius: 999px; color: #6b6459; }
.ribbon-sample-btn:hover { background: rgba(33,29,22,0.06); }
.ribbon-sample-btn.current { background: #fed95e; color: #4a3900; font-weight: bold; }
.ribbon-menu { position: absolute; top: 100%; left: 0; margin-top: 4px; background: #ffffff;
  border: 1px solid rgba(33,29,22,0.12); border-radius: 10px; box-shadow: 0 8px 24px rgba(33,29,22,0.14);
  padding: 6px; min-width: 220px; z-index: 60; display: none; }
.ribbon-menu.open { display: block; }
.ribbon-menu a { display: block; text-decoration: none; padding: 8px 12px; border-radius: 8px; font-size: 14px; color: #2a2118; }
.ribbon-menu a:hover { background: rgba(33,29,22,0.06); }
.ribbon-menu a.current { font-weight: bold; color: #6b5300; background: color-mix(in srgb, #fed95e 30%, transparent); }
.ribbon-menu a.pending { pointer-events: none; opacity: 0.5; }
"""

RIBBON_JS = """
<script>
(function(){
  function closeAllMenus() {
    document.querySelectorAll('.ribbon-menu.open').forEach(function(m){ m.classList.remove('open'); });
  }
  document.querySelectorAll('.ribbon-sample').forEach(function(box){
    const btn = box.querySelector('.ribbon-sample-btn');
    const menu = box.querySelector('.ribbon-menu');
    btn.addEventListener('click', function(evt){
      evt.stopPropagation();
      const wasOpen = menu.classList.contains('open');
      closeAllMenus();
      if (!wasOpen) menu.classList.add('open');
    });
  });
  document.addEventListener('click', closeAllMenus);
})();
</script>
"""

DOC_LINKS = [
    ("Report Guide", [("Understanding the Sample Report", "report-guide.html"),
                      ("Understanding Metagenomic Screening", "metagenomic-guide.html")]),
    ("Pipeline", [("SNP Pipeline", "pipeline.html"),
                  ("Metagenomic Pipeline", "metagenomic-pipeline.html")]),
]
FLAT_LINKS = [("Damage Signature", "damage-signature.html"), ("Theory", "theory.html"),
              ("Photos", "photos.html"), ("File Chart", "file-chart.html")]


def ribbon_html(sample, site_root):
    """Ribbon for one tree page. site_root is the repo root on disk, used to
    mark menu entries whose target page does not exist yet as pending."""
    def ready(rel):
        return os.path.exists(os.path.join(site_root, rel))

    sample_boxes = []
    for s in KNOWN_SAMPLES:
        items = [
            ("SNP &amp; Coverage", f"viz-data/{s}_snp_viz.html"),
            ("Metagenomic Screening", f"metagenomic-data/{s}_metagenomic_viz.html"),
            ("Taxonomic Tree", f"taxonomy-trees/{s}.html"),
        ]
        links = []
        for label, rel in items:
            cls = []
            if s == sample and label == "Taxonomic Tree":
                cls.append("current")
            if not ready(rel):
                cls.append("pending")
            href = "#" if "pending" in cls else f"../{rel}"
            cls_attr = f' class="{" ".join(cls)}"' if cls else ""
            links.append(f'<a href="{href}"{cls_attr}>{label}</a>')
        btn_cls = "ribbon-sample-btn" + (" current" if s == sample else "")
        sample_boxes.append(
            f'<div class="ribbon-sample"><button type="button" class="{btn_cls}">{s}</button>'
            f'<div class="ribbon-menu">{"".join(links)}</div></div>'
        )

    doc_boxes = []
    for group, links_list in DOC_LINKS:
        links = "".join(f'<a href="../{f}">{html.escape(label)}</a>' for label, f in links_list)
        doc_boxes.append(
            f'<div class="ribbon-sample"><button type="button" class="ribbon-sample-btn">{html.escape(group)}</button>'
            f'<div class="ribbon-menu">{links}</div></div>'
        )
    flat = "".join(f'<a href="../{f}">{html.escape(label)}</a>' for label, f in FLAT_LINKS)

    return (
        '<nav class="site-ribbon">'
        '<a class="ribbon-home" href="../index.html" title="Front page">'
        '<img src="../theme/logo-compass.png" alt="The Coffee Wrecks — front page"></a>'
        '<div class="ribbon-links">'
        '<a href="../index.html">Front page</a>'
        + "".join(sample_boxes)
        + '<div class="ribbon-divider"></div>'
        + "".join(doc_boxes)
        + flat
        + "</div></nav>"
    )


def build_sample(sample, data_dir, out_dir, min_reads):
    counts_path = os.path.join(data_dir, sample, "taxon_counts.tsv")
    summary_path = os.path.join(data_dir, sample, "summary.json")
    nodes = load_counts(counts_path)
    with open(summary_path, encoding="utf-8") as fh:
        summary = json.load(fh)

    tree = Tree(nodes, min_reads)
    if tree.root is None or nodes[tree.root]["cum"] < min_reads:
        raise SystemExit(f"{sample}: no taxa above --min-reads={min_reads}")
    root_node = tree.build(tree.root)
    n_leaves = layout(root_node)
    max_cum = root_node["cum"]

    svg, w, h = make_svg(root_node, max_cum, n_leaves)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, f"{sample}.svg"), "w", encoding="utf-8") as fh:
        fh.write(svg)

    shown = sum(1 for n in walk(root_node) if not n["other"])
    meta = (f"{summary['total_reads']:,} reads in FASTA &middot; {summary['assigned_reads']:,} assigned &middot; "
            f"{summary['unassigned_reads']:,} unassigned (no hit passing filters)")
    filt = (f"BLASTx nr hits: bitscore &ge; {summary['min_bitscore']:g}, e-value &le; {summary['max_evalue']:g}, "
            f"within {summary['top_percent']:g}% of each read's best bitscore; each read assigned to the LCA of its hits")
    site_root = os.path.dirname(os.path.abspath(out_dir))
    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Taxonomic tree: {html.escape(sample)}</title>
<style>
body {{ margin: 0; background: {BACKGROUND}; color: #2a2118; font-family: Arial, Helvetica, sans-serif; }}
{RIBBON_CSS}
header {{ background: #ffffff; border-bottom: 3px solid {ACCENT}; padding: 16px 24px; }}
h1 {{ font-family: "Times New Roman", Times, serif; font-size: 24px; margin: 0 0 6px; font-weight: 700; }}
.meta {{ font-size: 13px; color: #5a4e40; line-height: 1.5; }}
main {{ padding: 16px 24px 40px; }}
.card {{ background: #ffffff; border-radius: 8px; padding: 14px 16px; overflow-x: auto; }}
.legend {{ font-size: 12px; color: #5a4e40; margin: 0 0 10px; display: flex; align-items: center; gap: 12px; flex-wrap: wrap; }}
.note {{ font-size: 12px; color: #5a4e40; margin-top: 12px; line-height: 1.5; }}
a {{ color: #0b5394; }}
</style></head><body>
{ribbon_html(sample, site_root)}
<header>
<h1>Taxonomic tree: {html.escape(sample)}</h1>
<div class="meta">{meta}</div>
</header>
<main>
<div class="card">
<div class="legend"><span>Circle area and colour = reads (taxon + descendants):</span>{legend_svg(max_cum)}</div>
{svg}
</div>
<p class="note">Taxa with fewer than {min_reads} reads (cumulative) are pruned into an &ldquo;other&rdquo; leaf.
{shown} taxa shown. {filt}. Counts use NCBI taxonomy; no MEGAN minimum-support filter applied.
Download: <a href="{html.escape(sample)}.svg">{html.escape(sample)}.svg</a></p>
</main>
{RIBBON_JS}
</body></html>
"""
    with open(os.path.join(out_dir, f"{sample}.html"), "w", encoding="utf-8") as fh:
        fh.write(doc)
    return {"sample": sample, "svg_size": (round(w), round(h)), "leaves": n_leaves, "shown_taxa": shown}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default="blast-data")
    ap.add_argument("--out-dir", default="taxonomy-trees")
    ap.add_argument("--min-reads", type=int, default=5)
    ap.add_argument("--sample", help="build only this sample")
    args = ap.parse_args()

    if args.sample:
        samples = [args.sample]
    else:
        samples = sorted(os.path.basename(os.path.dirname(p))
                         for p in glob.glob(os.path.join(args.data_dir, "*", "taxon_counts.tsv")))
    for s in samples:
        print(json.dumps(build_sample(s, args.data_dir, args.out_dir, args.min_reads)))


if __name__ == "__main__":
    main()
