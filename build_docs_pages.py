#!/usr/bin/env python3
"""
Build themed HTML pages from the markdown docs in docs/ (PIPELINE.md,
simple_file_chart.md). Markdown -> HTML and mermaid diagram rendering both
happen client-side (marked.js / mermaid.js via CDN) so this script just
embeds the raw markdown source and the shared page chrome.

Usage:
  ./build_docs_pages.py
"""
import json
import os

BASE = os.path.dirname(os.path.abspath(__file__))

KNOWN_SAMPLES = ["CT600-007R0002", "CT600-007R0003", "CT600-007R0004", "CT600-007R0005"]

DOCS = [
    {
        "title": "Understanding the Sample Report",
        "md_file": "docs/report-guide.md",
        "out_file": "report-guide.html",
        "nav_label": "Report Guide",
        "nav_group": "guides",
    },
    {
        "title": "Understanding Metagenomic Screening",
        "md_file": "docs/metagenomic-guide.md",
        "out_file": "metagenomic-guide.html",
        "nav_label": "Metagenomic Screening Guide",
        "nav_group": "guides",
    },
    {
        "title": "SNP Pipeline Run Order",
        "md_file": "docs/PIPELINE.md",
        "out_file": "pipeline.html",
        "nav_label": "SNP Pipeline",
        "nav_group": "pipelines",
    },
    {
        "title": "Metagenomic Screening Pipeline Run Order",
        "md_file": "docs/metagenomic-pipeline.md",
        "out_file": "metagenomic-pipeline.html",
        "nav_label": "Metagenomic Pipeline",
        "nav_group": "pipelines",
    },
    {
        "title": "Authentic Ancient-DNA Damage Signature",
        "md_file": "docs/damage-signature.md",
        "out_file": "damage-signature.html",
        "nav_label": "Damage Signature",
    },
    {
        "title": "Aligning Reads to a Reference Genome",
        "md_file": "docs/theory.md",
        "out_file": "theory.html",
        "nav_label": "Theory",
    },
    {
        "title": "Photos",
        "md_file": "docs/photos.md",
        "out_file": "photos.html",
        "nav_label": "Photos",
    },
    {
        "title": "Simple File Chart",
        "md_file": "docs/simple_file_chart.md",
        "out_file": "file-chart.html",
        "nav_label": "File Chart",
    },
]

# Doc pages sharing a "nav_group" collapse into one ribbon dropdown, labeled
# with this title, instead of each getting its own flat ribbon link.
NAV_GROUPS = {
    "guides": "Report Guide",
    "pipelines": "Pipeline",
}


def build_nav_docs(current_out_file):
    """Shared by every page that shows the site ribbon (doc pages here, sample
    report pages in build_snp_viz.py / build_metagenomic_viz.py). Docs sharing
    a nav_group collapse into one ribbon dropdown; everything else is a flat
    link -- see NAV_GROUPS."""
    grouped = {}
    nav_docs = []
    for d in DOCS:
        is_current = d["out_file"] == current_out_file
        entry = {"label": d["nav_label"], "file": d["out_file"], "current": is_current}
        group = d.get("nav_group")
        if group:
            if group not in grouped:
                grouped[group] = {"label": NAV_GROUPS[group], "menu": [], "current": False}
                nav_docs.append(grouped[group])
            grouped[group]["menu"].append(entry)
            grouped[group]["current"] = grouped[group]["current"] or is_current
        else:
            nav_docs.append(entry)
    return nav_docs


def build_nav(current_out_file):
    # Paths are relative to the repo root, where the doc pages live. Each sample
    # gets one dropdown entry per report type (same keys as the report builders).
    viz_dir = os.path.join(BASE, "viz-data")
    meta_dir = os.path.join(BASE, "metagenomic-data")
    tax_dir = os.path.join(BASE, "taxonomy-trees")
    nav_samples = []
    for s in KNOWN_SAMPLES:
        nav_samples.append({
            "id": s,
            "types": {
                "snp": {
                    "file": f"viz-data/{s}_snp_viz.html",
                    "ready": os.path.exists(os.path.join(viz_dir, f"{s}_snp_viz.html")),
                },
                "metagenomic": {
                    "file": f"metagenomic-data/{s}_metagenomic_viz.html",
                    "ready": os.path.exists(os.path.join(meta_dir, f"{s}_metagenomic_viz.html")),
                },
                "taxonomy": {
                    "file": f"taxonomy-trees/{s}.html",
                    "ready": os.path.exists(os.path.join(tax_dir, f"{s}.html")),
                },
            },
        })
    return nav_samples, build_nav_docs(current_out_file)


def render_html(title, markdown_text, nav_samples, nav_docs):
    payload = json.dumps({"markdown": markdown_text, "nav_samples": nav_samples, "nav_docs": nav_docs})
    return TEMPLATE.replace("__TITLE__", title).replace("__DATA_JSON__", payload)


TEMPLATE = """<!doctype html>
<html>
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__ — The Coffee Wrecks</title>
<style>
:root {
  --font-header:    'Times New Roman', Times, serif;
  --font-body:      Arial, Helvetica, sans-serif;
  --accent:         #fed95e;
  --surface-1:      #ffffff;
  --page:           #f2e9dc;
  --text-primary:   #211d16;
  --text-secondary: #6b6459;
  --text-muted:     #8a8073;
  --gridline:       #e4dbcb;
  --border:         rgba(33,29,22,0.12);
  --link:           #7a5f00;
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--page); color: var(--text-primary); font-family: var(--font-body); }
.site-ribbon { display: flex; align-items: center; gap: 20px; background: #ffffff;
  border-bottom: 1px solid var(--border); padding: 8px 24px; position: sticky; top: 0; z-index: 50; }
.site-ribbon .ribbon-home { display: flex; align-items: center; }
.site-ribbon .ribbon-home img { height: 32px; width: auto; display: block; }
.site-ribbon .ribbon-links { display: flex; gap: 6px; flex-wrap: wrap; font-size: 13px; }
.site-ribbon .ribbon-links a { text-decoration: none; padding: 6px 14px; border-radius: 999px; color: var(--text-secondary); }
.site-ribbon .ribbon-links a:hover { background: rgba(33,29,22,0.06); }
.site-ribbon .ribbon-links a.current { background: var(--accent); color: #4a3900; font-weight: bold; }
.site-ribbon .ribbon-links a.pending { pointer-events: none; opacity: 0.5; }
.site-ribbon .ribbon-divider { width: 1px; align-self: stretch; background: var(--border); margin: 4px 2px; }
.ribbon-sample { position: relative; }
.ribbon-sample-btn { font: inherit; font-size: 13px; cursor: pointer; border: none; background: none;
  padding: 6px 14px; border-radius: 999px; color: var(--text-secondary); }
.ribbon-sample-btn:hover { background: rgba(33,29,22,0.06); }
.ribbon-sample-btn.current { background: var(--accent); color: #4a3900; font-weight: bold; }
.ribbon-menu { position: absolute; top: 100%; left: 0; margin-top: 4px; background: var(--surface-1);
  border: 1px solid var(--border); border-radius: 10px; box-shadow: 0 8px 24px rgba(33,29,22,0.14);
  padding: 6px; min-width: 220px; z-index: 60; display: none; }
.ribbon-menu.open { display: block; }
.ribbon-menu a { display: block; text-decoration: none; padding: 8px 12px; border-radius: 8px;
  font-size: 14px; color: var(--text-primary); }
.ribbon-menu a:hover { background: rgba(33,29,22,0.06); }
.ribbon-menu a.current { font-weight: bold; color: #6b5300; background: color-mix(in srgb, var(--accent) 30%, transparent); }
.page { max-width: 900px; margin: 0 auto; padding: 36px 24px 80px; }
h1.doc-title { font-family: var(--font-header); font-weight: 400; font-size: 28px; margin: 0 0 4px; }
.accent-rule { height: 4px; width: 60px; background: var(--accent); margin: 0 0 24px; border-radius: 2px; }
.card { background: var(--surface-1); border: 1px solid var(--border); border-radius: 12px; padding: 24px 28px; overflow-x: auto; }
.markdown-body h1 { font-family: var(--font-header); font-weight: 400; font-size: 22px; margin: 28px 0 12px; }
.markdown-body h1:first-child { margin-top: 0; }
.markdown-body h2 { font-family: var(--font-header); font-weight: 400; font-size: 19px; margin: 26px 0 10px; }
.markdown-body h3 { font-family: var(--font-header); font-weight: 400; font-size: 16px; margin: 22px 0 8px; }
.markdown-body p, .markdown-body li { font-size: 14px; line-height: 1.7; color: var(--text-primary); }
.markdown-body ul, .markdown-body ol { padding-left: 22px; }
.markdown-body li { margin-bottom: 6px; }
.markdown-body a { color: var(--link); }
.markdown-body code { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12.5px;
  background: color-mix(in srgb, var(--accent) 18%, transparent); padding: 1px 5px; border-radius: 4px; }
.markdown-body pre { background: #211d16; color: #f2e9dc; padding: 14px 16px; border-radius: 8px; overflow-x: auto; }
.markdown-body pre code { background: none; color: inherit; padding: 0; }
.markdown-body img { max-width: 100%; height: auto; display: block; margin: 16px 0; border-radius: 8px;
  border: 1px solid var(--gridline); }
.markdown-body table { border-collapse: collapse; width: 100%; margin: 12px 0 20px; font-size: 13px; }
.markdown-body th, .markdown-body td { border: 1px solid var(--gridline); padding: 8px 10px; text-align: left; vertical-align: top; }
.markdown-body th { background: color-mix(in srgb, var(--accent) 25%, transparent); font-weight: bold; }
.markdown-body hr { border: none; border-top: 1px solid var(--gridline); margin: 24px 0; }
.markdown-body pre.mermaid { background: var(--surface-1); border: 1px solid var(--gridline); padding: 20px; text-align: center; }
footer.site-footer { text-align: center; margin-top: 40px; padding-top: 24px; border-top: 1px solid var(--border); }
footer.site-footer img { width: 273px; height: auto; opacity: 0.85; }
</style>
</head>
<body>
<nav class="site-ribbon">
  <a class="ribbon-home" href="index.html" title="Back to front page">
    <img src="theme/logo-compass.png" alt="The Coffee Wrecks — back to front page">
  </a>
  <div class="ribbon-links" id="ribbon-links"></div>
</nav>
<div class="page">
  <h1 class="doc-title">__TITLE__</h1>
  <div class="accent-rule"></div>
  <div class="card">
    <div class="markdown-body" id="markdown-body"></div>
  </div>
  <footer class="site-footer">
    <img src="theme/logo-compass.png" alt="The Coffee Wrecks Project compass mark">
  </footer>
</div>

<script type="application/json" id="page-data">__DATA_JSON__</script>
<script src="https://cdn.jsdelivr.net/npm/marked@9.1.6/marked.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/mermaid@10.9.1/dist/mermaid.min.js"></script>
<script>
(function(){
  const data = JSON.parse(document.getElementById('page-data').textContent);

  (function ribbon(){
    const wrap = document.getElementById('ribbon-links');
    const home = document.createElement('a');
    home.href = 'index.html';
    home.textContent = 'Front page';
    wrap.appendChild(home);
    function closeAllMenus() {
      document.querySelectorAll('.ribbon-menu.open').forEach(function(m){ m.classList.remove('open'); });
    }

    const REPORT_TYPES = [['snp', 'SNP & Coverage'], ['metagenomic', 'Metagenomic Screening'], ['taxonomy', 'Taxonomic Tree']];
    data.nav_samples.forEach(function(s){
      const box = document.createElement('div');
      box.className = 'ribbon-sample';
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'ribbon-sample-btn';
      btn.textContent = s.id;
      const menu = document.createElement('div');
      menu.className = 'ribbon-menu';
      REPORT_TYPES.forEach(function(pair){
        const info = s.types[pair[0]];
        const a = document.createElement('a');
        a.textContent = pair[1];
        if (info.ready) { a.href = info.file; } else { a.className = 'pending'; a.href = '#'; }
        menu.appendChild(a);
      });
      btn.addEventListener('click', function(evt){
        evt.stopPropagation();
        const wasOpen = menu.classList.contains('open');
        closeAllMenus();
        if (!wasOpen) menu.classList.add('open');
      });
      box.appendChild(btn);
      box.appendChild(menu);
      wrap.appendChild(box);
    });
    const divider = document.createElement('div');
    divider.className = 'ribbon-divider';
    wrap.appendChild(divider);

    data.nav_docs.forEach(function(d){
      if (d.menu) {
        const box = document.createElement('div');
        box.className = 'ribbon-sample';
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'ribbon-sample-btn' + (d.current ? ' current' : '');
        btn.textContent = d.label;
        const menu = document.createElement('div');
        menu.className = 'ribbon-menu';
        d.menu.forEach(function(item){
          const a = document.createElement('a');
          a.textContent = item.label;
          a.href = item.file;
          if (item.current) a.className = 'current';
          menu.appendChild(a);
        });
        btn.addEventListener('click', function(evt){
          evt.stopPropagation();
          const wasOpen = menu.classList.contains('open');
          closeAllMenus();
          if (!wasOpen) menu.classList.add('open');
        });
        box.appendChild(btn);
        box.appendChild(menu);
        wrap.appendChild(box);
      } else {
        const a = document.createElement('a');
        a.textContent = d.label;
        a.href = d.file;
        if (d.current) a.className = 'current';
        wrap.appendChild(a);
      }
    });
    document.addEventListener('click', closeAllMenus);
  })();

  function escapeHtml(s) {
    return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }

  const renderer = new marked.Renderer();
  const originalCode = renderer.code.bind(renderer);
  renderer.code = function(code, infostring) {
    if ((infostring || '').trim() === 'mermaid') {
      return '<pre class="mermaid">' + escapeHtml(code) + '</pre>';
    }
    return originalCode(code, infostring);
  };
  marked.use({ renderer: renderer });

  document.getElementById('markdown-body').innerHTML = marked.parse(data.markdown);

  mermaid.initialize({ startOnLoad: false, theme: 'neutral', securityLevel: 'loose' });
  mermaid.run({ querySelector: '.mermaid' });
})();
</script>
</body>
</html>
"""


def main():
    for doc in DOCS:
        with open(os.path.join(BASE, doc["md_file"])) as f:
            markdown_text = f.read()
        nav_samples, nav_docs = build_nav(doc["out_file"])
        html = render_html(doc["title"], markdown_text, nav_samples, nav_docs)
        out_path = os.path.join(BASE, doc["out_file"])
        with open(out_path, "w") as f:
            f.write(html)
        print(f"Wrote {out_path} ({len(html):,} bytes)")


if __name__ == "__main__":
    main()
