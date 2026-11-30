"""
Build docs/data + docs/manifest.json + the embedded MANIFEST_SEGMENTS
in docs/index.html from new_outputs_interactive/, with each sidebar
category split into "segments": a group of files that share one legend and
scheme, plus (for the group's files only) their own inline Plotly legend
patched off (layout.showlegend = False) so the shared header is the only
legend shown for that group. Segments with legend=None are left completely
untouched (byte-identical copy) -- this is how ClusteredHeatmaps, PWES, and
most Boxplots pass through unchanged.

Source of truth for "which files share a scheme" was determined by
parsing every file's embedded Plotly JSON and comparing legend entries
(name+color) -- see the accompanying investigation. Re-run this whenever
interactive_analysis.ipynb regenerates new_outputs_interactive/.

The build is incremental: a category whose source folder is missing from
new_outputs_interactive/ keeps whatever is already in data/ and whatever
manifest.json already says about it, so re-running the notebook's new
sections alone (say sections 9-10) does not require regenerating the 45 MB
PWES figures just to rebuild the page. Only folders that are actually
present are cleared and rewritten.

It also writes index.html's embedded MANIFEST_SEGMENTS, which used to be a
separate manual step -- the segment groupings live in CATEGORIES below, so
there is one source of truth for them and the page cannot fall out of sync
with data/.
"""
import json
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(__file__))
import plotly_json as pj

# The repo root is this file's parent's parent; it used to be hardcoded to the
# path of the machine the page was first built on.
PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJECT, "new_outputs_interactive")
DOCS = os.path.join(PROJECT, "docs")
DATA = os.path.join(DOCS, "data")

# ---------------------------------------------------------------------------
# Legend schemes (label -> css color), determined empirically from the JSON.
# ---------------------------------------------------------------------------
MUT_TYPE_LEGEND = [
    {"label": "Missense", "color": "#fdb462"},
    {"label": "No Mutation/Silent", "color": "#80b1d3"},
    {"label": "Nonsense", "color": "#c03221"},
]
CORR_GENE_LEGEND = [
    {"label": "Control", "color": "#a7d5b9"},
    {"label": "EED", "color": "#7ccdf4"},
    {"label": "EZH2", "color": "#b2b0b0"},
    {"label": "Essential", "color": "#ffcc33"},
    {"label": "SUZ12", "color": "#c19ee0"},
]
BOXPLOT_GENE_LEGEND = [
    {"label": "AEBP2", "color": "#1fc1c1"},
    {"label": "Control", "color": "#f0c93d"},
    {"label": "EED", "color": "#7ccdf4"},
    {"label": "EZH2", "color": "#b2b0b0"},
    {"label": "Essential", "color": "#91caa9"},
    {"label": "JARID2", "color": "#ff9999"},
    {"label": "SUZ12", "color": "#c19ee0"},
]
LOF_ABE_LEGEND = [
    {"label": "Q575R", "color": "#ff5a5a"},
    {"label": "WT", "color": "#feb1c6"},
    {"label": "GFP-EED", "color": "#afffb9"},
    {"label": "GFP-EZH2", "color": "#5aa9e6"},
]
LOF_CBE_LEGEND = [
    {"label": "Q575R CBE39", "color": "#ff5a5a"},
    {"label": "WT CBE39", "color": "#ffd55a"},
    {"label": "WT CBE6", "color": "#feb1c6"},
    {"label": "GFP-EED", "color": "#afffb9"},
    {"label": "GFP-EZH2", "color": "#5aa9e6"},
]
Q575R_ABE_LOL_LEGEND = [{"label": "ABE", "color": "#feb1c6"}]
Q575R_CBE_LOL_LEGEND = [
    {"label": "CBE39", "color": "#feb1c6"},
    {"label": "CBE6", "color": "#5aa9e6"},
]

GENE_ORDER = ["EZH2", "EED", "SUZ12", "AEBP2", "JARID2"]

# --- sections 9 and 10 of interactive_analysis.ipynb -----------------------------
# The pLDDT bars stack the three AlphaFold confidence bands; both editors' charts
# use the same three colours, so one bar covers the category.
PLDDT_LEGEND = [
    {"label": "High (>=70)", "color": "#0053d6"},
    {"label": "Medium (50-70)", "color": "#ffdb13"},
    {"label": "Low (<50)", "color": "#ff7d45"},
]
# The same hits counted by whether 6WKR models the edited residue.
RESOLVED_6WKR_LEGEND = [
    {"label": "Resolved", "color": "#0053d6"},
    {"label": "Unresolved", "color": "#b2b0b0"},
]
CLUSTER_VIOLIN_LEGEND = [
    {"label": "Cluster", "color": "#dc3220"},
    {"label": "Library background", "color": "#005ab5"},
]
# The forest plots colour each marker by direction and significance rather than
# through a plotly legend, so this bar is a key the figures themselves never carry.
CLUSTER_FOREST_LEGEND = [
    {"label": "Enriched (adj. p < 0.05)", "color": "#dc3220"},
    {"label": "Depleted (adj. p < 0.05)", "color": "#005ab5"},
    {"label": "Not significant", "color": "#b5adad"},
]

ROMAN = ["I", "II", "III", "IV", "V", "VI"]
EDITORS = ["ABE", "CBE"]


def lol(prefix, editor):
    return [f"{prefix}_{editor}_{g}_Lollipop_Split.html" for g in GENE_ORDER]


def present(folder, names):
    """Keep the names that exist in new_outputs_interactive/<folder>.

    The per-cluster figures are drawn only where there is something to draw -- a
    cluster below the minimum guide count gets no violin or forest plot, and an
    editor/cluster/gene combination with no guides gets no heatmap panel -- so the
    file list is the product of the editors, clusters and genes filtered by what the
    notebook actually wrote. A file that exists but is not listed here is still
    reported by the on-disk check in main().
    """
    src = os.path.join(SRC, folder)
    if not os.path.isdir(src):
        return list(names)
    return [n for n in names if os.path.isfile(os.path.join(src, n))]


def per_cluster(folder, template):
    return present(folder, [template.format(editor=e, roman=r)
                            for e in EDITORS for r in ROMAN])


def cluster_gene_panels(folder):
    """The gene panels as a grid: one row per editor x cluster, one column per gene.

    index.html lays this segment out five to a row, so the position in the list is
    what puts a gene in its column. An editor/cluster/gene combination with no guides
    has no figure, and is carried here as null so the panels either side of it keep
    their columns instead of shifting left.
    """
    src = os.path.join(SRC, folder)
    out = []
    for editor in EDITORS:
        for roman in ROMAN:
            for gene in GENE_ORDER:
                name = f"{editor}_cluster{roman}_{gene}.html"
                out.append(name if os.path.isfile(os.path.join(src, name)) else None)
    return out


# ---------------------------------------------------------------------------
# Category -> list of segments. Each segment: {legend: [...] | None, files: [...]}
# folder = the new_outputs_interactive/<folder> subfolder the files live in.
# ---------------------------------------------------------------------------
CATEGORIES = {
    "WT Scatterplots": {
        "folder": "Scatterplots",
        "segments": [
            {"legend": MUT_TYPE_LEGEND, "files": [
                "EZH2-Karpas422_WT-ABE-CBE6b-DMSO-D0-Z-Scatterplot.html",
                "EED-Karpas422_WT-ABE-CBE6b-DMSO-D0-Z-Scatterplot.html",
                "SUZ12-Karpas422_WT-ABE-CBE6b-DMSO-D0-Z-Scatterplot.html",
                "AEBP2-Karpas422_WT-ABE-CBE6b-DMSO-D0-Z-Scatterplot.html",
                "JARID2-Karpas422_WT-ABE-CBE6b-DMSO-D0-Z-Scatterplot.html",
                "MTF2-Karpas422_WT-ABE-DMSO-D0-Z-Scatterplot.html",
            ]},
        ],
    },
    "Q575R Scatterplots": {
        "folder": "Scatterplots",
        "segments": [
            {"legend": MUT_TYPE_LEGEND, "files": [
                "EZH2-Karpas422_Q575R-ABE-CBE3-DMSO-PRC2i-Z-Scatterplot.html",
                "EZH2-Karpas422_Q575R-ABE-CBE3-PRC2i-D0-Z-Scatterplot5.html",
                "EED-Karpas422_Q575R-ABE-CBE3-DMSO-PRC2i-Z-Scatterplot.html",
                "EED-Karpas422_Q575R-ABE-CBE3-PRC2i-D0-Z-Scatterplot5.html",
                "SUZ12-Karpas422_Q575R-ABE-CBE3-DMSO-PRC2i-Z-Scatterplot.html",
                "SUZ12-Karpas422_Q575R-ABE-CBE3-PRC2i-D0-Z-Scatterplot5.html",
                "AEBP2-Karpas422_Q575R-ABE-CBE3-DMSO-PRC2i-Z-Scatterplot.html",
                "AEBP2-Karpas422_Q575R-ABE-CBE3-PRC2i-D0-Z-Scatterplot5.html",
                "JARID2-Karpas422_Q575R-ABE-CBE3-DMSO-PRC2i-Z-Scatterplot.html",
                "JARID2-Karpas422_Q575R-ABE-CBE3-PRC2i-D0-Z-Scatterplot5.html",
                "MTF2-Karpas422_Q575R-ABE-DMSO-D0-Z-Scatterplot.html",
                "MTF2-Karpas422_Q575R-ABE-DMSO-PRC2i-Z-Scatterplot.html",
                "MTF2-Karpas422_Q575R-ABE-PRC2i-D0-Z-Scatterplot.html",
            ]},
        ],
    },
    # Was split into separate "EZH2 Stability Scatterplots" / "EED Stability
    # Scatterplots" sidebar entries pointing at the same 10 files (each shows
    # both GFP-EZH2 and GFP-EED constructs together); merged into one
    # "Stability Scatterplots" entry per Calvin's 2026-10-07 request, since
    # the underlying data was always identical either way.
    "Stability Scatterplots": {
        "folder": "Scatterplots",
        "segments": [
            {"legend": MUT_TYPE_LEGEND, "files": [
                "EZH2-GFP_EZH2_EED_K562-ABE-lowGFP-unsorted-Z-Scatterplot.html",
                "EZH2-GFP_EZH2_EED_K562-CBE-lowGFP-unsorted-Z-Scatterplot.html",
                "EED-GFP_EZH2_EED_K562-ABE-lowGFP-unsorted-Z-Scatterplot.html",
                "EED-GFP_EZH2_EED_K562-CBE-lowGFP-unsorted-Z-Scatterplot.html",
                "SUZ12-GFP_EZH2_EED_K562-ABE-lowGFP-unsorted-Z-Scatterplot.html",
                "SUZ12-GFP_EZH2_EED_K562-CBE-lowGFP-unsorted-Z-Scatterplot.html",
                "AEBP2-GFP_EZH2_EED_K562-ABE-lowGFP-unsorted-Z-Scatterplot.html",
                "AEBP2-GFP_EZH2_EED_K562-CBE-lowGFP-unsorted-Z-Scatterplot.html",
                "JARID2-GFP_EZH2_EED_K562-ABE-lowGFP-unsorted-Z-Scatterplot.html",
                "JARID2-GFP_EZH2_EED_K562-CBE-lowGFP-unsorted-Z-Scatterplot.html",
            ]},
        ],
    },
    "Correlation Scatterplots": {
        "folder": "Scatterplots",
        "segments": [
            {"legend": CORR_GENE_LEGEND, "files": [
                "DMSO-PRC2i-PRC2i-D0-ABE-correlation_scatterplot.html",
                "DMSO-PRC2i-PRC2i-D0-CBE-correlation_scatterplot.html",
                "GFP-EZH2-GFP-EED-ABE-correlation_scatterplot.html",
                "GFP-EZH2-GFP-EED-CBE-correlation_scatterplot.html",
            ]},
            {"legend": MUT_TYPE_LEGEND, "files": [
                "Parental-Q575R-ABE-correlation_scatterplot.html",
            ]},
        ],
    },
    "Boxplots": {
        "folder": "Boxplots",
        "segments": [
            {"legend": None, "files": [
                "WT_Boxplot_ByGene.html",
                "WT_Boxplot_ByMutation.html",
                "Q575R_Boxplot_ByGene.html",
                "Q575R_Boxplot_ByMutation.html",
                "Stability_Boxplot_ByGene.html",
                "Stability_Boxplot_ByMutation.html",
                "PRC2_Quartile_WT_Q575R_Density.html",
                "MTF2_WT_DMSOD0_Boxplot_ByMutation.html",
                "MTF2_Q575R_DMSOD0_Boxplot_ByMutation.html",
                "MTF2_Q575R_DMSOPRC2i_Boxplot_ByMutation.html",
            ]},
            {"legend": BOXPLOT_GENE_LEGEND, "files": [
                "PRC2_Quartile_WT_Q575R_Boxplot.html",
                "WT_Resistance_Boxplot.html",
            ]},
        ],
    },
    "Lollipops": {
        "folder": "Lollipops",
        "segments": [
            {"legend": LOF_ABE_LEGEND, "files": lol("LOF_Stability", "ABE")},
            {"legend": LOF_CBE_LEGEND, "files": lol("LOF_Stability", "CBE")},
            {"legend": Q575R_ABE_LOL_LEGEND, "files": lol("Q575R", "ABE")},
            {"legend": Q575R_CBE_LOL_LEGEND, "files": lol("Q575R", "CBE")},
        ],
    },
    # The pLDDT bars sit with the structure mapping they come from, just before the
    # clustered heatmaps rather than after the PWES section.
    "Mapping (pLDDT)": {
        "folder": "Mapping",
        "segments": [
            {"legend": PLDDT_LEGEND, "files": [
                "pLDDT_ABE_AllScreens.html",
                "pLDDT_CBE_AllScreens.html",
            ]},
        ],
    },
    # The 6WKR twin of the pLDDT bars: same hits, same folder, its own two-colour key.
    "Mapping (6WKR)": {
        "folder": "Mapping",
        "segments": [
            {"legend": RESOLVED_6WKR_LEGEND, "files": [
                "Resolved6WKR_ABE_AllScreens.html",
                "Resolved6WKR_CBE_AllScreens.html",
            ]},
        ],
    },
    "Cluster Heatmaps": {
        "folder": "ClusteredHeatmaps",
        "segments": [
            {"legend": None, "files": [
                "ABE_ClusteredHeatmap_K6_Raw_Cutoff3.html",
                "CBE_ClusteredHeatmap_K6_Raw_Cutoff3.html",
            ]},
        ],
    },
    "PWES": {
        "folder": "PWES",
        "segments": [
            {"legend": None, "files": [
                # The two large heatmaps come first, adjacent, so index.html's
                # PWES sizeRules can place them side by side at the same size
                # at the top of the page.
                "PWES-6WKR-LOF_Stability-PWES_heatmap.html",
                "PWES-6WKR-LOF_Stability-cluster_clustermap.html",
                "PWES-6WKR-LOF_Stability-cluster_boxplots.html",
                "PWES-6WKR-LOF_Stability-cluster_histogram.html",
                "PWES-6WKR-LOF_Stability-EZH2-cluster_scatterplots.html",
                "PWES-6WKR-LOF_Stability-EED-cluster_scatterplots.html",
                "PWES-6WKR-LOF_Stability-SUZ12-cluster_scatterplots.html",
            ]},
        ],
    },
    # --- interactive_analysis.ipynb section 10 --------------------------------
    "Cluster Violins": {
        "folder": "ClusterViolins",
        "segments": [
            {"legend": CLUSTER_VIOLIN_LEGEND,
             "files": per_cluster("ClusterViolins",
                                  "Violin_{editor}_cluster{roman}_vs_all_guides.html")},
        ],
    },
    "Cluster Forests": {
        "folder": "ClusterForests",
        "segments": [
            {"legend": CLUSTER_FOREST_LEGEND,
             "files": per_cluster("ClusterForests",
                                  "Forest_{editor}_cluster{roman}_vs_all_guides_Features.html")},
        ],
    },
    "Cluster Substitution Matrices": {
        "folder": "ClusterSubstitutionMatrices",
        "segments": [
            # Each figure carries its own two colorbars (odds ratio, significance),
            # which are per-figure scales rather than a shared key.
            {"legend": None,
             "files": per_cluster("ClusterSubstitutionMatrices",
                                  "Substitution_matrix_{editor}_cluster{roman}_vs_all_guides.html")},
        ],
    },
    "Cluster Gene Heatmaps": {
        "folder": "ClusterGeneHeatmaps",
        "segments": [
            # The colour key is its own figure, written once by the notebook instead
            # of repeated on all 54 panels, so it leads the grid.
            {"legend": None, "files": present("ClusterGeneHeatmaps",
                                              ["Legend_colorbar.html"])},
            {"legend": None, "files": cluster_gene_panels("ClusterGeneHeatmaps")},
        ],
    },
}


_WRAPPER_DIV_RE = re.compile(r'<div style="height:[0-9.]+px; width:[0-9.]+px;">')


# The three PWES per-gene scatterplots (EED/EZH2/SUZ12-cluster_scatterplots)
# color points by cluster. EED and SUZ12 already export every cluster as the
# same neutral gray (#cccccc); only EZH2 has four clusters (31-34) exported
# with distinct colors, which reads as a meaningful highlight it isn't. Flatten
# every trace's marker color to that same neutral gray for all three files so
# none of them singles out clusters by color.
_PWES_SCATTER_RE = re.compile(r"PWES-6WKR-LOF_Stability-(EED|EZH2|SUZ12)-cluster_scatterplots\.html$")
_NEUTRAL_MARKER_COLOR = "#cccccc"


def _flatten_marker_colors(data):
    for trace in data:
        marker = trace.get("marker")
        if isinstance(marker, dict) and "color" in marker:
            marker["color"] = _NEUTRAL_MARKER_COLOR


# The Scatterplots and Lollipops exports draw the gray/colored protein-domain
# background bands as shapes with yref set to a bare data axis ("y", "y2", ...)
# and y0=0, y1=1 -- i.e. the rect only covers data-space y=0 to y=1, not the
# axis's actual range (e.g. [-10, 7.5] or [0, 12]). Depending on the axis, that
# leaves the band as a thin sliver instead of a full-height background fill.
# (The PWES per-gene scatterplots already export these correctly with
# yref="paper", so they're untouched by this.) Fix: for exactly that pattern,
# switch yref to the axis's "domain" variant ("y domain", "y2 domain", ...),
# which Plotly resolves to 0-1 of that axis's own plotting area regardless of
# its data range -- so the band always fills the full height of its subplot.
_BARE_Y_AXIS_RE = re.compile(r"^y(\d*)$")


def _fix_domain_rect_shapes(layout):
    for shape in layout.get("shapes", []):
        if shape.get("type") != "rect":
            continue
        yref = shape.get("yref", "")
        if shape.get("y0") == 0 and shape.get("y1") == 1 and _BARE_Y_AXIS_RE.match(yref):
            shape["yref"] = yref + " domain"


# The wrapper div above is stretched to height:100%, which only resolves to
# something if its ancestors have a height -- plotly's older exports shipped a
# "html, body {height: 100%}" rule in <head> that did exactly that, and the
# current ones do not. Without it the figure measures 0 tall and the card renders
# blank. Add the rule where it is missing rather than depending on the plotly
# version the notebook happened to export with.
_FULL_HEIGHT_STYLE = "<style>html, body {height: 100%;}</style>"


def _ensure_full_height(html):
    if "html, body {height: 100%;}" in html:
        return html
    if "</head>" in html:
        return html.replace("</head>", f"    {_FULL_HEIGHT_STYLE}\n</head>", 1)
    return html.replace("<body>", f"{_FULL_HEIGHT_STYLE}<body>", 1)


def process_figure(src_path, dst_path, hide_legend, flatten_colors=False):
    """Write src_path to dst_path with fixes applied to every figure
    (not just legend-suppressed ones):

    1. Every exported figure hardcodes layout.width/height to its native
       export pixel size (e.g. 325x212) and wraps the plot in an outer div
       with that same fixed pixel size baked into its inline style. The
       page's card/iframe is much bigger than that, so the plot only ever
       drew at its tiny native size in the corner of a mostly-empty card --
       config.responsive:true does NOT override an explicitly-set
       layout.width/height on its own. Fix: drop width/height from layout,
       set autosize=True, and rewrite the wrapper div's inline style to
       100%/100% so Plotly measures the actual (much bigger) card and
       draws to fill it from the first paint -- no runtime resize-dispatch
       hack needed.
    2. hide_legend=True also forces layout.showlegend=False, for files
       that belong to a shared-legend group (see CATEGORIES above).
    3. flatten_colors=True forces every trace's marker.color to a single
       neutral gray -- see _flatten_marker_colors above.
    4. Domain-background rect shapes with yref pinned to bare data-axis
       y=0..1 are switched to the "<axis> domain" yref so they fill the
       whole subplot height -- see _fix_domain_rect_shapes above.
    """
    html, div_id, data, layout, config, (start, end) = pj.load(src_path)
    layout.pop("width", None)
    layout.pop("height", None)
    layout["autosize"] = True
    if hide_legend:
        layout["showlegend"] = False
    if flatten_colors:
        _flatten_marker_colors(data)
    _fix_domain_rect_shapes(layout)
    new_call = "Plotly.newPlot(\"%s\", %s, %s, %s)" % (
        div_id, json.dumps(data), json.dumps(layout), json.dumps(config),
    )
    new_html = html[:start] + new_call + html[end:]
    new_html = _WRAPPER_DIV_RE.sub('<div style="height:100%; width:100%;">', new_html, count=1)
    new_html = _ensure_full_height(new_html)
    os.makedirs(os.path.dirname(dst_path), exist_ok=True)
    with open(dst_path, "w", encoding="utf-8") as f:
        f.write(new_html)


# index.html embeds the manifest rather than fetching it, so the page works when
# it is opened as a plain file:// document (double-clicked out of Finder or a
# Drive folder), where fetch() of a sibling file is blocked.
_EMBEDDED_RE = re.compile(r"^var MANIFEST_SEGMENTS = .*$", re.MULTILINE)
# A sidebar category reads its figures out of data/<category>/ unless this map
# sends it somewhere else: the four scatterplot categories are views into one
# folder, and the section 9/10 categories are titled with spaces their folders
# do not have.
_FOLDER_RE = re.compile(r"^var FOLDER_OVERRIDE = \{.*?^\};$", re.MULTILINE | re.DOTALL)


def write_embedded_manifest(manifest, index_path):
    html = open(index_path, encoding="utf-8").read()
    line = "var MANIFEST_SEGMENTS = " + json.dumps(manifest, separators=(",", ":"))
    html, n = _EMBEDDED_RE.subn(lambda _m: line, html, count=1)
    if n != 1:
        raise RuntimeError("could not find the MANIFEST_SEGMENTS line in index.html")
    overrides = {c: cfg["folder"] for c, cfg in CATEGORIES.items()
                 if cfg["folder"] != c}
    block = ("var FOLDER_OVERRIDE = "
             + json.dumps(overrides, indent=2).replace("\n}", "\n}") + ";")
    html, n = _FOLDER_RE.subn(lambda _m: block, html, count=1)
    if n != 1:
        raise RuntimeError("could not find the FOLDER_OVERRIDE block in index.html")
    with open(index_path, "w", encoding="utf-8") as f:
        f.write(html)
    known = re.search(r"var DESCRIPTIONS = \{(.*?)\n  \};", html, re.S)
    if known:
        described = set(re.findall(r'"([^"]+)":', known.group(1)))
        for category in manifest:
            if category not in described:
                print(f"NOTE: index.html has no DESCRIPTIONS entry for {category!r}")


# A category that was renamed finds its previous manifest entry under the old name,
# so an incremental build (one whose source folder is absent) still has something to
# carry over. "ClusteredHeatmaps" became "Cluster Heatmaps" on 2026-11-29.
RENAMED_FROM = {"Cluster Heatmaps": "ClusteredHeatmaps"}   # renamed 2026-11-29


def main():
    # A category whose source folder is missing is left exactly as it is in data/
    # and in manifest.json: that is what makes it possible to rebuild the page
    # after re-running only part of interactive_analysis.ipynb.
    old_manifest = {}
    manifest_path = os.path.join(DOCS, "manifest.json")
    if os.path.isfile(manifest_path):
        old_manifest = json.load(open(manifest_path, encoding="utf-8"))

    available = {cfg["folder"] for cfg in CATEGORIES.values()
                 if os.path.isdir(os.path.join(SRC, cfg["folder"]))}
    skipped = {cfg["folder"] for cfg in CATEGORIES.values()} - available
    if skipped:
        print("not in new_outputs_interactive/, keeping what data/ already has:",
              ", ".join(sorted(skipped)))

    for folder in available:
        dst_dir = os.path.join(DATA, folder)
        if os.path.isdir(dst_dir):
            shutil.rmtree(dst_dir)
        os.makedirs(dst_dir, exist_ok=True)

    manifest = {}
    n_suppressed = 0
    n_copied = 0
    for category, cfg in CATEGORIES.items():
        folder = cfg["folder"]
        if folder not in available:
            # the current name if the last build already used it, else the old one
            was = category if category in old_manifest else RENAMED_FROM.get(category, category)
            if was not in old_manifest:
                raise FileNotFoundError(
                    f"{category}: no source folder {os.path.join(SRC, folder)} and "
                    f"nothing in manifest.json to fall back on")
            manifest[category] = old_manifest[was]
            continue
        seg_out = []
        seen_files_in_cat = set()
        for seg in cfg["segments"]:
            for fname in seg["files"]:
                if fname is None:       # a gap in a grid-laid-out segment
                    continue
                src_path = os.path.join(SRC, folder, fname)
                dst_path = os.path.join(DATA, folder, fname)
                if not os.path.isfile(src_path):
                    raise FileNotFoundError(src_path)
                if fname not in seen_files_in_cat:
                    process_figure(
                        src_path, dst_path,
                        hide_legend=seg["legend"] is not None,
                        flatten_colors=bool(_PWES_SCATTER_RE.search(fname)),
                    )
                    if seg["legend"] is not None:
                        n_suppressed += 1
                    else:
                        n_copied += 1
                    seen_files_in_cat.add(fname)
            seg_out.append({"legend": seg["legend"], "files": seg["files"]})
        manifest[category] = seg_out

    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    write_embedded_manifest(manifest, os.path.join(DOCS, "index.html"))

    print(f"legend-suppressed + fill-fixed {n_suppressed} files, fill-fixed only {n_copied} files")
    total = sum(len([f for f in seg["files"] if f]) for segs in manifest.values()
                for seg in segs)
    print(f"total figures across all segments: {total}")

    # sanity: every figure that exists in new_outputs_interactive for the folders
    # this run rebuilt should appear at least once in the manifest, and vice versa.
    # Only .html is a figure -- the notebook also writes the odds-ratio tables.
    for folder in sorted(available):
        on_disk = {f for f in os.listdir(os.path.join(SRC, folder))
                   if f.endswith(".html")}
        in_manifest = set()
        for category, cfg in CATEGORIES.items():
            if cfg["folder"] != folder:
                continue
            for seg in cfg["segments"]:
                in_manifest.update(f for f in seg["files"] if f)
        missing = on_disk - in_manifest
        extra = in_manifest - on_disk
        if missing:
            print(f"WARNING: {folder} has files on disk not in manifest: {missing}")
        if extra:
            print(f"WARNING: {folder} manifest references files not on disk: {extra}")

    return manifest


if __name__ == "__main__":
    main()
