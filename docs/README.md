# Interactive figures — browsable data page

Static site: `index.html` (single page, light/dark toggle, a left sidebar
listing each figure type; clicking one lays out every figure in that
category side by side in a responsive grid — no per-figure scrolling
required, just more rows as the window narrows) plus `data/<Category>/`
(one HTML file per interactive figure, copied straight from
`interactive_analysis.ipynb`'s `new_outputs_interactive/`).

The sidebar has 14 entries (13 until `Mapping (6WKR)` was added on 2026-11-30, see below). `Boxplots`, `Lollipops` and `PWES` map 1:1 to
their `new_outputs_interactive/` subfolder; `Cluster Heatmaps` and the five
added on 2026-11-29 (see below) map to theirs through `FOLDER_OVERRIDE`,
since their titles have spaces their folders do not. `Scatterplots`
is split into 4 sidebar categories — `WT Scatterplots`, `Q575R Scatterplots`,
`Stability Scatterplots` and `Correlation Scatterplots` — that all point at
the single `data/Scatterplots/` folder (see `FOLDER_OVERRIDE` in
`index.html`); the 10 combined per-gene stability scatterplots (each already
shows both the GFP-EZH2 and GFP-EED constructs together) live under the one
`Stability Scatterplots` entry (was split into separate `EZH2 Stability
Scatterplots` / `EED Stability Scatterplots` entries pointing at the same
files -- merged per Calvin's 2026-10-07 request, since the data was always
identical either way).

Per a 2026-09-28 request: `Lollipops` now only contains the screen-derived
lollipops (`Q575R_*`, `LOF_Stability_*`); the FoldX/ThermoMPNN
predicted-ddG stability-prediction lollipops were removed entirely (the
84th-percentile FoldX cutoff was passing 17-21% of guides per gene — too
dense on a small plot — and rather than re-tune it, the predictor-based
lollipops are dropped, keeping only screen data). Lollipops are ordered
EZH2, EED, SUZ12, AEBP2, JARID2 (was alphabetical). `ClusteredHeatmaps` now
only keeps the base `ABE_ClusteredHeatmap_K6` / `CBE_ClusteredHeatmap_K6`
(the cutoff-3 and per-cluster subset heatmaps were dropped). These same
changes were made in `master_analysis.ipynb` (the static figures).

Per a 2026-09-29 follow-up request: `ClusteredHeatmaps` now keeps the
cutoff-3, ARI-validated guide set instead — `ABE_ClusteredHeatmap_K6_Raw_Cutoff3`
/ `CBE_ClusteredHeatmap_K6_Raw_Cutoff3` (still 1 file per editor).
`Boxplots` dropped the MTF2-screen "PRC2i-D0" mutation-type plot and
renamed the 3 remaining MTF2-derived boxplots with an `MTF2_` prefix.
`Q575R Scatterplots` was trimmed per gene to just the large "DMSO-PRC2i"
and small "PRC2i-D0" plots (MTF2's 3 scatterplots, which have no
large/small size variants, are unchanged). `Correlation Scatterplots` now
keeps only `Parental-Q575R-ABE-correlation_scatterplot`, the 2
GFP-EZH2/GFP-EED plots, and the 2 DMSO-PRC2i/PRC2i-D0 plots (the
DMSO-PRC2i/DMSO-D0 pair and the MTF2-screen
`Q575R-DMSO-PRC2i-DMSO-D0-ABE` plot were dropped). See `errors.md`'s
2026-09-29 entry for the full breakdown. These same changes were made in
`master_analysis.ipynb` (the static figures).

Per a same-day (2026-09-29) follow-up: `Correlation Scatterplots` also
dropped the `Scatter_GFP-MAX_{ABE,CBE,merged}_{FoldX,ThermoMPNN}` predictor
plots (5 files left). `Lollipops` was trimmed to the split-axis version only
for both the Q575R and LOF-vs-Stability sets (20 files, was 40) — while
checking this, a `be_scan` library bug was found and fixed: the interactive
lollipops' negative/bottom-panel hit filter (`abs(value) >= threshold` with
a negative threshold) never actually filtered anything, so the bottom panel
of every interactive lollipop was showing every data point instead of just
the real hits; it's now monkey-patched in `interactive_analysis.ipynb`'s
imports cell to match the static notebook's filtering. `Boxplots`,
`ClusteredHeatmaps`, `PWES` and `WT/Q575R/Stability Scatterplots` are
unchanged from the entry above. See `errors.md` for the full breakdown.

### Mapping (6WKR): resolved vs unresolved (2026-11-30)

A second version of the pLDDT bars, per Calvin's request: the same hits per
gene and screen, stacked by whether the edited residue is **resolved** (has
coordinates) in the 6WKR structure instead of by AlphaFold confidence band.
It is its own sidebar entry, **Mapping (6WKR)** (2 figures,
`Resolved6WKR_{ABE,CBE}_AllScreens.html`), directly under `Mapping (pLDDT)`
and reading from the same `data/Mapping/` folder through `FOLDER_OVERRIDE`,
with its own two-colour legend bar (`RESOLVED_6WKR_LEGEND`).

Hits are moved into 6WKR's own residue numbering before the lookup
(`code/pymol_export.py`: `screen_to_6wkr_residue()`, `load_6wkr_resolved()`):
EZH2 isoform 2 to isoform 1 (299-303 have no counterpart, later residues
shift by -5), AEBP2 by -208 (chain P is numbered 1-295 for residues 209-503),
JARID2 only up to residue 450 and resolved on either of its two chains (B and
E), EED and SUZ12 unchanged. "Unresolved" therefore covers both residues in
the 6WKR construct that were not built and residues the construct does not
contain; `new_outputs/Mapping/Resolved6WKR_hits.csv` (written by
`master_analysis.ipynb`) says which, per hit. Of the 579 hits, 459 are
resolved (ABE 350 of 415, CBE 109 of 164), 74 are in the construct but not
built, and 46 are outside it.

Both notebooks gained one markdown and one code cell right after their pLDDT
cell, and the pLDDT cell's bar-drawing function gained optional `colors` and
`legend_title` arguments so the new cell reuses it. `index.html` needed three
hand edits (`DESCRIPTIONS`, `CLUSTER_FIGURE_CATEGORIES`, the `niceName`
pattern). Only the pLDDT and 6WKR cells were re-run, not the whole notebooks.

### Sections 9 and 10 of the notebook (2026-11-29)

`interactive_analysis.ipynb` grew interactive twins of what
`master_analysis.ipynb` added in its structure-mapping and "KMeans Clusters
Additional Analysis" sections, and the page grew 5 sidebar entries for them:

- **Mapping (pLDDT)** (2) — `Mapping/`, the hit counts per gene and screen
  stacked by AlphaFold confidence band. It sits with the structure mapping
  it comes from, just above `Cluster Heatmaps`.
- **Cluster Violins** (7) — `ClusterViolins/`, predicted ddG of a cluster
  against the library background.
- **Cluster Forests** (7) — `ClusterForests/`, feature enrichment per cluster.
- **Cluster Substitution Matrices** (7) —
  `ClusterSubstitutionMatrices/`, odds ratio and significance of every
  wild-to-mutant substitution.
- **Cluster Gene Heatmaps** (55) — `ClusterGeneHeatmaps/`, the clustered
  heatmap split per cluster and per gene, plus the one colour key the
  notebook writes once for all 54 panels. This one is laid out as a grid
  rather than a flow: five fixed columns, one per gene, one row per
  editor-and-cluster. Six editor/cluster/gene combinations have no guides
  and therefore no figure, so the manifest carries a `null` in their place
  and `index.html` renders an empty cell — otherwise the panels after a
  hole would shift left and a column would stop being one gene. Each panel
  is a fifth of the content width, so its type is scaled up 1.4x rather
  than the usual 2x, its screen names are shortened on the axis (the hover
  text keeps the full name), and the title carries the cluster and the
  gene.

A gene-composition **Cluster Pies** entry was also added that day and
removed again the same day, per Calvin's request; the pies remain in
`master_analysis.ipynb` as static figures. `ClusteredHeatmaps` was renamed
to **Cluster Heatmaps** at the same time (the `data/` folder keeps its old
name, so the rename is a `FOLDER_OVERRIDE` entry).

These are the only figures on the page with no `be_scan.figure_interactive`
counterpart: the notebook builds them from `plotly.graph_objects` directly,
but off the same `code/structural_enrichment.py` calls the static figures
use, so the numbers cannot drift from print (the per-cluster odds-ratio
tables it writes to `ClusterOddsRatios/` come out identical to
`new_outputs/ClusteredHeatmaps/OddsRatios/`). `ClusterOddsRatios/` holds
TSVs, not figures, and no sidebar entry points at it.

Three things changed in the build for this round:

- **`build_webpage.py` is incremental.** A category whose source folder is
  missing from `new_outputs_interactive/` keeps what `data/` and
  `manifest.json` already have, instead of failing. Re-running only the
  notebook's new sections is therefore enough to rebuild the page -- the
  45 MB PWES heatmap does not have to be regenerated to add a sidebar
  entry. It also no longer hardcodes `/home/claude/project` as the repo
  root (it derives it from the script's own location), and its
  on-disk-vs-manifest check now only counts `.html`.
- **`build_webpage.py` writes `index.html`'s `MANIFEST_SEGMENTS` and
  `FOLDER_OVERRIDE`** from the same `CATEGORIES` table, so embedding the
  manifest is no longer a separate manual step and the page cannot fall
  out of sync with `data/`. Everything else in `index.html` (`LAYOUT`,
  `DESCRIPTIONS`, `niceName`) is still edited by hand.
- **Every figure gets `html, body {height: 100%}`.** The wrapper div is
  stretched to `height:100%`, which only resolves against an ancestor that
  has a height; plotly's older exports shipped that rule in `<head>` and
  the version these new figures were written with does not, so a new
  figure rendered 0 px tall -- a blank card -- until the build step added
  it. Figures exported either way now carry it.

The figure list itself retracts: the hamburger button at the top left hides
the sidebar and brings it back, and the choice is remembered in
`localStorage` (`prc2-nav`), like the light/dark setting. Hiding it is a
`display: none` on the nav rather than an animated width -- a transition
can be left stranded part-way by a browser that throttles it, and a
half-open sidebar is worse than an instant one. Every figure is a plotly
plot sized to its container, so the toggle also dispatches a `resize` into
each iframe afterwards; plotly redraws on its own window's resize event and
the figures take the width the sidebar gave back.

`index.html` also loads its iframes lazily now (`loading="lazy"`), which
matters for Cluster Gene Heatmaps' 55 documents in one grid, and
`niceName()` learned the `{editor}_cluster{roman}_{gene}` grammar so those
cards read "ABE cluster III, sgEZH2" rather than "ABE clusterIII EZH2".

### Shared legends (2026-09-29 follow-up)

Each sidebar page now shows one static (non-clickable) legend bar at the
top, and the plots underneath it have their own inline Plotly legend
hidden, instead of every plot carrying its own legend. This is implemented
in `build_webpage.py` (new — see "Regenerating" below), not in
`interactive_analysis.ipynb`: `be_scan.figure_plot.figure_interactive` has
no clean parameter to redirect a plot's legend the way the static
pipeline's `legend=replace(LEGEND, ..., path=...)` writes one to a
separate file, so the build script instead parses each candidate file's
embedded `Plotly.newPlot(...)` JSON, groups files that share an identical
color scheme, and writes a copy to `data/` with `layout.showlegend`
forced to `false` for files in a shared group (files with a unique or
nonexistent inline legend are copied through unchanged).

Groups found: all 29 WT/Q575R/Stability-gene scatterplots plus the 1
Parental correlation-scatterplot share one 3-color mutation-type palette;
4 of the 5 Correlation Scatterplots share a 5-color gene palette (the 5th,
`Parental-Q575R-ABE`, gets its own legend bar since it's on the
mutation-type scheme instead); exactly 2 Boxplots
(`PRC2_Quartile_WT_Q575R_Boxplot`, `WT_Resistance_Boxplot`) share a
7-color gene palette — the other 10 Boxplots have no inline legend at all
(mutation/gene categories are already printed on the x-axis) so nothing
changed for them; Lollipops split into 4 groups of 5 genes each
(`LOF_Stability_ABE/CBE`, `Q575R_ABE/CBE`), now reordered into 4
contiguous gene-ordered blocks (EZH2/EED/SUZ12/AEBP2/JARID2) instead of
interleaved, so each legend sits directly above the 5 plots it covers.
`ClusteredHeatmaps` and `PWES` are unchanged.

`manifest.json`'s shape changed from `{category: [files]}` to `{category:
[{legend: [...]|null, files: [...]}]}` — a "segment"; `index.html`'s
embedded `MANIFEST_SEGMENTS` mirrors it, and `renderCategory()` renders a
legend bar above each segment's own grid instead of one flat grid per
category. See `errors.md`'s 2026-09-29 follow-up entry for the full
breakdown of how the groups were determined.

### Figures filling their card, the real fix (2026-09-29 follow-up)

The 2026-09-28 fix below (stretch the wrapper div, dispatch a `resize`
event) turned out not to be reliable enough in practice -- figures were
still drawing at their tiny native export size inside much bigger cards,
because each figure's `layout` hardcodes its native pixel `width`/`height`
and `config.responsive: true` doesn't override that on its own.
`build_webpage.py` now fixes this properly for every figure in every
category (not just the legend-touched ones): it drops `layout.width`/
`height`, sets `layout.autosize = true`, and rewrites the wrapper div's
inline style to `100%`/`100%`, so the figure measures its real container
and fills it from the first paint. `index.html`'s `attachResponsiveFill`
is now just a harmless margin/overflow cleanup on iframe load -- the
resize-dispatch trick is gone.

While tracking this down, a real bug was also found and fixed in
`plotly_json.py`: its bracket-scanner located the end of the
`Plotly.newPlot(id, data, layout, config` arguments but not the call's own
closing `)`, so every legend-suppressed file got a stray extra `)` left
over from the original text -- a silent JS syntax error that meant
`Plotly.newPlot` never ran at all in any of those 66 files (they rendered
as pure blank space, not just badly-sized). See `errors.md`'s same-day
follow-up entry for the full story, including how this was actually
verified by rendering in headless Chromium with the exact Plotly build
the figures were exported with, rather than trusting a JSON re-parse.

### Figures filling their card (2026-09-28 follow-up fix, superseded above)

Each exported Plotly figure has a small **fixed-pixel** outer wrapper div
(e.g. ~325x212px for a scatterplot, ~423x605px for a ClusteredHeatmap)
around the actual `plotly-graph-div`. Just enlarging the iframe/card around
it did nothing, because that outer div never grows past its native
export size — this was the "mostly wasted space" bug. The fix
(`attachResponsiveFill` in `index.html`) forces that outer wrapper's
`width`/`height` to `100%` once the iframe loads, then fires a `resize`
event on the iframe's `contentWindow` (immediately, then again at 60ms and
250ms) so Plotly's own `{responsive: true}` config re-measures the now
full-size container and relayouts the plot to fill it.

Per-category sizing (`LAYOUT` in `index.html`, replacing one fixed card
size for everything):

- **ClusteredHeatmaps**: tall cards (`calc(100vh - 200px)`, min 560px) in
  an `auto-fit minmax(380px, 1fr)` grid, so both heatmaps fill the page
  height with no scrolling.
- **PWES**: a strict 2-column grid. The heatmap, boxplots, histogram and
  clustermap files each span the full row at `calc(100vh - 200px)` height
  (one long window per plot, per request); the 3 gene `cluster_scatterplots`
  files (EZH2, EED, SUZ12) stay at normal height, 2 across, in the same
  grid.
- Everything else (Scatterplots, Boxplots, Lollipops): `auto-fit
  minmax(460px, 1fr)` at 480px card height.

Also fixed this round: the gene-order sort for the split scatterplot
categories (`WT Scatterplots`, `Q575R Scatterplots`, `Stability
Scatterplots`) had silently fallen back to alphabetical order, because the
stability-scatterplot filenames all contain the substring `GFP_EZH2_EED_K562`
(the construct name), so a naive "does the filename contain EZH2"
substring check matched every file instead of the actual guide gene. The
sort now keys off the filename's **leading prefix** (the gene name before
the first `-`) instead of a substring search, and all scatterplot
categories are correctly ordered EZH2, EED, SUZ12, AEBP2, JARID2 (MTF2
last, since it's outside the requested gene list).

`index.html` has the figure list (which files exist per category) baked
into it directly, as an inline `<script>` block, rather than fetched from a
separate `manifest.json` at load time — a `fetch()` of a sibling file is
blocked by the browser when the page is opened as a plain `file://` page
(e.g. double-clicked from Finder or a Drive folder), which is how this page
will be opened most of the time. `manifest.json` still exists alongside it
as the source the build step reads from (see below), but the page itself
doesn't need it at runtime.

## Viewing it

Because the figure list is embedded, **you can just double-click
`index.html`** — no server, no GitHub Pages, no build step required. That
also means it can be opened straight from this Drive folder.

## Publishing via GitHub Pages (optional)

If you want a shareable URL instead of (or in addition to) opening the file
locally: this folder is already named `docs/` for exactly this purpose —
in the repo's Settings → Pages, set the source to the `main` branch,
`/docs` folder. Push, and everything here is client-side, same as viewing
it locally; no further build step runs on GitHub's end.

## Regenerating after re-running `interactive_analysis.ipynb`

Re-run the notebook, then from `docs/` run `python3 build_webpage.py`.
It reads `new_outputs_interactive/`, rebuilds `data/` (suppressing the
inline legend on files that belong to a shared-legend group, copying
everything else unchanged), and rewrites `manifest.json`. It prints a
warning if any on-disk figure isn't referenced by any category's file
list, or vice versa, so a change in `interactive_analysis.ipynb`'s output
(a renamed/added/removed file) doesn't silently fall out of the page.

`build_webpage.py` **does** now rewrite `index.html`'s embedded
`MANIFEST_SEGMENTS` and `FOLDER_OVERRIDE` from its own `CATEGORIES` table
(it used to leave both alone, which made embedding the manifest a separate
manual step). The segment groupings themselves — which files share a legend
— were still determined once by inspecting the figures' actual Plotly JSON,
and live in `CATEGORIES`. If the notebook's output changes in a way that
could change a color scheme or grouping (a new gene added, a palette
recolored), re-derive the groups (`plotly_json.py` has the JSON-parsing
helper used to do this) and edit `CATEGORIES` before re-running the build.
`LAYOUT`, `DESCRIPTIONS` and `niceName()` in `index.html` are not generated
and still need a hand edit when a category is added.

## Note on file sizes

Most figures are a few KB to a few hundred KB (plotly.js itself is loaded
from a CDN, not embedded — see `interactive_analysis.ipynb`'s imports
cell). Two PWES figures are much larger because they're full residue x
residue matrices: `PWES-6WKR-LOF_Stability-PWES_heatmap.html` (~45 MB) and
`PWES-6WKR-LOF_Stability-cluster_clustermap.html` (~13 MB). Both are under
GitHub's 100 MB hard file-size limit, but GitHub will warn about the larger
one when it's pushed — that's expected, not an error.
