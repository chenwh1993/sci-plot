# Physical Sizing, Aspect Ratios & Compact Multi-Panel Layout

Empirically calibrated from 846 main figures and 3,859 subpanel slots across 167 high-IF research papers + official *Nature*, *Cell Press*, and *Science* artwork guides.

## 1. Journal Canvas Grids (1:1 Print Scale)

| Journal Family | 1-Column | 1.5-Column | Full Width (2-Col / 3-Col) | Safe Max Height | Panel Labels |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Nature Portfolio** (*Nature*, *Nat Med*, *Nat Genet*, *Nat Cancer*, *Nat Immunol*, *Nat Commun*) | 89 mm | 120–136 mm | **180 mm** (max 183 mm) | 225 mm (max 247 mm) | **8 pt bold** `a, b, c` (subjournals: 9 pt) |
| **Cell Press** (*Cell*, *Cancer Cell*, *Immunity*, *Cell Metab*) | 85 mm | 114 mm | **174 mm** | 220 mm (max 230 mm) | **9 pt bold** `A, B, C` |
| **Science (AAAS)** (*Science*, *Sci Immunol*, *Sci Transl Med*) | 57 mm | 121 mm | **184 mm** | 220 mm | **10 pt bold** `A, B, C` |

> **Golden Conversion**: `inches = mm / 25.4`. Always pass exact `mm` converted to inches at export time so panels assemble in Adobe Illustrator at **100% scale** with zero distortion of font size or stroke width.

### Dual-Mode Width & Compact Plate Geometry Laws (v2.8 — Empirically Calibrated!)

A major reason multi-panel plates look airy or empty — even with 8–10 panels — is **conflating standalone subpanel widths with full-page plate widths** and **stacking double vertical padding between rows**. Strictly separate the two modes:

1. **Mode A — Standalone Single-Panel Export (`mode = "standalone"`)**:
   - Used when exporting one chart alone (for single-column submission, slides, visual inspection, or manual Illustrator placement).
   - Uses comfortable self-contained widths (**`52–89 mm`** for standard statistical charts; **`85–120 mm`** for matrices/forests/UMAP+legend) and `2.0 mm` outer margins.
2. **Mode B — Multi-Panel Plate Assembly (`mode = "plate"`, Full-Page `180 / 174 / 184 mm`)**:
   - **Strict Horizontal Row-Fill Exact Budget**: Allocate **100% of usable row width** (`W_usable = W_page − 2 × margin_x`, i.e., `177.0 mm` for *Nature* `180 mm`, `171.0 mm` for *Cell* `174 mm`, `181.0 mm` for *Science* `184 mm`) across that row's panels + tight column gutter **`col_gap_mm = 2.0–3.0 mm` (default `2.5 mm`)**:
     $$\sum_{i=1}^{k} w_i + (k - 1)\cdot \text{col\_gap\_mm} = W_{\text{usable}}$$
   - **Content-Proportional Asymmetric Row Weights (NEVER Equal Halves for Narrow/Square Plots!)**:
     - Do **NOT** drop a `45 × 45 mm` square heatmap or a 2-group boxplot into a `90 mm` half-page slot (creates `20–30 mm` of dead horizontal side air!).
     - Size `aspect="equal"` heatmaps/UMAPs/spatial plots to **`slot_w ≈ row_h + left_labels + cbar`** (`48–68 mm`) and give the remaining horizontal width in that row to wider companions (e.g., `62 + 112.5 mm`, or `54 + 62 + 56 mm`), computed automatically via `compute_plate_row_widths()` (Python) / `compute_plate_row_widths_r()` (R)!
   - **Compact Vertical Inter-Row Spacing (`2.2–3.8 mm` ink-to-ink — Real *Nature* Median `2.5–3.1 mm`!)**:
     - **Target ink-to-ink gap between consecutive rows**: **`2.5–3.2 mm`** for Main Figures (`2.2–3.8 mm` window; warn **`≥ 5.5 mm`**!), **`3.0–4.5 mm`** for Supp/ED (warn **`≥ 7.5 mm`**!).
     - **Kill Double-Padding Stacking**:
       - *PDF Assembly (`assemble_cns_plate()`)*: ALWAYS tightly crop each standalone subpanel PDF to its **exact ink bounding box** (`crop_pad_mm = 0.4 mm`, 100% lossless vector clip) BEFORE placing rows at `row_gap_mm = 2.8 mm`!
       - *Direct Multi-Panel Canvas*: In Python use `create_compact_plate_grid(..., row_gap_mm=2.8, col_gap_mm=2.5)` (exact mm axis rects — zero hidden matplotlib `12%` margins or `hspace=0.38` canyons!); in R use `theme_cns(mode = "plate")` (`plot.margin = margin(0.7, 1.0, 0.7, 1.0, "mm")`) + `compose_cns_plate_r()`.
       - *Inline Flush Panel Letters*: Anchor bold `a, b, c` letters flush with the top edge of each row (`dy = 0.0–1.0 mm`, horizontally aligned with panel titles) instead of burning a separate `4 mm` empty header strip above every row!
       - *Row-Height Grouping*: Pair tall rotated-x-label (`+45°/+90°`) panels on the same row and short-x-label panels together so one tall panel never creates an empty white strip beneath its neighbors.

### Row Slot Budgets (`180 mm` *Nature* Full Width, `1.5 mm` Outer Margin, `2.5 mm` Gutter → `177 mm` Usable)
- **1 panel / row (Full-Width Hero / Strip)**: **`177 mm`**
- **2 panels / row (Asymmetric Preferred!)**: `87.2 + 87.2 mm` (50/50), **`116 + 58.5 mm`** (2:1), **`106 + 68.5 mm`** (60/40), **`122 + 52.5 mm`** (square heatmap + wide matrix!)
- **3 panels / row (Most Common CNS Row!)**: `57.3 + 57.3 + 57.3 mm` (equal) or **`74 + 52 + 46 mm`** (weighted: forest/bar + scatter + boxplot!)
- **4 panels / row (Compact Statistical Row!)**: `42.4 × 4 mm` (equal) or **`54 + 42 + 40 + 33.5 mm`** (weighted!)
- **5 panels / row (Ultra-Compact Small Multiples)**: **`33.4 × 5 mm`** (2-group boxplots/bars/mini-UMAPs)
- *(For Cell `174 mm` [`171 mm` usable], subtract ~1.5 mm per column: `84.2 / 55.3 / 40.9 / 32.2 mm`.)*

---

## 2. Dual-Mode Subpanel Dimensions & Aspect Ratios (`Standalone` vs `Multi-Panel Plate`)

Use **Column 2 (`Standalone`)** when plotting an individual subpanel on its own canvas, and **Column 3 (`Multi-Panel Plate`)** when sizing panels to pack tightly inside a `180 / 174 / 184 mm` full-page figure (`n = 3,859` CNS subpanel slots):

| Chart Type | **Standalone Panel `W × H` (mm)** *(Self-Contained)* | **Multi-Panel Plate `W × H` (mm)** *(Tight Row-Fill)* | Plot-Box Aspect (`W:H`) | Empirical CNS Plate Median (IQR) | Sizing Formula / Tight-Plate Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Boxplot / Bar (2 groups)** | `45 × 46` to `56 × 50` | **`28 × 38`** to **`38 × 42`** | `0.65–0.85 : 1` (tall) | W 37 (34–44), H 41 | Plate: `W ≈ 14 + 7 × n_groups`; **4–5/row**, NEVER 60–88 mm wide! |
| **Boxplot / Violin / Bar (3–5 groups)** | `56 × 48` to `68 × 52` | **`38 × 40`** to **`52 × 44`** | `0.9–1.15 : 1` | W 45 (42–57), H 43 | `+45°` x-tilt or 2-line wrap; **3–4/row** |
| **Stacked Bar (composition, 3–8 bars)** | `58 × 50` to `72 × 52` | **`40 × 44`** to **`56 × 45`** | `0.85–1.25 : 1` | W 45, H 57 | Horizontal 100% bar: `115–177 × 24–30 mm` |
| **Volcano / MA Plot** | `60 × 54` to `72 × 58` | **`44 × 42`** to **`56 × 48`** | `1.0–1.15 : 1` | W 54 (43–67), H 43 | Square plot box + compact top counts; **3–4/row** |
| **Kaplan-Meier Survival (curve only)** | `64 × 48` to `78 × 52` | **`46 × 38`** to **`56 × 42`** | `1.25–1.4 : 1` | W 56 (45–85), H 39 | Legend inside upper-right; `HR/p` lower-left |
| **Kaplan-Meier + Risk Table** | `62 × 60` to `76 × 64` | **`42 × 48`** to **`56 × 52`** | `0.85–1.05 : 1` | W 44–56, H 50–55 | Fits **3–4/row** across 180 mm (`42–56 mm` each!) |
| **Line / Tumor Growth / Time Course** | `66 × 48` to `82 × 52` | **`48 × 38`** to **`60 × 42`** | `1.35–1.5 : 1` | W 53 (50–72), H 42 | Direct endpoint labels or shared top legend |
| **Scatter / Correlation / ROC** | `58 × 56` to `70 × 64` | **`40 × 40`** to **`52 × 46`** | `1.0 : 1` (strict square) | W 54–71, H 43 | Tuck `ρ`, `p`, `n` inside empty corner; **3–4/row** |
| **UMAP / t-SNE (direct-labeled, mini L-axis)** | `64 × 62` to `82 × 76` | **`44 × 44`** to **`58 × 52`** | `1.0 : 1` (point cloud) | W 63 (52–86), H 46 | **3/row** easily! Small multiples: `24 × 24 mm` each |
| **UMAP / t-SNE (with bottom horizontal legend)** | `76 × 74` to `89 × 84` | **`54 × 54`** to **`64 × 60`** | `1.0 : 1` + 10 mm legend | W 56–64, H 58 | 2–3 legend cols underneath, never on right |
| **GSEA / Pathway Enrichment (Diverging / Lollipop)** | `68 × 48` to `88 × 54` | **`46 × 38`** to **`68 × 45`** | `1.2–1.6 : 1` | W 42 (39–55), H 37 | Opposite-embedded bars fit cleanly in `52–66 mm`! |
| **Marker DotPlot (`G` genes × `C` clusters)** | `95 × 52` to `140 × 65` | **Matrix-driven (`76–118 × 40–56`)** | `1.5–2.8 : 1` | W 74 (63–105), H 39 | Pair a `108 mm` DotPlot with a `66 mm` panel on 1 row! |
| **Square Correlation / Proximity Heatmap (`10×10`–`15×15`)** | `72 × 68` to `88 × 80` | **`52 × 48`** to **`68 × 56`** | `1.0–1.15 : 1` + cbar | W 58–68, H 48–56 | **NEVER drop into a 90 mm half-row!** Match `W ≈ H + labels + cbar` |
| **Wide Multi-Block Heatmap (`M` cols × `N` rows)** | `95 × 56` to `177 × 76` | **`82–177 × 42–68`** | `1.4–3.5 : 1` | W 81 (54–105), H 49 | Tall 15–25 gene heatmap: `38–48 × 52 mm`; full panel: `177 × 48 mm` |
| **Forest Plot (Cox HR + HR/p Table)** | `92 × 65` to `115 × 90` | **`62 × 46`** to **`88 × 62`** | `1.1–1.4 : 1` | W 68–88, H 50–70 | Compact table cols fit **`62–76 mm`** in a 3-panel row! |
| **Hero Real-Image Strip (`hero_pathology_strip` / `hero_mif_codex_panel` / `hero_radiology_mri_ct`)** | `120–177 × 65–88` | **`174–177 × 62–86`** | `2.0–2.8 : 1` (**Full-Width Hero Band!**) | **35–45% of plate height** | Multi-condition H&E/IHC/mIF overview + magnified ROI + channels, or Pre/Post clinical MRI/CT showcase |
| **2/3-Width Real Visual Hero (`pathology_he_ihc` / `mif_hero` / `radiology_mri_ct` / `gross_tumor_ivis`)** | `100–120 × 62–82` | **`114–120 × 56–78`** | `1.5–2.0 : 1` (**2/3 Row Hero!**) | Paired w/ `54–60 mm` quant col | High-impact representative H&E/IHC/mIF/MRI/excised tumors; never shrink `< 80 mm` wide! |
| **1/2-Width Single-FOV Histology / Organoid / Blot** | `85–95 × 54–64` | **`85–88 × 48–60`** | `1.3–1.7 : 1` | **1/2 Row** | Minimum crisp readable scale bar & cellular detail (`600 dpi` raster + vector scale bar/kDa) |
| **Compact Module Schematic (`mouse_timeline_schematic` / `cell_assay_schematic` / `spatial_workflow_schematic`)** | `89 × 34` to `120 × 38` | **`86 × 26`** (`177 × 22`) / **`62 × 32`** / **`74 × 36`** | `2.0–7.5 : 1` (compact strip) | Top strip (`12–18%` H) | *In vivo* dosing timeline, *in vitro* assay setup, or spatial distance-zone schematic |

---

## 3. Typography & Stroke Presets (Exact Real Print Units)

| Element | `cns_compact` **(Default)** | `cell_standard` | `arial_8pt` |
| :--- | :---: | :---: | :---: |
| Font family | `Arial` | `Arial` | `Arial` |
| Panel label (`a/A`) | **8 pt bold** (9 pt Cell) | **9 pt bold** | **10 pt bold** |
| Axis title / legend title / panel title | **7 pt** | **7.5 pt** | **8 pt** |
| Axis tick / category / legend item / stats | **6 pt** | **6.5–7 pt** | **7.5–8 pt** |
| Dense heatmap/dotplot gene names / risk table | **5–5.5 pt** | **5.5–6 pt** | **6 pt** |
| Axis spine & boxplot stroke width | **0.4 pt** | **0.45 pt** | **0.5 pt** |
| Tick length (`major.size`) | **2.0 pt** | **2.2 pt** | **2.5 pt** |
| Outer figure margin | **1.5–2.0 mm** | **2.0 mm** | **2.5 mm** |
| Legend swatch size | **2.2–2.5 mm** | **2.5 mm** | **3.0 mm** |

> **ggplot2 Unit Conversion Warning**:
> - `element_text(size = 6)` → **6 pt** directly.
> - `geom_text(size = 6 / ggplot2::.pt)` → **6 pt** (`ggplot2::.pt = 2.845`).
> - `element_line(linewidth = 0.4 / 2.13)` → **0.4 pt** (`linewidth = 0.19`! Default `0.5` is `1.07 pt` = 3× thicker than Nature!).

---

## 4. Six Anti-Crowding Mechanics (How CNS Fits 4 Panels in One Row)

1. **Ban right-side legends on 3–5 panel rows**: Move legend (a) directly onto clusters/lines, (b) inside an empty plot quadrant (`frameon=False`), (c) horizontally above/below in 2–4 columns, or (d) omit completely when a previous panel in the same figure defines the exact same color mapping.
2. **Use mini L-shaped corner axes on UMAP / t-SNE**: Replaces 4-sided box + numeric coordinates, recovering ~12 mm of width and height per panel.
3. **Strictly clean gridless white background (`show_grid = False` default)**: Remove top & right spines and **ALL background coordinate gridlines** (`axes.grid = False` / `theme_classic()` / `panel.grid = element_blank()`). Only keep (a) single crisp dashed reference/threshold lines (`y = 0`, `x = 0`, `HR = 1`, volcano cutoffs, tumor border `0 μm`) at `0.35–0.45 pt` gray, and (b) polar concentric rings on Radar charts. Never draw gray coordinate grids on Bar, Box, Violin, Raincloud, Lollipop, DotPlot, Swimmer, or Trajectory panels by default.
4. **Compact tick labels & strategic rotation**: Keep ≤5 numeric ticks per axis; rotate 3–5 word x-labels **45°** (`ha='right'`), dense gene names / >6 groups **90°**, or wrap 2-word labels onto 2 lines (`"Brain\nmetastases"`).
5. **Tight padding everywhere**: `axes.labelpad = 2.5 pt`, `xtick/ytick.major.pad = 2.0 pt`, `legend.handletextpad = 0.35`, `legend.columnspacing = 0.8`.
6. **Zero prose inside plots**: Put only concise labels, `n`, and exact `P`/`r`/`HR`. Move all interpretive descriptions to the caption.

---

## 5. Strict `1-Panel = 1-Unique-Letter` Indexing Law (`90.4%` CNS Standard)

Empirically audited across **`8,852` panel descriptions in `2,091` CNS Main Figures**: **`90.4%`** strictly assign **ONE unique panel letter (`a, b, c...` / `A, B, C...`) to ONE independent analytical plot**, while multi-chart bundling under a single letter occurs in only **`3.0%`**.

- **Hard Rule (Default)**: Every distinct analytical plot (`UMAP`, `boxplot`, `barplot`, `volcano`, `heatmap`, `KM`, `forest`, `dotplot`, `scatter`, `spatial map`) MUST receive its **own unique sequential top-left bold Arial letter** via `label_all_panels()` (Python) or `tag_panels_1to1()` (R).
- **Strictly Forbidden**:
  - NEVER let `Fig. 1a` cover a UMAP + proportion barplot (`a` = UMAP, `b` = barplot!).
  - NEVER let `Fig. 2b` cover 3 unrelated boxplots or 2 different statistical assays (`b, c, d` separately!).
  - NEVER bundle a representative microscopy photo + its statistical boxplot under one letter when space permits — **strongly prefer `a` (representative image) + `b` (cohort quantification)** so text references (`(Fig. 3a, b)`) and Illustrator assembly stay modular.
- **The ONLY 3 Narrow Allowed Exceptions**:
  1. **Overview + Magnified ROI Zoom / Split Fluorescence Channels** of the **exact same tissue FOV** (connected by a crisp ROI box or labeled `DAPI / CD8 / SPP1 / Merge`).
  2. **Identical-Assay Small-Multiple Strip** sharing identical axes, chart type, and a single shared colorbar/scale bar (e.g., 3 FeaturePlots on the same UMAP, or `Vehicle vs Treated` H&E/MRI images of identical scale).
  3. **Structurally Inseparable Composite Widget** (`KM + aligned Number-at-risk table`, `OncoPrint + top TMB + clinical tracks`, `plot_atlas_umap_composite` with major-lineage inset).

---

## 6. Visual Hero Zone Layouts for Real Imaging / Pathology / Radiology (`35–55%` Area Reservation)

Across `2,091` CNS Main Figures (`65.1%` of manuscripts; `42.4%` of *Cancer Cell* and `39.4%` of *Nature* Main Figures), real visual evidence (**MRI/CT/PET, H&E, IHC, mIF/CODEX/IMC, gross excised tumors/IVIS, organoids**) serves as the primary visual anchor ("seeing is believing") and routinely occupies **`35–55%` of the Main Figure canvas**.

Use one of these **3 CNS Hero Grid Blueprints** (`create_visual_hero_layout()` in Python / `compose_visual_hero_r()` in R):

1. **Blueprint A — Full-Width Top Hero Band (`40–48%` height) + Quantitative Rows Below** *(Best for multi-group mIF/CODEX, H&E overview + zooms, or longitudinal Pre/Post MRI/CT)*:
   - Row 1 (`180 × 75–90 mm`): **`a`** Full-width real visual showcase (e.g., Pre vs Post MRI + H&E + magnified boundary zoom, OR 3-group mIF + zoom).
   - Rows 2–3 (`180 × 115–130 mm`): **`b, c, d, e, f, g`** Crisp 1-letter-each statistical validations, spatial boundary gradients, and KM survival.
2. **Blueprint B — Asymmetric Left `2/3` Visual Hero + Right `1/3` Stacked Quant** *(Best for high-impact single-cohort tissue showcase paired immediately with its exact statistical proof)*:
   - Top block (`180 × 85–95 mm`): Left `118 × 90 mm` **`a`** (Large H&E/mIF/gross-tumor hero image) | Right `58 × 43 mm` **`b`** (Quantification 1) stacked over `58 × 43 mm` **`c`** (Quantification 2).
   - Bottom rows (`180 × 110 mm`): **`d, e, f, g`** Downstream mechanistic & clinical validation panels.
3. **Blueprint C — Twin Visual Anchor Plate** *(Best for *in vivo* therapy / clinical translation figures)*:
   - Row 1 (`180 × 64 mm`): **`a`** Gross excised tumors with ruler / IVIS bioluminescence (`115 × 64 mm`) + **`b`** Tumor growth curve (`60 × 64 mm`).
   - Row 2 (`180 × 68 mm`): **`c`** Representative IHC/mIF of Control vs Treated (`115 × 68 mm`) + **`d`** Quantification boxplot (`60 × 68 mm`).
   - Row 3 (`180 × 60 mm`): **`e, f, g`** Flow/immune infiltration + survival curves.

---

## 7. Anti-Sparse Plate Calibration, High-Substance Density & Anti-Half-Empty ED Rules

Crowded plates look unreadable, **but overly sparse plates (`> 76%` pure white or half-empty `4`-panel Extended Data plates) look thin and less substantial than real flagship CNS figures.** Balance BOTH bounds (full details in [journal-figure-standards.md](./journal-figure-standards.md)):

| Density / Layout Metric | Multi-Modal Main Fig Target | Pure Stat/Clinical Main Fig | Extended Data / Supp Fig *(Relaxed & Clean!)* | Automated Red Flag (`--audit-plate`) |
| :--- | :---: | :---: | :---: | :--- |
| **Pure-White Pixel Ratio (`RGB > 246`)** | **`52–72%`** | **`≤ 75%`** | **`≤ 86%` (clean & airy OK!)** | **`> 76%`** (Main) / **`> 88%`** (ED/Supp) |
| **Page Height Utilization (`H / H_max`)** | **`82–98%`** (`180–218 mm`) | **`82–98%`** | **`55–95%` (relaxed)** | **`< 72%`** (Main) / **`< 50%`** (ED/Supp) |
| **Panels per Extended Data / Supp Plate** | `8–10` (Main) | `8–10` (Main) | **`4–8` panels (clean)** | **`≤ 4` panels** + **`< 50%`** height (only if twin plates share one theme) |
| **Ink-to-Ink Vertical Row Gap** | **`2.2–3.8 mm`** *(Nature med `2.5–3.1`)* | **`2.2–3.8 mm`** | **`3.0–4.5 mm`** (clean) | **`≥ 5.5 mm`** (Main) / **`≥ 7.5 mm`** (ED/Supp) |
| **Intra-Row Horizontal Dead Space / Gutter** | **`2.0–3.5 mm`** gutter | **`2.0–3.5 mm`** gutter | **`2.5–5.0 mm`** gutter | **`≥ 12–14 mm`** dead horizontal gutter or side void |
| **Outer Page Margins (`T / B / L / R`)** | **`1.5–2.5 mm`** | **`1.5–2.5 mm`** | **`2.0–4.0 mm`** | **`> 5.5 mm`** (Main) / **`> 8.0 mm`** (ED/Supp) |
| **Visual / High-Density Anchor** | **≥ 1 real image Hero** | **≥ 1 rich matrix/OncoPrint/KM+Risk** | **NOT required (keep QC/scatter clean!)** | Main Fig only: `0` real visuals AND `0` complex matrices |

### Five Quick Fixes When a Main Plate Looks Too Empty (Without Fake Padding on Supp Figs!)
1. **Upgrade Bare Main Charts — Never Pad Small-`n` Scatters With Decorative Contours**: Always add **95% CI bands + aligned `Number at risk` table + `HR (95% CI)`** to every primary KM survival curve (`plot_km_survival`); never stretch a 3–4 bar chart across `≥ 58 mm`; in Main Figures, consolidate `≥ 3` repetitive correlations into a **clean correlation matrix, lollipop, or forest plot**. **On Supplementary / Extended Data scatter plots (`n < 300`), keep them crisp and unadorned (points + regression line ± CI) — NEVER add decorative 2D KDE contour lines just to reduce white space!**
2. **Promote Buried Real Visuals & Audit Unused Assets**: Check `100%` of extracted microscopy / MRI / H&E / spatial ROI files against assembled plates so zero real images are accidentally dropped or buried in ED while a Main Fig sits `80%` white.
3. **Pragmatic ED / Supp Consolidation (No Force-Stuffing)**: Keep clean `55–85%`-height Supplementary/ED plates relaxed and readable; only merge when `≥ 2` ultra-tiny (`≤ 3–4` panels, `< 50%` height) plates fragment the exact same validation story.
4. **Multi-Figure Biological Vector Schematics (Zero Text-Box Flowcharts & Zero LLM Image Generation!)**: Include compact `24–38 mm` experimental-design/dosing-timeline/spatial-workflow schematics across *in vivo*, *in vitro*, and spatial figures (`52–59%` of CNS papers have `≥ 2` schematics!), build all Study Designs & Working Models strictly via **programmatic editable vector SVG / R `grid` / Adobe Illustrator / BioRender** (**NEVER** plain code text-box flowcharts AND **NEVER** direct LLM/diffusion image generation!), and **cross-check 100% of numbers inside schematics against data panels** (zero value drift or icon-on-text overlap!).
5. **Zero Phantom Scale Bars & In-Figure Text Hygiene**: NEVER claim a `scale bar` in a legend unless physically drawn on the image (draw calibrated bar or report FOV); match journal UK/US spelling inside axes (`Standardised` vs `Standardized`); purge `audit`, `crosswalk`, `parsimonious`, `habitat`, `OOF`, `Quarantined`, `phase cliff`, `Adversarial`, typos (`Neutro` not `Nutri`), and pipeline cluster IDs (`c02_Fib_*`) from all plot titles and axes.
