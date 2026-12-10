---
name: sci-plot
description: >-
  Generate publication-grade scientific figures (Nature, Cell, Science, Nature Medicine,
  Cancer Cell standard) programmatically — prioritizing R (ggplot2/ggrastr/ComplexHeatmap/patchwork)
  when available or data-native, with Python (matplotlib/seaborn/scanpy) for Python-native data
  (.h5ad/SpatialData/PyTorch/WSI) or when R is unavailable. Strictly prohibits direct LLM/diffusion
  image generation for ANY plot, plate assembly, experimental image, or schematic. Use whenever
  plotting biological, biomedical, clinical, single-cell, spatial, omics, or statistical data;
  choosing chart types or palettes; or exporting Adobe Illustrator-ready 1:1 mm vector/hybrid PDF/SVG.
---

# Scientific Publication Plotting (`sci-plot`)

Distilled empirically from **5,000+ high-IF research articles** (167 Tier-1 CNS vector/color/typography audits + 4,968 post-2020 tumor multi-omics papers / 141,092 subpanels + 504 axis tilt measurements across 294 PDFs), 172 chart recipes, and official *Nature / Cell Press / Science* artwork specs.

---

## Core Non-Negotiable Rules (SSOT Router — Read Linked Reference Before Executing)

0. **ZERO-LLM-IMAGE-GENERATION & R-FIRST ROUTING (ZERO EXCEPTIONS)** *(details: [journal-figure-standards.md](./references/journal-figure-standards.md) Law 9)*:
   - **Strict Zero-LLM Ban**: NEVER invoke `image-generator`, Imagen, DALL·E, Midjourney, Flux, Stable Diffusion, or GPT-Image to generate, redraw, enhance, or stitch **data charts**, **multi-panel plates**, **real images** (MRI/H&E/IHC/mIF/WB/gross), OR **biological schematics / timelines / working models**!
     - *Data charts & plate assembly*: 100% programmatic vector/hybrid code (**R `patchwork`/`cowplot`/`grid`** or **Python `GridSpec`/`PyMuPDF`**) or Adobe Illustrator.
     - *Real imaging*: Embed ONLY authentic raw user images (`cowplot::draw_image()` / `plot_real_image_panel()`), or reserve a 1:1 mm drop-in box (`plot_visual_placeholder_r()` / `add_visual_placeholder_frame()`).
     - *Schematics / timelines / working models (BioRender-First Placeholder Protocol)*: **NEVER** draw crude code box-and-arrow flowcharts OR invoke LLM/diffusion image generators! If the user supplies BioRender / Illustrator `.pdf`/`.ai`/`.svg` art (even on an A4 page), tight-crop to exact ink bbox via `assemble_cns_plate()`; if not yet supplied, **reserve an exact `1:1 mm` dashed BioRender placeholder slot** (`add_schematic_placeholder()` in Python / `plot_schematic_placeholder_r()` in R) showing exact target `W × H mm` + 1-line element brief so panel letters and manuscript citations stay 100% locked for direct drop-in!
   - **R-First Default**: Use **R** ([scripts/sci_plot_r.R](./scripts/sci_plot_r.R): `ggplot2`/`ComplexHeatmap`/`patchwork`/`ggrastr`/`Seurat`/`survminer`) whenever R + packages are available OR raw data fits R (`.rds/.RData/.qs`, Seurat/SCE, tabular `.csv/.tsv/.xlsx`, survival/clinical/heatmaps/plate composition). Use **Python** ([scripts/sci_plot_py.py](./scripts/sci_plot_py.py)) ONLY when requested, R is unavailable, or raw input is natively Python-centric (`.h5ad`/`SpatialData`/`Scanpy`/`Squidpy`/`COMMOT`/`.npy`/`.pt`/WSI). Always run `python scripts/sci_plot_py.py --verify` / `--audit-plate` as read-only post-export QA on either R or Python PDFs.

1. **1:1 Print Scale, Dual-Mode Widths & Compact Plate Spacing** *(SSOT: [sizing-and-aspect-ratios.md](./references/sizing-and-aspect-ratios.md) §1–§2)*:
   - Never plot on default `7×7 in` canvases expecting to shrink in AI. Separate **Mode A (`mode="standalone"`)** (`52–89 mm` standard; `85–120 mm` matrices/forests; `2.0 mm` outer margins) from **Mode B (`mode="plate"`)** (`W_usable = 177 mm` Nature / `171 mm` Cell / `181 mm` Science; `col_gap_mm = 2.0–3.0 mm`; `Σ w_i + (k−1)·col_gap_mm = W_usable`).
   - Allocate **content-proportional asymmetric row widths** (`compute_plate_row_widths()` / `compute_plate_row_widths_r()`) — e.g., 2-group boxplots `28–40 mm`, square heatmaps/UMAPs `row_h + labels + cbar` (`48–68 mm`, never inside a `90 mm` half-row!).
   - **Compact Vertical Inter-Row Spacing**: Target **`2.2–3.8 mm`** ink-to-ink on Main plates (flag `≥5.5 mm`; Supp `<7.5 mm`) via `theme_cns(mode="plate")` + `compose_cns_plate_r()` (R) or `create_compact_plate_grid()` / `assemble_cns_plate(..., row_gap_mm=2.8, col_gap_mm=2.5, crop_pad_mm=0.4)` (Python), with flush top-left inline panel letters.

2. **Arial Typography (`cns_compact` Default), Stat Symbols & Single-Line AI Text** *(details: [sizing-and-aspect-ratios.md](./references/sizing-and-aspect-ratios.md) §3 & [hybrid-vector-raster-ai.md](./references/hybrid-vector-raster-ai.md))*:
   - **Locked Default (`cns_compact`)**: **Arial** (fallback Helvetica); Panel letter **`8 pt bold`** (`a, b` Nature; `9 pt A, B` Cell; `10 pt` Science); Axis/panel/legend titles **`7 pt`**; Ticks/categories/items/stats **`6 pt`**; Dense matrix/risk-table floor **`5–5.5 pt`**; Spines **`0.4 pt`**; Ticks **`2.0 pt`**.
   - **Stat Symbols & Spacing** (`fmt_p/fmt_q/fmt_corr/fmt_n/fmt_greek/fmt_log2fc/fmt_neglog10p`): Lowercase italic *p, q, r, n, t, z, ρ, α, β, γ, δ, μ, σ, χ*² (uppercase italic *R*²; human genes italic ALL-CAPS *SPP1*; mouse italic Title-case *Spp1*; proteins upright; Latin italic *in vivo*). Single space around operators (`*p* = 0.004`, `*ρ* = 0.68`, `2.3 ± 0.4`, `50 μm`); zero space before `%` or inside `()`.
   - **Single-Line Live AI Text**: Python `save_ai_figure(..., save_svg=True, coalesce_text=True)` (`coalesce_pdf_text_runs()` + `coalesce_svg_text_runs()`); R `svglite(..., fix_text_size=FALSE)` or `cairo_pdf` + `--fix-pdf` (NEVER `showtext`!). Ship [scripts/MergeSciPlotText.jsx](./scripts/MergeSciPlotText.jsx) (`File -> Scripts -> MergeSciPlotText`) for 1-click native Illustrator merging of PDF `Ts` subscripts / multi-style spans.

3. **Hybrid Vector + 600-dpi Raster Layering** *(SSOT: [hybrid-vector-raster-ai.md](./references/hybrid-vector-raster-ai.md))*:
   - Auto-rasterize dense data layers at **600 dpi** while keeping axes, ticks, legends, leaders, and Arial text 100% vector: scatter/UMAP/spatial/volcano **> 2,000 pts** (`rasterized=True` / `ggrastr::rasterise(..., dpi=600)`); heatmaps **> 2,500 cells** (`rasterized=True` / `ComplexHeatmap use_raster=TRUE, raster_quality=5`); sparse plots → pure vector.
   - Python: `pdf.fonttype=42`, `ps.fonttype=42`, `svg.fonttype='none'`. R: `cairo_pdf` / `svglite` (no `showtext`).

4. **Compactness First & Zemin-Zhang Cloudy UMAP Standard** *(details: [single-cell-and-repertoire.md](./references/single-cell-and-repertoire.md))*:
   - Ban right-side legends on 3–5 panel rows (use on-plot labels, empty-quadrant boxless legend, bottom horizontal multi-col, or shared palette omission). Minimal essential text only inside canvas (zero prose/conclusions).
   - **UMAP / t-SNE**: Physical-mm equal-length corner L-axes (`arrow_mm = 8.0` via `add_umap_corner_axes()` / `add_umap_corner_axes_r()`); density-calibrated dot size (`≥150k`: R `0.06`/Py `0.14`; `50–150k`: `0.16`/`0.45`; `15–50k`: `0.32`/`0.95`; `<15k`: `0.55`/`1.8`). Use `plot_cloudy_umap(..., label_style="colored")` for `K ≤ 12`, and `plot_atlas_umap_composite()` (600-dpi UMAP + circular lineage inset + tight bottom vector legend) for `K ≥ 15`.

5. **Locked Default CNS Color System** *(SSOT: [color-architecture.md](./references/color-architecture.md))*:
   - Auto-activated `CNS_DEFAULT` (`#3B6EA5`, `#C84B4B`, `#2A9D8F`, `#E08E45`, `#7A5195`, `#6BAED6`, `#D6729B`, `#7DB977`, `#E2C062`, `#8C6239`); diverging `rdbu_soft` (`#2166AC → #F7F7F7 → #B2182B`); sequential `gray_crimson` (`#EFEFEF → #FB6A4A → #67000D`, or `gray_indigo`/`white_charcoal`); neutral `#D9D9D9` / `#595959`. Restrain chromatic ink (`~5–10%` area) and lock shared entities in project `palette.json`.

6. **Concise Labels, Zero Clipped-Abbreviations, Smart Tilt, Gridless Canvas & Dual-Track Craft**:
   - **Labels & Zero Clipped Abbreviations** *(SSOT: [axis-labels-and-annotations.md](./references/axis-labels-and-annotations.md))*: **1–3 words (≤22 chars)**, Sentence case, units in `()`, ZERO `snake_case`, omit self-explanatory x-titles, **STRICTLY FORBID clipped period-abbreviations** (`Epi., Malig., Fib., Str., Vasc., Tum., Disc., Val., Resp., Inhib.` — allow only dot-free acronyms `DC/NK/Treg/CAF/IHC/MRI/OS/PFS/HR/OR/AUC` & `vs/s.d./s.e.m.`).
   - **Smart X-Tilt** (`smart_rotate_xticklabels` / `smart_x_labels`, `R = max_w / pitch`): `R < 1.15` → `0°`; `1.15–3.80` → **`+45°`** (`ha="right", va="top", rotation_mode="anchor"`; NEVER `-45°`!); `≥3.80` → **`+90°`** bottom-to-top; `>22 chars` → horizontal flip (`barh`).
   - **Clean Gridless White Background**: Pure-white L-axis (`axes.grid=False` / `theme_classic()` / `show_grid=False`) with crisp dashed reference lines only (`x=0`, `HR=1`, RECIST, `0 μm`).
   - **Dual-Track Craft & Spatial/Micro-Specs**: Combine Track A (`plot_enhanced_bar`, hollow boxes) with Track B upgrades ([chart-selector.md](./references/chart-selector.md), [single-cell-and-repertoire.md](./references/single-cell-and-repertoire.md), [clinical-and-oncology-charts.md](./references/clinical-and-oncology-charts.md), [micro-aesthetics.md](./references/micro-aesthetics.md)) and spatial/imaging composites (`plot_image_roi_zoom`, `plot_multiplex_channels_merge`, `plot_spatial_signal_grid`, `plot_spatial_streamline`, `plot_spatial_bivariate_map`, `plot_spatial_delaunay_contacts`, `plot_spatial_ripley_curve`, `plot_spatial_niche_network`, `plot_spatial_3d_stack` — see [spatial-omics-visualization.md](./references/spatial-omics-visualization.md)).

7. **Rigorous Statistical Testing & Anti-Pseudoreplication** *(SSOT: [statistical-tests.md](./references/statistical-tests.md))*:
   - Use `auto_stat_test()` / `auto_corr_test()`: always **two-sided**, match paired vs unpaired, **never test raw single-cell counts (`n = 50,000`) for patient-level claims** (use patient pseudobulk/LMM!). Report exact test, sidedness, pairing, FDR adjustment, and biological `n`.

8. **Strict `1-Panel = 1-Unique-Letter` Law (`90.4%` CNS Standard)** *(SSOT: [sizing-and-aspect-ratios.md](./references/sizing-and-aspect-ratios.md) §5)*:
   - Assign **1 unique letter (`a, b, c` / `A, B, C`) per independent chart** (`label_all_panels()` / `tag_panels_1to1()`). NEVER bundle unrelated charts under one letter (even Real Image `a` + Quantification `b` take adjacent letters). Only 3 narrow exceptions: overview+ROI/split-channels of same FOV, identical-assay small-multiple strip sharing one scale, or inseparable widgets (`KM+risk table`, `OncoPrint`, `plot_atlas_umap_composite`).

9. **Real Visual Evidence ("Seeing is Believing") Hero Reservation (`35–55%` Area)** *(SSOT: [sizing-and-aspect-ratios.md](./references/sizing-and-aspect-ratios.md) §6)*:
   - Never shrink MRI/CT, H&E, IHC, mIF/CODEX, or gross photos into `40×35 mm` stamps! Reserve a **Full-Width Hero Band (`174–180 × 62–90 mm`)** or **`2/3`-Width Hero Block (`114–122 × 56–90 mm`)** via `create_visual_hero_layout()` / `compose_visual_hero_r()`, embedding lossless images (`plot_real_image_panel`, `plot_image_roi_zoom`, `plot_multiplex_channels_merge`, `plot_spatial_signal_grid`) or 1:1 mm Illustrator drop-in frames.

10. **Cross-Journal Purity, Anti-Sparse Density & Text Hygiene** *(SSOT: [journal-figure-standards.md](./references/journal-figure-standards.md))*:
    - Match journal width, letter case, and UK/US spelling (`Nature 180 mm` lowercase/UK vs `Cell 174 mm` uppercase/US vs `Science 184 mm` 10 pt uppercase/US).
    - **Dual-Tier Density**: Main plates `52–72%` white (`≤75%` stat Main; flag `>76%`), height `≥72–82%`, `2.2–3.8 mm` row gaps (`≥5.5 mm` warn), ≥1 real visual or high-density composite, primary KM with 95% CI + risk table + HR. Supp/ED plates relaxed & clean (`≤86–88%` white, `≥50%` height, `<7.5 mm` row gaps; **NEVER decorative 2D KDE contours on `n < 300` scatters!**).
    - Include compact `22–38 mm` biological vector schematics across multi-figure experimental/spatial workflows (`52–59%` of CNS papers have `≥2`), audit 100% of real visual files (`0` orphans), verify physically drawn scale bars + 100% schematic↔data numeric match, and purge AI/notebook jargon, clipped abbreviations, spelling drift, and typos.

---

## Standard 5-Step Execution Workflow

1. **Profile Data & Propose Dual-Track Options**: Inspect biological `n`, groups `K`, pairing, sign, and max label length; consult [chart-selector.md](./references/chart-selector.md). Unless user names a specific chart, briefly propose **Option A (Track A Polished Conventional)** + **Option B/C (Track B High-Craft CNS)** and wait for selection.
2. **Plan 1:1 mm Dimensions & Overflow Guard**: Read [sizing-and-aspect-ratios.md](./references/sizing-and-aspect-ratios.md). Lock journal canvas, `standalone` vs `plate` widths, `1-Panel = 1-Letter`, `35–55%` Visual Hero zone (if imaging present), and `cns_compact` preset. Never shrink text `< 5 pt` to cure overflow — consolidate via Track-B helpers or rebalance to Supp/ED via `sci-paper-writing` (`audit_manuscript.py plan-figures --rebalance`).
3. **Lock Global Colors**: Read [color-architecture.md](./references/color-architecture.md); reuse workspace `palette.json` hexes and keep categorical, diverging, and sequential scales orthogonal.
4. **Render Programmatically (R-First; Zero LLM Image Generation)**: Source [scripts/sci_plot_r.R](./scripts/sci_plot_r.R) by default (or import [scripts/sci_plot_py.py](./scripts/sci_plot_py.py) when Python-native/requested/R unavailable). Check [hybrid-vector-raster-ai.md](./references/hybrid-vector-raster-ai.md) for edge cases.
5. **Mandatory Programmatic & Visual QA**:
   - Export editable `.pdf` (+ optional `.svg`) and `200–300 dpi` `.png` preview inside the project workspace.
   - Run `verify_ai_pdf("fig.pdf")` — verify exact `width_mm × height_mm`, live `Arial`/`Helvetica` spans, `ai_single_line_text_pass == True`, 600-dpi raster ONLY on dense layers, and file size `< 2 MB`.
   - For assembled plates, run `python scripts/sci_plot_py.py --audit-plate <plate_or_dir> --journal <target>` (optional `--assets-dir <img_dir>`) to check whitespace, height, row gaps, horizontal voids, jargon/clipped-abbr/spelling leaks, and orphaned visuals.
   - Inspect rendered `.png` with `read_file` to verify zero overlap, crisp ticks, and balanced layout before delivery.
