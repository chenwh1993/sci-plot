# Cross-Journal Artwork Format & Anti-Sparse Visual-Density Standards (`sci-plot`)

> Two guarantees in one reference: (1) Exact 6-journal artwork/canvas/spelling matrix; (2) The **9 Plate Density, Schematic, Scale-Bar & Zero-LLM Integrity Laws**. *(Exact mm subpanel dimensions, row-fill math, and `--audit-plate` numerical thresholds: [sizing-and-aspect-ratios.md](./sizing-and-aspect-ratios.md).)*

---

## Part 1 — Cross-Journal Artwork, Canvas, Typography & Figure-Architecture Matrix

| Artwork / Layout Standard | **Nature** *(Flagship)* | **NCB / Nat Cancer / Nat Immunol** | **Nature Medicine** | **Cell / Cancer Cell / Immunity** | **Science / STM / Sci Adv** | **Cancer Discov / JCI / CCR** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Full-Page / 1-Col / 1.5-Col** | **180** / 89 / 120 mm | **180** / 89 / 120 mm | **180** / 89 / 120 mm | **174** / 85 / 114 mm | **184** / 57 / 121 mm | **178** / 85 / 118 mm |
| **Usable Plate Height (`H_max`)** | **220 mm** (full 247) | **220 mm** | **215 mm** | **215 mm** (full 230) | **218 mm** (full 235) | **210 mm** |
| **Main Figs / Panels per Main** | **5** (`4–5`, cap 6) / **8** | **7** (`6–7`) / **8–10** | **5** (`4–6`) / **6** | **7** (hard cap) / **9–10** | **6** (*STM* 6–7) / **9–10** | **6–7** (*CCR* 5) / **8–9** (*CCR* 5–7) |
| **ED / Supp Architecture** | **8–10 ED** (6–8 panels) + ~3 Supp | **8–10 ED** (6–8 panels, 170–215 mm) | **7–10 ED** (5–6 panels) + Supp | **Strict 1:1 `Fig. S1–S7`** (7–8 panels) | **Supp PDF** (9–14 figs, 5–6 panels) | **8–11 Supp** (4–6 panels) |
| **Panel Letter Style & Size** | **`a, b, c`** (`8 pt` bold) | **`a, b, c`** (`8–9 pt` bold) | **`a, b, c`** (`8 pt` bold) | **`A, B, C`** (`9 pt` bold) | **`A, B, C`** (`10 pt` bold) | **`A, B, C`** (`9 pt` bold) |
| **Typography Preset** | `cns_compact` (`6–7 pt`, flr 5) | `cns_compact` (`6–7 pt`, flr 5) | `cns_compact` (`6–7 pt`) | `cell_standard` (`6.5–7.5 pt`, flr 5.5) | `cns_compact` (`6–7 pt`) | `cell_standard` (`6.5–7.5 pt`) |
| **In-Plot Spelling** | **UK** (`Tumour`, `Haematoxylin`) | **UK** (*NCB* strict UK) | **US** (`Tumor`) | **US** (`Tumor`, `Hematoxylin`) | **US** (`Tumor`) | **US** (`Tumor`) |
| **Color / DPI / Deliverables** | RGB, ≥300–600 dpi, Scale bar + **Source Data** | RGB, ≥300–600 dpi, Scale bar + **Source Data** | RGB, ≥300–600 dpi, Scale bar + **Source Data** | RGB, ≥300–600 dpi, Scale bar + **Graphical Abstract** | RGB, ≥300–600 dpi, Scale bar + **Data File S1** (*STM*) | RGB/CMYK, ≥300–600 dpi, Scale bar |

---

## Part 2 — The Nine Artwork, Anti-Sparse Density & Integrity Laws

1. **Dual-Tier Density Targets (Strict Main, Relaxed Supp — Exact Thresholds in [sizing-and-aspect-ratios.md](./sizing-and-aspect-ratios.md) §7)**:
   - **Main Figures**: Target `52–72%` white (`≤75%` stat Main; flag `>76%`), height `≥72–82%`, and **≥1 high-density visual anchor** (either a `35–55%`-area real imaging Hero OR a rich multi-track OncoPrint, clustered heatmap, spatial map, grouped dotplot, multi-cluster volcano, or vector working model). Never assemble a Main Figure exclusively from 8–10 bare scatter/bar/2-line KM panels!
   - **Extended Data / Supp Figures**: Clarity beats pixel density (`≤86–88%` white and `≥50%` height are completely fine; **never artificially pad Supp plates**!).
2. **Zero Dropped or Buried Real Visual Assets**: Cross-check **100% of available real imaging files** (MRI, H&E, IHC, mIF/CODEX, spatial ROIs, mouse IF, WB, gross photos) against assembled plates — `0` orphaned files on disk, and promote flagship tissue proof out of ED if its Main Figure sits `>76%` white with bare statistics.
3. **Honest Information Density per Chart (Ban Decorative KDE Padding!)**:
   - **Primary KM (`plot_km_survival`)**: ALWAYS include **95% CI ribbons + aligned `Number at risk` table + Cox `HR (95% CI)` + two-sided log-rank `p`**.
   - **Scatter Plots (`n < 300`)**: Keep **clean and unadorned** (points + linear/LOESS fit ± optional CI + `ρ, p`) — **NEVER slap decorative 2D KDE contour lines onto `n < 300` scatter plots to fill whitespace!** Reserve 2D KDE contours strictly for massive overplotted single-cell/spot clouds (`n ≥ 300–500+`). In Main Figures, replace `≥3` repetitive tiny scatters with a clean correlation matrix, lollipop, or forest plot.
   - **Bars & Forests**: Compress 3–4 bar panels to `38–44 mm` (never stretched `≥58 mm`); populate Forest plots with `≥6–8` informative rows or paired unadjusted/adjusted markers + aligned `HR/OR (95% CI)` and `p` columns.
4. **Pragmatic Supp/ED Consolidation**: Keep clean `55–85%`-height Supp plates spacious; consolidate ONLY when `≥2` ultra-sparse (`≤3–4` panels, `<50%` height) siblings split the exact same validation theme.
5. **Compact Plate Geometry & Editable Vector Schematics**:
   - Enforce `2.2–3.8 mm` ink-to-ink vertical row spacing + exact `100%` horizontal row-fill weights via `assemble_cns_plate()`, `create_compact_plate_grid()`, or `theme_cns(mode="plate") + compose_cns_plate_r()` (details in [sizing-and-aspect-ratios.md](./sizing-and-aspect-ratios.md) §1).
   - **BioRender-First Schematic Placeholder Protocol (Ban Plain Code Text-Box Flowcharts & Ban LLM/Diffusion Images)**: Plain rounded rectangles + arrows look like software slides, while LLM/diffusion bitmaps violate integrity and garble text! When designing Main Figures: (a) if the user supplies BioRender/Illustrator `.pdf`/`.ai` schematics (even on A4 canvases), tight-crop to exact ink bbox in `assemble_cns_plate()`; (b) if BioRender art is pending, **reserve an exact `1:1 mm` dashed placeholder box** via `add_schematic_placeholder()` (Python) / `plot_schematic_placeholder_r()` (R) labeled with exact `W × H mm` + drawing brief so panel letters and manuscript text citations stay 100% locked for direct drag-and-drop in Illustrator!
6. **In-Figure Anti-AI, Spelling & Terminology Hygiene**: Purge internal pipeline/cluster codes (`c02_Fib_*`, `PipeV2`, `OOF`, `Quarantined Val`), AI/tech-blog jargon (`audit, crosswalk, parsimonious, habitat, phase cliff, Adversarial, triage cascade`), clipped period-abbreviations (`Epi., Str., Vasc., Tum., Val.`), spelling drifts (`Standardised` UK vs `Standardized` US), and typos (`Neutro` not `Nutri`) from all plot titles, axes, and legends.
7. **Multi-Figure Biological Vector Schematics (`52–59%` of CNS Papers Include `≥2` Schematics/Paper)**: Beyond `Fig. 1a` (`88×46 mm`, `58–62%`) and final `Working Model` (`176×42–48 mm`, `24–44%`), add compact `22–38 mm` vector strips where helpful: `spatial_workflow_schematic` (`76×38 mm`, `21–37%`), `cell_assay_schematic` (`64×34 mm`, `20–36%`), and `mouse_timeline_schematic` (`88×28` or `176×24 mm`, `26–45%`).
8. **Zero Phantom Scale Bars & 100% Schematic/Axis ↔ Legend Cross-Check**: Never claim a `scale bar` in a legend unless physically drawn on the image (stamp via `add_spatial_scalebar()` from true DICOM/OME-TIFF pixel spacing, or report exact FOV dimensions). Audit every rendered panel against legends/text for **100% agreement** on metric type, exact `n`, and all schematic numbers/genes/icons (zero overlap or value drift).
9. **Zero-LLM-Image-Generation & R-First Programmatic Reproducibility**:
   - **NEVER** call `image-generator`, Imagen, DALL·E, Midjourney, Flux, GPT-Image, or Stable Diffusion for data charts, plate assemblies, real images, or schematics.
   - **Default to R** (`scripts/sci_plot_r.R`) whenever R is available or data fits R (`.rds/.csv/.tsv`, Seurat/SCE, survival/heatmaps/plate assembly); use **Python** (`scripts/sci_plot_py.py`) only when requested, R is unavailable, or data is natively Python-centric (`.h5ad`/`SpatialData`/`.npy`/`.pt`/WSI).
   - Run `python scripts/sci_plot_py.py --audit-plate <plate_or_dir> --journal <target>` (read-only QA on R or Python PDFs) to verify whitespace, height, row gaps, horizontal voids, jargon/clipped-abbr/spelling leaks, and orphaned visuals.
