# Physical Sizing, Aspect Ratios & Compact Multi-Panel Layout

Empirically calibrated from **846 main figures and 3,859 subpanel slots** across 167 high-IF papers + official *Nature*, *Cell Press*, and *Science* artwork guides. *(For full 6-journal format rules and the 9 Artwork/Density Laws, see [journal-figure-standards.md](./journal-figure-standards.md).)*

## 1. Journal Canvas Grids & Compact Plate Geometry Laws (v2.8)

| Journal Family | 1-Col | 1.5-Col | Full Width | Usable Height (`H_max`) | Panel Labels |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Nature Portfolio** (*Nature, Nat Med, Nat Cancer, Nat Commun...*) | 89 mm | 120–136 mm | **180 mm** (max 183) | 220–225 mm (max 247) | **8 pt bold** `a, b, c` (subjournals: 9 pt) |
| **Cell Press** (*Cell, Cancer Cell, Immunity, Cell Metab*) | 85 mm | 114 mm | **174 mm** | 215–220 mm (max 230) | **9 pt bold** `A, B, C` |
| **Science (AAAS)** (*Science, Sci Immunol, Sci Transl Med*) | 57 mm | 121 mm | **184 mm** | 218–220 mm | **10 pt bold** `A, B, C` |

> **Golden Conversion**: `inches = mm / 25.4`. Always pass exact `mm` at export so panels drop into Illustrator at **100% scale** with zero typography/stroke distortion.

### Dual-Mode Width & Compact Vertical Spacing Laws
Strictly separate standalone subpanels from multi-panel plates to eliminate airy side voids and vertical white canyons:
1. **Mode A — Standalone Single Panel (`mode = "standalone"`)**: Self-contained widths (`52–89 mm` standard statistical; `85–120 mm` matrices/forests/UMAP+legend) and `2.0 mm` outer margins.
2. **Mode B — Multi-Panel Plate (`mode = "plate"`)**:
   - **Strict Horizontal Row-Fill Budget**: Allocate 100% of `W_usable` (`177 mm` Nature / `171 mm` Cell / `181 mm` Science; `1.5 mm` outer margin, `col_gap_mm = 2.0–3.0 mm`, default `2.5 mm`):
     $$\sum_{i=1}^{k} w_i + (k - 1)\cdot \text{col\_gap\_mm} = W_{\text{usable}}$$
   - **Content-Proportional Asymmetric Weights**: NEVER drop a `45×45 mm` square heatmap or 2-group boxplot into a `90 mm` half-row! Size `aspect="equal"` plots to `slot_w ≈ row_h + labels + cbar` (`48–68 mm`) and give leftover width to wider companions via `compute_plate_row_widths()` / `compute_plate_row_widths_r()`.
   - **Compact Vertical Inter-Row Spacing (`2.2–3.8 mm` ink-to-ink; real *Nature* med `2.5–3.1 mm`)**:
     - Target **`2.5–3.2 mm`** on Main plates (warn `≥5.5 mm`) and **`3.0–4.5 mm`** on Supp/ED (warn `≥7.5 mm`).
     - **Kill Double-Padding**: (a) PDF assembly via `assemble_cns_plate(..., row_gap_mm=2.8, col_gap_mm=2.5, crop_pad_mm=0.4)` auto-crops each PDF to exact ink bbox; (b) Direct grids use `create_compact_plate_grid()` (Python) or `theme_cns(mode="plate")` (`margin(0.7, 1.0, 0.7, 1.0, "mm")`) + `compose_cns_plate_r()` (R); (c) Anchor bold `a, b, c` flush with row top ink (`dy = 0–1 mm`); (d) Group rotated-x-label panels on the same row.
- **Nature `177 mm` Usable Row Budgets** *(Cell `171 mm`: subtract ~1.5 mm/col)*: **1/row** `177`; **2/row (asymmetric preferred)** `116+58.5`, `106+68.5`, `122+52.5`, or `87.2×2`; **3/row** `57.3×3` or `74+52+46`; **4/row** `42.4×4` or `54+42+40+33.5`; **5/row** `33.4×5`.

---

## 2. Dual-Mode Subpanel Dimensions & Aspect Ratios (`n = 3,859` CNS Slots)

| Chart Type | **Standalone `W×H` (mm)** | **Plate `W×H` (mm)** | Plot Aspect (`W:H`) | CNS Plate Med (IQR) | Tight-Plate Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Boxplot / Bar (2 groups)** | `45×46`–`56×50` | **`28×38`–`38×42`** | `0.65–0.85:1` | W 37 (34–44), H 41 | `W ≈ 14 + 7×n_groups`; **4–5/row**, never `60–88 mm` |
| **Boxplot / Violin / Bar (3–5 groups)** | `56×48`–`68×52` | **`38×40`–`52×44`** | `0.9–1.15:1` | W 45 (42–57), H 43 | `+45°` x-tilt or 2-line wrap; **3–4/row** |
| **Stacked Bar (3–8 bars)** | `58×50`–`72×52` | **`40×44`–`56×45`** | `0.85–1.25:1` | W 45, H 57 | Horizontal 100% bar: `115–177 × 24–30 mm` |
| **Volcano / MA Plot** | `60×54`–`72×58` | **`44×42`–`56×48`** | `1.0–1.15:1` | W 54 (43–67), H 43 | Square plot box + compact top counts; **3–4/row** |
| **KM Survival (curve only)** | `64×48`–`78×52` | **`46×38`–`56×42`** | `1.25–1.4:1` | W 56 (45–85), H 39 | Legend upper-right; `HR/p` lower-left |
| **KM Survival + Risk Table** | `62×60`–`76×64` | **`42×48`–`56×52`** | `0.85–1.05:1` | W 44–56, H 50–55 | **3–4/row** across 180 mm |
| **Line / Tumor Growth / Time** | `66×48`–`82×52` | **`48×38`–`60×42`** | `1.35–1.5:1` | W 53 (50–72), H 42 | Direct endpoint labels or shared top legend |
| **Scatter / Correlation / ROC** | `58×56`–`70×64` | **`40×40`–`52×46`** | `1.0:1` (square) | W 54–71, H 43 | Tuck `ρ, p, n` in corner; **3–4/row** |
| **UMAP / t-SNE (direct-labeled)** | `64×62`–`82×76` | **`44×44`–`58×52`** | `1.0:1` | W 63 (52–86), H 46 | **3/row**; small multiples `24×24 mm` |
| **UMAP / t-SNE (bottom legend)** | `76×74`–`89×84` | **`54×54`–`64×60`** | `1.0:1` + 10 mm | W 56–64, H 58 | 2–3 legend cols below, never on right |
| **GSEA / Enrichment (Diverging/Lollipop)** | `68×48`–`88×54` | **`46×38`–`68×45`** | `1.2–1.6:1` | W 42 (39–55), H 37 | Opposite-embedded bars fit `52–66 mm` |
| **Marker DotPlot (`G×C`)** | `95×52`–`140×65` | **`76–118 × 40–56`** | `1.5–2.8:1` | W 74 (63–105), H 39 | Pair `108 mm` DotPlot with `66 mm` companion |
| **Square Corr/Proximity Heatmap** | `72×68`–`88×80` | **`52×48`–`68×56`** | `1.0–1.15:1` + cbar | W 58–68, H 48–56 | Match `W ≈ H + labels + cbar` (never `90 mm` half-row!) |
| **Wide Multi-Block Heatmap** | `95×56`–`177×76` | **`82–177 × 42–68`** | `1.4–3.5:1` | W 81 (54–105), H 49 | Tall 15–25 gene: `38–48 × 52`; full: `177×48` |
| **Forest Plot (Cox HR + Table)** | `92×65`–`115×90` | **`62×46`–`88×62`** | `1.1–1.4:1` | W 68–88, H 50–70 | Compact table cols fit `62–76 mm` in 3-panel row |
| **Hero Real-Image Strip** | `120–177 × 65–88` | **`174–177 × 62–86`** | `2.0–2.8:1` | **35–45% height** | Multi-group H&E/IHC/mIF+ROI or Pre/Post MRI/CT |
| **2/3-Width Real Visual Hero** | `100–120 × 62–82` | **`114–120 × 56–78`** | `1.5–2.0:1` | w/ `54–60 mm` quant | Representative H&E/mIF/MRI/tumors; never `<80 mm` |
| **1/2-Width Single-FOV Histology/Blot** | `85–95 × 54–64` | **`85–88 × 48–60`** | `1.3–1.7:1` | **1/2 Row** | 600-dpi raster + crisp vector scale bar/kDa |
| **Study Design / AI Pipeline BioRender Schematic** | `165×74`–`177×84` | **`165–177 × 64–84`** | `2.0–2.8:1` (full top band) | Full top row (`28–38%` H) | Auto ink-crop A4 BioRender PDF or reserve `add_schematic_placeholder()` |
| **Compact Module Schematic (`mouse_timeline` / `cell_assay` / `spatial_workflow`)** | `65×28`–`112×42` | **`76–90×28–44`** / **`62–72×28–34`** / **`76–112×36–42`** | `1.8–3.0:1` | Compact slot (`14–22%` H) | Cite panel letter in text first; reserve `1:1 mm` BioRender placeholder if pending |

---

## 3. Typography & Stroke Presets (Real Print Units)

| Element | `cns_compact` **(Default)** | `cell_standard` | `arial_8pt` |
| :--- | :---: | :---: | :---: |
| Font / Panel letter (`a/A`) | `Arial` / **8 pt bold** (9 pt Cell) | `Arial` / **9 pt bold** | `Arial` / **10 pt bold** |
| Axis / legend / panel title | **7 pt** | **7.5 pt** | **8 pt** |
| Tick / category / legend item / stats | **6 pt** | **6.5–7 pt** | **7.5–8 pt** |
| Dense heatmap/dotplot/risk-table floor | **5–5.5 pt** | **5.5–6 pt** | **6 pt** |
| Axis spine / tick length | **0.4 pt** / **2.0 pt** | **0.45 pt** / **2.2 pt** | **0.5 pt** / **2.5 pt** |
| Outer margin / legend swatch | **1.5–2.0 mm** / **2.2–2.5 mm** | **2.0 mm** / **2.5 mm** | **2.5 mm** / **3.0 mm** |

> **ggplot2 Units**: `element_text(size = 6)` = 6 pt; `geom_text(size = 6 / ggplot2::.pt)` = 6 pt (`.pt = 2.845`); `element_line(linewidth = 0.4 / 2.13)` = 0.4 pt (`0.19` — default `0.5` is `1.07 pt`!).

---

## 4. Six Anti-Crowding Mechanics
1. **Ban right-side legends on 3–5 panel rows**: Put labels directly on clusters/lines, inside an empty quadrant (`frameon=False`), horizontally above/below (2–4 cols), or omit shared legends.
2. **Mini L-shaped UMAP corner axes**: Saves ~12 mm width & height per panel.
3. **Pure-white gridless L-axis (`show_grid = False`)**: Remove top/right spines and all coordinate meshes; keep only single crisp dashed reference lines (`0`, `HR=1`, RECIST, `0 μm` at `0.35–0.45 pt`) and polar rings on Radar charts.
4. **Compact ticks & smart tilt**: ≤5 numeric ticks/axis; `+45°` (3–5 words), `+90°` (dense genes/>6 cats), or 2-line `\n` wrap.
5. **Tight padding**: `axes.labelpad = 2.5 pt`, `tick.major.pad = 2.0 pt`, `legend.handletextpad = 0.35`, `columnspacing = 0.8`.
6. **Essential text only**: Short labels, `n`, and exact `p/r/HR`; zero explanatory prose inside plots.

---

## 5. Strict `1-Panel = 1-Unique-Letter` Law (`90.4%` CNS Standard)
Every independent analytical chart MUST get its own unique sequential bold Arial letter (`label_all_panels()` / `tag_panels_1to1()`). NEVER bundle two distinct charts under `Fig. 1a` (e.g., UMAP + barplot → `a, b`; real image + quantification → `a, b`). **Only 3 narrow exceptions**: (1) overview + magnified ROI zoom / split fluorescence channels (`DAPI/CD8/Merge`) of the exact same FOV; (2) identical-assay small-multiple strip sharing axes & single colorbar/scale bar; (3) inseparable composite widgets (`KM + risk table`, `OncoPrint`, `plot_atlas_umap_composite`).

---

## 6. Visual Hero Zone Blueprints (`35–55%` Area; `create_visual_hero_layout()` / `compose_visual_hero_r()`)
1. **Blueprint A — Full-Width Top Hero Band (`40–48%` H)**: Row 1 `180 × 75–90 mm` (`a` multi-group mIF/H&E+zoom or Pre/Post MRI) + Rows 2–3 `180 × 115–130 mm` (`b–g` stats/survival).
2. **Blueprint B — Asymmetric Left `2/3` Hero + Right `1/3` Stacked Quant**: Top `180 × 85–95 mm` (Left `118×90` `a` hero | Right `58×43` `b` over `c`) + bottom rows `d–g`.
3. **Blueprint C — Twin Visual Anchor Plate (*In Vivo* / Clinical)**: Row 1 gross tumors/IVIS (`115×64` `a`) + growth curve (`60×64` `b`); Row 2 IHC/mIF (`115×68` `c`) + boxplot (`60×68` `d`); Row 3 immune/survival (`e–g`).

---

## 7. `--audit-plate` Quantitative Density & Spacing Benchmarks
*(Full 9-Law editorial rationale, honest chart density, schematic rules & text hygiene: [journal-figure-standards.md](./journal-figure-standards.md) Part 2.)*

| Metric | Multi-Modal Main | Stat/Clinical Main | Supp / ED *(Relaxed)* | `--audit-plate` Red Flag |
| :--- | :---: | :---: | :---: | :--- |
| **Pure-White Pixels (`RGB>246`)** | **`52–72%`** | **`≤75%`** | **`≤86%`** | **`>76%`** (Main) / **`>88%`** (Supp) |
| **Page Height (`H / H_max`)** | **`82–98%`** | **`82–98%`** | **`55–95%`** | **`<72%`** (Main) / **`<50%`** (Supp) |
| **Ink-to-Ink Vertical Row Gap** | **`2.2–3.8 mm`** | **`2.2–3.8 mm`** | **`3.0–4.5 mm`** | **`≥5.5 mm`** (Main) / **`≥7.5 mm`** (Supp) |
| **Horizontal Column Gutter** | **`2.0–3.5 mm`** | **`2.0–3.5 mm`** | **`2.5–5.0 mm`** | **`≥12–14 mm`** dead gutter / side void |
| **Outer Page Margins** | **`1.5–2.5 mm`** | **`1.5–2.5 mm`** | **`2.0–4.0 mm`** | **`>5.5 mm`** (Main) / **`>8.0 mm`** (Supp) |
| **Visual / Composite Anchor** | ≥1 real image Hero | ≥1 rich matrix/KM+Risk | Not required (clean!) | Main only: `0` visuals AND `0` matrices |
