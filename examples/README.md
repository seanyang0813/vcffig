# `vcffig` Publication Figure Examples

Every figure below was generated directly from standard `.vcf.bgz` + `.tbi` files in [`../web/public/samples/`](../web/public/samples/) using `vcf-fig render` (`@vcffig/svg-core`). Each SVG has explicit `mm` dimensions, 5 flat Illustrator/Inkscape `<g id="layer-*">` layers (`layer-axes`, `layer-exons`, `layer-variants`, `layer-labels`, `layer-legend`), **zero `<clipPath>` wrappers**, editable `Arial, Helvetica, sans-serif` `<text>` nodes, Okabe-Ito colorblind-safe colors, and `warnings: []` in its `RenderReport`.

---

## 1. BRCA1 Pathogenic Density (Nature 1-Column · `89mm` · Compressed Introns)

![BRCA1 Pathogenic Variants](./01_brca1_clinvar_density_89mm.png)

- **SVG:** [`01_brca1_clinvar_density_89mm.svg`](./01_brca1_clinvar_density_89mm.svg)
- **RenderReport:** `4,136 / 15,409` pure Pathogenic (`3,633`) + Likely Pathogenic (`503`) variants plotted (`0` VUS) · `0` warnings
- **Highlights:** Labeled giant exon, 55 bp NMD-escape band + legend swatch, clean compressed-intron density bars.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/clinvar_brca1_grch37.vcf.bgz \
  --gene BRCA1 --assembly GRCh37 --consequences pathogenic,likely_pathogenic \
  --mode density --intron-scale compressed --width 89mm \
  --title "BRCA1 Pathogenic Variants (ClinVar GRCh37)" \
  --out examples/01_brca1_clinvar_density_89mm.svg \
  --preview examples/01_brca1_clinvar_density_89mm.png \
  --report json
```

---

## 2. TP53 Exons 7–8 Pathogenic Hotspots (1.5-Column · `136mm` · Recurrence Lollipop)

![TP53 Exons 7-8 Pathogenic Hotspots](./02_tp53_clinvar_hotspots_136mm.png)

- **SVG:** [`02_tp53_clinvar_hotspots_136mm.svg`](./02_tp53_clinvar_hotspots_136mm.svg)
- **RenderReport:** `214 / 826` pure Pathogenic variants plotted across `<150` sites · `4 / 4` hotspot labels placed · `0` dropped · `0` warnings
- **Highlights:** ProteinPaint/cBioPortal-style **site-recurrence** (`Alleles / site`) stems in neutral thin gray, recurrence-scaled Okabe-Ito heads, exact bp X-axis ticks (`7,577,025`–`7,577,595`), labeled `Ex8` & `Ex7`, and z-ordered dark highlight rings.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/clinvar_tp53_grch37.vcf.bgz \
  --gene TP53 --region 17:7577025-7577595 --assembly GRCh37 --consequences pathogenic \
  --mode lollipop --intron-scale compressed --width 136mm --max-labels 4 \
  --highlight 140821,12366,12356,376655 \
  --title "TP53 Exons 7–8 Pathogenic Hotspots (ClinVar)" \
  --out examples/02_tp53_clinvar_hotspots_136mm.svg \
  --preview examples/02_tp53_clinvar_hotspots_136mm.png \
  --report json
```

---

## 3. APP Coding Variants Across 18 Exons (Full 2-Column · `180mm` · gnomAD v4.1 GRCh38)

![APP Coding Variants Across 18 Exons](./03_app_gnomad_v41_grch38_180mm.png)

- **SVG:** [`03_app_gnomad_v41_grch38_180mm.svg`](./03_app_gnomad_v41_grch38_180mm.svg)
- **RenderReport:** `1,508 / 5,837` coding PASS variants (`88` pLoF, `862` Missense, `558` Synonymous) · `0` warnings
- **Highlights:** Full 2-column `180mm` Alzheimer's `APP` coding constraint map across 18 exons with subtle `//` compressed intron breaks and NMD-escape indicator.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/gnomad_app_grch38.vcf.bgz \
  --gene APP --assembly GRCh38 --pass-only --consequences plof,missense,synonymous \
  --mode density --intron-scale compressed --width 180mm \
  --title "APP Coding Variants Across 18 Exons (gnomAD v4.1 · GRCh38)" \
  --out examples/03_app_gnomad_v41_grch38_180mm.svg \
  --preview examples/03_app_gnomad_v41_grch38_180mm.png \
  --report json
```

---

## 4. SOD1 Ultra-Rare pLoF & Missense Variants (1.5-Column · `136mm` · gnomAD v4.1 GRCh38)

![SOD1 Ultra-Rare pLoF and Missense Variants](./04_sod1_gnomad_v41_grch38_136mm.png)

- **SVG:** [`04_sod1_gnomad_v41_grch38_136mm.svg`](./04_sod1_gnomad_v41_grch38_136mm.svg)
- **RenderReport:** `145 / 1,958` ultra-rare (`AF ≤ 3×10⁻⁶`) PASS coding variants (`32` pLoF, `113` Missense) · `5 / 5` protein HGVS labels placed · `0` dropped · `0` warnings
- **Highlights:** Compressed introns fan out all 5 labeled exons (`Ex1`–`Ex5`), neutral thin gray stems, honest `Allele frequency` (`1` to `≤10⁻⁶`) Y-axis, and 2-tier de-collided short protein HGVS callouts (`p.Met1?`, `p.Val6CysfsTer4`, `p.Glu41ArgfsTer10`, `p.Ser108Ter`, `p.Ala141GlyfsTer23`).

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/gnomad_sod1_grch38.vcf.bgz \
  --gene SOD1 --assembly GRCh38 --pass-only --af-max 0.000003 \
  --consequences plof,missense --mode lollipop --intron-scale compressed \
  --width 136mm --max-labels 5 \
  --title "SOD1 Ultra-Rare pLoF & Missense Variants (gnomAD v4.1 · GRCh38)" \
  --out examples/04_sod1_gnomad_v41_grch38_136mm.svg \
  --preview examples/04_sod1_gnomad_v41_grch38_136mm.png \
  --report json
```
