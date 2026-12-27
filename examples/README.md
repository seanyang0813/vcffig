# `vcffig` Publication Figure Examples

Every figure below was generated directly from standard `.vcf.bgz` + `.tbi` files in [`../web/public/samples/`](../web/public/samples/) using `vcf-fig render` (`@vcffig/svg-core`). Each SVG has explicit `mm` dimensions, 5 flat Illustrator/Inkscape `<g id="layer-*">` layers (`layer-axes`, `layer-exons`, `layer-variants`, `layer-labels`, `layer-legend`), **zero `<clipPath>` wrappers**, editable `Arial, Helvetica, sans-serif` `<text>` nodes, Okabe-Ito colorblind-safe colors, and `warnings: []` in its `RenderReport`.

---

## 1. BRCA1 Pathogenic Density (Nature 1-Column · `89mm` · Compressed Introns)

![BRCA1 Pathogenic Variants](./01_brca1_clinvar_density_89mm.png)

- **SVG:** [`01_brca1_clinvar_density_89mm.svg`](./01_brca1_clinvar_density_89mm.svg)
- **RenderReport:** `7,062 / 15,409` variants plotted · `0` warnings
- **Highlights:** Giant BRCA1 Exon 11 aligned with stacked pathogenic density peak, 55 bp NMD-escape zone on the final two exons, compressed intron `//` breaks, 2-row compact 89mm legend.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/clinvar_brca1_grch37.vcf.bgz \
  --gene BRCA1 --assembly GRCh37 --consequences pathogenic \
  --mode density --intron-scale compressed --width 89mm \
  --title "BRCA1 Pathogenic Variants (ClinVar GRCh37)" \
  --out examples/01_brca1_clinvar_density_89mm.svg \
  --preview examples/01_brca1_clinvar_density_89mm.png \
  --report json
```

---

## 2. TP53 Exons 7–8 Pathogenic Hotspots (1.5-Column · `136mm` · Lollipop + Highlights)

![TP53 Exons 7-8 Pathogenic Hotspots](./02_tp53_clinvar_lollipop_136mm.png)

- **SVG:** [`02_tp53_clinvar_lollipop_136mm.svg`](./02_tp53_clinvar_lollipop_136mm.svg)
- **RenderReport:** `498 / 891` variants plotted · `3 / 3` hotspot labels placed · `0` dropped · `0` warnings
- **Highlights:** Curated ClinVar hotspot callouts (`140821` R282G, `12366` R273H, `12356` R248Q) with de-collided leader lines and highlight rings under Exons 7–8.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/clinvar_tp53_grch37.vcf.bgz \
  --gene TP53 --region 17:7576980-7577600 --assembly GRCh37 --consequences pathogenic \
  --mode lollipop --intron-scale linear --width 136mm --max-labels 3 \
  --highlight 140821,12366,12356 \
  --title "TP53 Exons 7–8 Pathogenic Hotspots (ClinVar)" \
  --out examples/02_tp53_clinvar_lollipop_136mm.svg \
  --preview examples/02_tp53_clinvar_lollipop_136mm.png \
  --report json
```

---

## 3. CHEK2 Kinase Domain Rare Cohort Variants (Full 2-Column · `180mm` · 1000 Genomes)

![CHEK2 Kinase Domain Rare Variants](./03_chek2_1000g_rare_180mm.png)

- **SVG:** [`03_chek2_1000g_rare_180mm.svg`](./03_chek2_1000g_rare_180mm.svg)
- **RenderReport:** `412 / 452` PASS rare variants (`AF ≤ 0.05`) plotted · `0` warnings
- **Highlights:** Full 2-column `180mm` width with `-log10(AF)` stems, minus-strand intron chevrons, UTR vs. CDS exon heights, and 55 bp NMD-escape zone.

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/1kgp3_chek2_100s_grch37.vcf.bgz \
  --gene CHEK2 --region 22:29083731-29100000 --assembly GRCh37 \
  --pass-only --af-max 0.05 --mode lollipop --intron-scale linear --width 180mm \
  --title "CHEK2 Kinase Domain Rare Variants (1000 Genomes · AF ≤ 5%)" \
  --out examples/03_chek2_1000g_rare_180mm.svg \
  --preview examples/03_chek2_1000g_rare_180mm.png \
  --report json
```

---

## 4. SOD1 Coding Variants on GRCh38 (1.5-Column · `136mm` · gnomAD v4.1 VEP)

![SOD1 Coding Variants gnomAD v4.1 GRCh38](./04_sod1_gnomad_v41_grch38_136mm.png)

- **SVG:** [`04_sod1_gnomad_v41_grch38_136mm.svg`](./04_sod1_gnomad_v41_grch38_136mm.svg)
- **RenderReport:** `301 / 1,958` coding PASS variants (`pLoF/High`, `Missense`, `Synonymous`) plotted · `3 / 3` HGVS labels placed · `0` dropped · `0` warnings
- **Highlights:** All 5 `SOD1` exons aligned to the pixel with Ensembl VEP consequence clusters and HGVS callout labels (`c.2T>C`, `c.323C>G`, `c.421dup`).

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/gnomad_sod1_grch38.vcf.bgz \
  --gene SOD1 --assembly GRCh38 --pass-only --consequences plof,missense,synonymous \
  --mode lollipop --intron-scale linear --width 136mm --max-labels 3 \
  --title "SOD1 Coding Variants (gnomAD v4.1 · GRCh38)" \
  --out examples/04_sod1_gnomad_v41_grch38_136mm.svg \
  --preview examples/04_sod1_gnomad_v41_grch38_136mm.png \
  --report json
```
