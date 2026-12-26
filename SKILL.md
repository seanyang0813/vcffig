---
name: vcf-fig
description: Generate publication-grade, Illustrator/Inkscape-clean genomics SVGs from local VCF files using vcf-fig and iteratively refine them via RenderReport JSON and rasterized PNG previews.
---

# `vcf-fig` Publication Figure Loop

Use this closed loop whenever generating a genomics variant figure from a `.vcf`, `.vcf.gz` (+ `.tbi`), or optional `.gff3`.

## 1. Render initial figure + PNG preview + JSON report
Run `vcf-fig` (shared DOM-free `@vcffig/svg-core` renderer, byte-identical to the web app):

```bash
node packages/vcf-fig/bin/vcf-fig.mjs render <input.vcf.gz> \
  --gene <SYMBOL> --assembly <GRCh38|GRCh37|mm39|custom> \
  --pass-only --af-max 0.005 \
  --width <89mm|136mm|180mm> --mode lollipop \
  --out fig.svg --preview fig.png --report json
```

- For non-human species or genes outside the offline index, pass `--gff3 genes.gff3` and/or `--region chr:start-end`.
- Contig prefixes (`17` vs `chr17`) are normalized automatically; misspelled gene symbols print fuzzy suggestions.

## 2. Inspect `RenderReport` JSON and visually check `fig.png`
Check stdout JSON (`variantsInWindow`, `variantsPlotted`, `labelsRequested`, `labelsPlaced`, `labelsDropped`, `warnings`) **and** view `fig.png`:

- **Overcrowded lollipop** (`variantsPlotted > 500` or overlapping dots): tighten `--af-max` (e.g. `0.001`), filter `--consequences pathogenic,plof,missense`, or switch to `--mode density`.
- **Dropped labels** (`labelsDropped > 0`): curate key variants with `--highlight rs123,41245466` or widen `--width 136mm` / `180mm`.
- **Long empty introns** (> 85% of gene span): add `--intron-scale compressed`.
- **Empty plot** (`variantsPlotted === 0`): check `--assembly` (`GRCh37` vs `GRCh38`) or relax `--pass-only` / `--af-max`.

## 3. Re-render and deliver the final editable `.svg`
Re-run `vcf-fig render` until `warnings` is empty and `fig.png` looks crisp, then deliver `fig.svg` (explicit `mm` dimensions, 5 flat `<g id="layer-*">` Illustrator layers, zero `<clipPath>`, editable Arial `<text>`, Okabe-Ito palette).
