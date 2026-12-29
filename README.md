# vcffig

**MIT Licensed · Drop a Local `.vcf.gz` (+ `.tbi`), Overlay Live NCBI ClinVar, & Export Illustrator-Ready Publication SVGs**

- **Live Static App ($0, 100% client-side — 0 bytes uploaded):** https://seanyang0813.github.io/vcffig/
- **Zero custom binary formats.** Works directly on standard `.vcf`, `.vcf.gz`, `.vcf.gz` + `.tbi`, and optional `.gff3` files.
- **Zero WASM / zero `MEMORY64`.** Runs natively in Chrome, Firefox, Safari, and iOS with instant `Blob.slice()` and HTTP `Range` Tabix seeking on multi-GB VCFs.

---

## What It Does

1. **Local-First Browser Explorer + 1-Click Live NCBI ClinVar Overlay (`web/`)**
   - Drag and drop an unindexed `.vcf` / `.vcf.gz` (streaming BGZF decompression, up to ~150 MB) or select `.vcf.gz` + `.tbi` together for instant multi-GB random-access gene seeking via `Blob.slice()`.
   - **1-Click Live NCBI ClinVar Overlay:** Click **`+ Overlay Live ClinVar`** on any GRCh38 or GRCh37 VCF to stream just the active gene window (`~20–200 KB`) from official live NCBI ClinVar (`ftp.ncbi.nlm.nih.gov`), automatically flagging matched Pathogenic/LP/VUS variants across the KPI bar, Inspector (with direct ClinVar variation links), Variant Table (`ClinVar hits only`), and Publication SVG.
   - **gnomAD-style Gene Summary & Inspector:** Gene KPI strip, `Density` | `Lollipop` track toggle, exon UTR/CDS + 55 bp NMD-escape zone, inline Population Ancestry AF bars (`AFR`/`AMR`/`EAS`/`NFE`/`SAS`), VEP (`vep`/`CSQ`) + SnpEff (`ANN`) parsing, sample genotype matrix, and sortable **Variant Table** with **Pin-to-Figure (`★`)**, **CSV**, and **Filtered `.vcf`** export.
   - **Publication Figure Studio (`@vcffig/svg-core`):** Journal column widths (`89mm` / `136mm` / `180mm`), `lollipop` or `density` mode, `linear` or `compressed` introns, Okabe-Ito colorblind-safe palette, 5 flat semantic Illustrator `<g id="layer-*">` layers, **0 `<clipPath>`** wrappers, editable `Arial, Helvetica, sans-serif` `<text>`, deterministic label de-collision, **300-DPI PNG** download, and 1-click **Figure Caption** copy.

2. **Live Zero-Backend Public Reference Streaming (NCBI · AWS · Hugging Face)**
   - Built-in 1-click presets stream directly from verified `206 Partial Content` + `CORS: *` public archives with **0 backend servers** and **0 `HEAD` requests**:
     - **NCBI ClinVar GRCh38 & GRCh37** (full-genome live `202 MB` releases — search any of 20,000+ human genes)
     - **AWS Open Data 1000 Genomes** (`chr21`, `218 MB`)
     - **Hugging Face Datasets** multi-GB genomics repos (e.g. `powellgenomicslab/scancestry-reference-data` gnomAD v3.1 `649 MB`, `Cloufield/GWASLab-Reference` 1000G EUR `3.35 GB`)

3. **Permanent $0 Interactive Paper Viewer via Hugging Face Datasets**
   - University lab browsers routinely go offline 2 years after a postdoc graduates, and **Zenodo** currently has no VCF preview and blocks direct browser streaming (`zenodo/zenodo#2593`: Range and CORS are split across separate endpoints).
   - Hosting a paper's standard `.vcf.gz` + `.tbi` on **Hugging Face Datasets** gives labs **free multi-GB storage**, a mintable **DataCite DOI** per revision, and direct browser streaming in `vcffig` via URL query parameters (including embargoed private repos via `#hf_token=...` scrubbed into `sessionStorage`):
     ```text
     https://seanyang0813.github.io/vcffig/?url=https://huggingface.co/datasets/<org>/<repo>/resolve/<commit_sha>/cohort.vcf.gz&gene=BRCA1&assembly=GRCh38
     ```
   - Click **"Share Paper Link (Pin SHA)"** to auto-resolve `/resolve/main/` → an immutable 40-character Hugging Face commit SHA so published manuscript links never drift.

4. **Headless CLI (`vcf-fig`) & Coding-Agent Skill ([`SKILL.md`](./SKILL.md)) — Byte-Identical to Browser Export**
   ```bash
   # Build packages once
   npm --prefix packages/svg-core install && npm --prefix packages/svg-core run build
   npm --prefix packages/vcf-core install && npm --prefix packages/vcf-core run build
   npm --prefix packages/vcf-fig install

   # Render an Illustrator-clean 89mm figure + 300-DPI PNG preview + RenderReport JSON
   node packages/vcf-fig/bin/vcf-fig.mjs render web/public/samples/clinvar_brca1_grch37.vcf.bgz \
     --gene BRCA1 \
     --assembly GRCh37 \
     --consequences pathogenic \
     --mode density \
     --intron-scale compressed \
     --width 89mm \
     --out fig.svg \
     --preview fig.png \
     --report json
   ```

---

## Example Figures ([`examples/`](./examples/README.md))

| Figure | Dataset & Locus | Preset | Preview |
|---|---|---|---|
| **01 · BRCA1 Density** | ClinVar GRCh37 (`4,136` Pathogenic / Likely Pathogenic) | `89mm` · compressed introns | [`01_brca1_clinvar_density_89mm.svg`](./examples/01_brca1_clinvar_density_89mm.svg) |
| **02 · TP53 Hotspots** | ClinVar GRCh37 Exons 7–8 (`214` Pathogenic, recurrence) | `136mm` · lollipop + labels | [`02_tp53_clinvar_hotspots_136mm.svg`](./examples/02_tp53_clinvar_hotspots_136mm.svg) |
| **03 · APP 18-Exon Map** | gnomAD v4.1 GRCh38 (`1,508` coding PASS vars) | `180mm` · density | [`03_app_gnomad_v41_grch38_180mm.svg`](./examples/03_app_gnomad_v41_grch38_180mm.svg) |
| **04 · SOD1 Ultra-Rare** | gnomAD v4.1 GRCh38 (`145` pLoF/Missense, 5 HGVS labels) | `136mm` · lollipop + labels | [`04_sod1_gnomad_v41_grch38_136mm.svg`](./examples/04_sod1_gnomad_v41_grch38_136mm.svg) |

---

## Repository Structure

```text
vcffig/
├── packages/
│   ├── svg-core/   # @vcffig/svg-core — DOM-free Illustrator SVG renderer, gene tracks & RenderReport
│   ├── vcf-core/   # @vcffig/vcf-core — Standard BGZF/VCF parser, VariantSource & interactive widgets
│   └── vcf-fig/    # @vcffig/cli      — Headless vcf-fig CLI + @resvg/resvg-js PNG rasterizer
├── web/            # Static React + Vite researcher studio (0 WASM, bundled + live public presets)
└── SKILL.md        # Coding-agent closed-loop figure generation guide
```

## Local Development

```bash
npm --prefix packages/svg-core install && npm --prefix packages/svg-core run build
npm --prefix packages/vcf-core install && npm --prefix packages/vcf-core run build
npm --prefix web install && npm --prefix web run dev
```

## License

[MIT](./LICENSE)
