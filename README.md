# vcffig

**MIT Licensed · Drop a Local `.vcf.gz` (+ `.tbi`), Get a Filterable Variant Table & Illustrator-Ready Publication SVG**

- **Live Static App (\$0, 100% client-side — 0 bytes uploaded):** https://seanyang0813.github.io/vcffig/
- **Zero custom binary formats.** Works directly on standard `.vcf`, `.vcf.gz`, `.vcf.gz` + `.tbi`, and optional `.gff3` files.
- **Zero WASM / zero `MEMORY64`.** Runs natively in Chrome, Firefox, Safari, and iOS with instant `Blob.slice()` Tabix seeking on multi-GB local VCFs.

---

## What It Does

1. **Browser Studio (`web/`)**
   - Drag and drop an unindexed `.vcf` / `.vcf.gz` (streaming BGZF decompression, up to ~150 MB) or select `.vcf.gz` + `.tbi` together for instant multi-GB random-access gene seeking via `Blob.slice()`.
   - Prebuilt canonical gene tracks for **GRCh38**, **GRCh37**, and **mm39** (74 commonly studied genes offline + live Ensembl REST fallback for any other human/mouse gene), plus drag-and-drop **`.gff3`** for any non-human species.
   - Interactive exon track (UTR vs. CDS + 55 bp NMD-escape zone), drag-to-zoom lollipop track, AF spectrum & consequence cross-filters, sample genotype matrix, and sortable **Variant Table** with **CSV** and **Filtered `.vcf`** export.
   - **Download Publication SVG** panel wired directly to `@vcffig/svg-core`: journal column widths (`89mm` / `136mm` / `180mm`), `lollipop` or `density` mode, `linear` or `compressed` introns, Okabe-Ito colorblind-safe palette, 5 flat semantic Illustrator `<g id="layer-*">` layers, **0 `<clipPath>`** wrappers, editable `Arial, Helvetica, sans-serif` `<text>` (never outlined), and deterministic 1D label de-collision.

2. **Headless CLI (`vcf-fig`) — Byte-Identical to Browser Export**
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

3. **Direct Hugging Face / Remote URL Viewer (Zero Backend Servers)**
   - Open any public (or private via `#hf_token=...`) standard `.vcf.gz` + `.tbi` hosted on **Hugging Face Datasets**, **Cloudflare R2**, or **S3** directly via URL query parameters:
     ```text
     https://seanyang0813.github.io/vcffig/?url=https://huggingface.co/datasets/<org>/<repo>/resolve/<commit_sha>/cohort.vcf.gz&gene=BRCA1&assembly=GRCh38
     ```
   - Uses single CORS-safelisted `Range: bytes=start-end` GETs only (**zero `HEAD` requests**, Safari/Xet-safe).
   - Click **"Share Paper Link (Pin SHA)"** to auto-resolve `/resolve/main/` → an immutable 40-character Hugging Face commit SHA so published paper figures never drift.

4. **Coding-Agent Skill ([`SKILL.md`](./SKILL.md))**
   - Gives LLM coding agents a closed render → inspect `RenderReport.warnings` + `fig.png` → refine filters/mode → deliver editable `.svg` workflow.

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
├── web/            # Static React + Vite researcher studio (0 WASM, 3 standard .vcf.gz samples)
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
