#!/usr/bin/env node
/**
 * vcf-fig — Headless Publication SVG & PNG Preview CLI
 *
 * Calls @vcffig/svg-core directly (byte-identical to the vcffig web app) on
 * standard .vcf / .vcf.gz (+ optional .tbi). Zero custom binary formats, zero WASM.
 */

import fs from 'node:fs';
import fsp from 'node:fs/promises';
import path from 'node:path';
import tabixPkg from '@gmod/tabix';
const { TabixIndexedFile } = tabixPkg;
import { Resvg } from '@resvg/resvg-js';
import {
  contigsMatch,
  findGeneOverlappingRegion,
  lookupCanonicalGene,
  parseGff3Genes,
  parseRegionString,
  renderFigureSvg,
  suggestSimilarGenes,
  validateFigureSpec,
} from '@vcffig/svg-core';
import { openVcfByteStream } from '@vcffig/vcf-core';

class NodeRandomAccessFilehandle {
  constructor(filePath) {
    this.filePath = filePath;
    this.fhPromise = null;
  }
  async _fh() {
    if (!this.fhPromise) this.fhPromise = fsp.open(this.filePath, 'r');
    return this.fhPromise;
  }
  async read(buffer, offset, length, position) {
    const fh = await this._fh();
    const res = await fh.read(buffer, offset, length, position);
    return { bytesRead: res.bytesRead, buffer };
  }
  async readFile() {
    return fsp.readFile(this.filePath);
  }
  async stat() {
    const st = await fsp.stat(this.filePath);
    return { size: st.size };
  }
  async close() {
    if (this.fhPromise) {
      const fh = await this.fhPromise;
      await fh.close();
      this.fhPromise = null;
    }
  }
}

function printUsage() {
  console.log(`vcf-fig — Headless Illustrator/Inkscape-clean Publication SVG renderer

Usage:
  vcf-fig render <input.vcf.gz> [options]

Required:
  --gene <SYMBOL> | --region <chr:start-end>   Target gene or genomic window
  --out <fig.svg>                              Output Illustrator-clean SVG path

Options:
  --assembly <GRCh38|GRCh37|mm39|custom>       Genome assembly (default: GRCh38)
  --tbi <file.tbi>                             Explicit .tbi path (auto-detected if <input>.tbi exists)
  --gff3 <genes.gff3>                          Optional GFF3 gene annotation for non-human/custom species
  --pass-only                                  Keep only FILTER=PASS (or .) variants
  --af-max <float>                             Maximum allele frequency (e.g. 0.005)
  --consequences <csv>                         Filter consequences/categories (e.g. pathogenic,plof,missense)
  --highlight <csv>                            Comma-separated rsIDs or positions to highlight & label
  --width <89mm|136mm|180mm>                   Journal column width preset (default: 89mm)
  --mode <lollipop|density>                    Plot mode (default: lollipop)
  --intron-scale <linear|compressed>           Intron scaling (default: linear)
  --max-labels <int>                           Maximum de-collided callout labels
  --title <string>                             Custom figure title
  --subtitle <string>                          Custom figure subtitle
  --provenance <string>                        Custom provenance footer
  --preview <fig.png>                          Rasterize crisp PNG preview via @resvg/resvg-js
  --report <json>                              Print structured RenderReport JSON to stdout`);
}

function parseArgs(argv) {
  if (argv.length === 0 || argv[0] === '--help' || argv[0] === '-h') {
    printUsage();
    process.exit(0);
  }
  const cmd = argv[0];
  if (cmd !== 'render') {
    console.error(`Unknown subcommand "${cmd}". Expected "render".`);
    printUsage();
    process.exit(1);
  }

  const opts = {
    input: '',
    assembly: 'GRCh38',
    widthMm: 89,
    mode: 'lollipop',
    intronScale: 'linear',
    passOnly: false,
    reportFormat: null,
  };

  for (let i = 1; i < argv.length; i++) {
    const a = argv[i];
    if (a === '--gene') opts.gene = argv[++i];
    else if (a === '--region') opts.region = argv[++i];
    else if (a === '--assembly') opts.assembly = argv[++i];
    else if (a === '--tbi') opts.tbi = argv[++i];
    else if (a === '--gff3') opts.gff3 = argv[++i];
    else if (a === '--pass-only') opts.passOnly = true;
    else if (a === '--af-max') opts.afMax = Number.parseFloat(argv[++i]);
    else if (a === '--consequences') opts.consequences = argv[++i].split(',').map((s) => s.trim()).filter(Boolean);
    else if (a === '--highlight') opts.highlightIds = argv[++i].split(',').map((s) => s.trim()).filter(Boolean);
    else if (a === '--width') {
      opts.widthMm = parseInt(String(argv[++i]).replace(/mm$/i, ''), 10);
    } else if (a === '--mode') opts.mode = argv[++i];
    else if (a === '--intron-scale') opts.intronScale = argv[++i];
    else if (a === '--max-labels') opts.maxLabels = parseInt(argv[++i], 10);
    else if (a === '--title') opts.title = argv[++i];
    else if (a === '--subtitle') opts.subtitle = argv[++i];
    else if (a === '--provenance') opts.provenance = argv[++i];
    else if (a === '--out' || a === '-o') opts.out = argv[++i];
    else if (a === '--preview') opts.preview = argv[++i];
    else if (a === '--report') opts.reportFormat = argv[++i];
    else if (!a.startsWith('-') && !opts.input) opts.input = a;
    else {
      console.error(`Unknown argument: ${a}`);
      process.exit(1);
    }
  }
  return opts;
}

function parseInfoMap(infoStr) {
  const map = {};
  if (!infoStr || infoStr === '.') return map;
  for (const token of infoStr.split(';')) {
    if (!token) continue;
    const eq = token.indexOf('=');
    if (eq === -1) map[token] = '1';
    else map[token.slice(0, eq)] = token.slice(eq + 1);
  }
  return map;
}

function parseFirstNum(raw) {
  if (!raw || raw === '.') return undefined;
  const n = Number(raw.split(',')[0]);
  return Number.isFinite(n) ? n : undefined;
}

function cleanHgvsField(raw) {
  if (!raw) return undefined;
  let s = raw.trim();
  if (!s) return undefined;
  try {
    s = decodeURIComponent(s);
  } catch {
    s = s.replace(/%3D/gi, '=');
  }
  const colonIdx = s.indexOf(':');
  if (colonIdx !== -1 && /^(ENS[TP]|NM_|NP_|XM_|XP_)/i.test(s)) {
    s = s.slice(colonIdx + 1);
  }
  return s.trim() || undefined;
}

function extractVepFields(info) {
  const isVep = Boolean(info.vep || info.CSQ);
  const raw = info.vep ?? info.CSQ ?? info.ANN;
  if (!raw) return {};
  const first = raw.split(',')[0];
  const parts = first.split('|');
  if (parts.length >= 4) {
    const hgvsc = cleanHgvsField(isVep ? parts[10] : parts[9]);
    const hgvsp = cleanHgvsField(isVep ? parts[11] : parts[10]);
    return {
      vepSummary: `${parts[1] || ''}|${parts[2] || ''}|${parts[3] || ''}${hgvsc ? `|${hgvsc}` : ''}${hgvsp ? `|${hgvsp}` : ''}`,
      hgvsp,
    };
  }
  return { vepSummary: first.slice(0, 80) };
}

function parseVcfLineToCoreVariant(line) {
  const cols = line.split('\t');
  if (cols.length < 8) return null;
  const pos = parseInt(cols[1], 10);
  if (!Number.isFinite(pos)) return null;
  const info = parseInfoMap(cols[7]);
  let af = parseFirstNum(info.AF) ?? parseFirstNum(info.AF_grpmax) ?? parseFirstNum(info.AF_TGP) ?? parseFirstNum(info.AF_EXAC);
  const ac = parseFirstNum(info.AC);
  const an = parseFirstNum(info.AN);
  if (af === undefined && ac !== undefined && an !== undefined && an > 0) {
    af = ac / an;
  }
  const { vepSummary, hgvsp } = extractVepFields(info);
  return {
    contig: cols[0],
    pos,
    id: cols[2] && cols[2] !== '.' ? cols[2] : undefined,
    ref: cols[3],
    alt: cols[4],
    filter: cols[6] || '.',
    af: af ?? 0,
    ac,
    an,
    clnsig: info.CLNSIG,
    vepSummary,
    hgvsp,
    consequence: info.MC,
  };
}

async function loadVariantsForRegion(inputPath, region, explicitTbi) {
  // 1. Indexed .vcf.gz + .tbi (O(1) random-access seek)
  const tbiPath = explicitTbi ?? `${inputPath}.tbi`;
  if (fs.existsSync(tbiPath)) {
    const filehandle = new NodeRandomAccessFilehandle(inputPath);
    const tbiFilehandle = new NodeRandomAccessFilehandle(tbiPath);
    try {
      const tbi = new TabixIndexedFile({ filehandle, tbiFilehandle });
      const refNames = await tbi.getReferenceSequenceNames();
      const targetContig = refNames.find((r) => contigsMatch(r, region.contig)) ?? region.contig;
      const out = [];
      await tbi.getLines(targetContig, Math.max(0, region.start - 1), region.end, (line) => {
        if (!line || line.startsWith('#')) return;
        const v = parseVcfLineToCoreVariant(line);
        if (v && v.pos >= region.start && v.pos <= region.end) out.push(v);
      });
      return out;
    } finally {
      await filehandle.close();
      await tbiFilehandle.close();
    }
  }

  // 2. Unindexed .vcf or .vcf.gz (streaming BGZF/gzip/plain)
  const rawBuf = await fsp.readFile(inputPath);
  const stream = await openVcfByteStream(new Blob([rawBuf]));
  const reader = stream.getReader();
  const decoder = new TextDecoder('utf-8');
  let leftover = '';
  const out = [];

  while (true) {
    const { done, value } = await reader.read();
    if (done) break;
    const chunkText = leftover + decoder.decode(value, { stream: true });
    const lines = chunkText.split(/\r?\n/);
    leftover = lines.pop() ?? '';
    for (const line of lines) {
      if (!line || line.startsWith('#')) continue;
      const v = parseVcfLineToCoreVariant(line);
      if (v && contigsMatch(v.contig, region.contig) && v.pos >= region.start && v.pos <= region.end) {
        out.push(v);
      }
    }
  }
  if (leftover && !leftover.startsWith('#')) {
    const v = parseVcfLineToCoreVariant(leftover);
    if (v && contigsMatch(v.contig, region.contig) && v.pos >= region.start && v.pos <= region.end) {
      out.push(v);
    }
  }
  return out;
}

async function main() {
  const opts = parseArgs(process.argv.slice(2));
  if (!opts.input) {
    console.error('Error: missing input VCF path.');
    printUsage();
    process.exit(1);
  }
  if (!fs.existsSync(opts.input)) {
    console.error(`Error: input file not found: ${opts.input}`);
    process.exit(1);
  }
  if (!opts.out) {
    console.error('Error: --out <fig.svg> is required.');
    process.exit(1);
  }

  let customGenes = [];
  if (opts.gff3) {
    const gffText = await fsp.readFile(opts.gff3, 'utf8');
    customGenes = parseGff3Genes(gffText, opts.assembly);
  }

  const rawSpec = {
    ...(opts.region ? { region: opts.region } : {}),
    ...(opts.gene ? { gene: opts.gene } : {}),
    assembly: opts.assembly,
    filters: {
      passOnly: opts.passOnly,
      ...(opts.afMax !== undefined && Number.isFinite(opts.afMax) ? { afMax: opts.afMax } : {}),
      ...(opts.consequences ? { consequences: opts.consequences } : {}),
      ...(opts.highlightIds ? { highlightIds: opts.highlightIds } : {}),
    },
    layout: {
      widthMm: opts.widthMm,
      mode: opts.mode,
      intronScale: opts.intronScale,
      ...(opts.maxLabels !== undefined && Number.isFinite(opts.maxLabels) ? { maxLabels: opts.maxLabels } : {}),
    },
    ...(opts.title ? { title: opts.title } : {}),
    ...(opts.subtitle ? { subtitle: opts.subtitle } : {}),
    ...(opts.provenance ? { provenance: opts.provenance } : {}),
  };

  const validated = validateFigureSpec(rawSpec);
  if (!validated.ok) {
    console.error('Invalid FigureSpec:\n' + validated.errors.map((e) => `  - ${e}`).join('\n'));
    process.exit(1);
  }

  let resolvedGene = undefined;
  let resolvedRegion = undefined;

  if (opts.gene) {
    resolvedGene =
      customGenes.find((g) => g.symbol.toUpperCase() === opts.gene.trim().toUpperCase()) ??
      lookupCanonicalGene(opts.gene, opts.assembly);
    if (!resolvedGene) {
      const suggestions = suggestSimilarGenes(opts.gene, opts.assembly, 5);
      const hint = suggestions.length > 0 ? ` Did you mean: ${suggestions.join(', ')}?` : '';
      console.error(`Error: gene "${opts.gene}" not found in ${opts.assembly} index.${hint} Pass --region chr:start-end or --gff3.`);
      process.exit(1);
    }
    const pad = Math.round((resolvedGene.end - resolvedGene.start) * 0.05);
    resolvedRegion = {
      contig: resolvedGene.contig,
      start: Math.max(1, resolvedGene.start - pad),
      end: resolvedGene.end + pad,
    };
  }

  if (opts.region) {
    const parsed = parseRegionString(opts.region);
    if (!parsed) {
      console.error(`Error: invalid --region "${opts.region}".`);
      process.exit(1);
    }
    resolvedRegion = parsed;
    if (!resolvedGene) {
      resolvedGene =
        customGenes.find((g) => contigsMatch(g.contig, parsed.contig) && g.end >= parsed.start && g.start <= parsed.end) ??
        findGeneOverlappingRegion(parsed.contig, parsed.start, parsed.end, opts.assembly);
    }
  }

  if (!resolvedRegion) {
    console.error('Error: could not resolve genomic region.');
    process.exit(1);
  }

  const variants = await loadVariantsForRegion(opts.input, resolvedRegion, opts.tbi);
  const { svg, report } = renderFigureSvg(
    {
      ...rawSpec,
      region: resolvedRegion,
      ...(resolvedGene ? { gene: resolvedGene.symbol } : {}),
    },
    variants,
    { gene: resolvedGene, customGenes }
  );

  await fsp.mkdir(path.dirname(path.resolve(opts.out)), { recursive: true });
  await fsp.writeFile(opts.out, svg, 'utf8');

  if (opts.preview) {
    const targetPx = Math.round((opts.widthMm / 25.4) * 300);
    const resvg = new Resvg(svg, {
      fitTo: { mode: 'width', value: targetPx },
      background: '#FFFFFF',
      font: {
        defaultFontFamily: 'Liberation Sans',
        sansSerifFamily: 'Liberation Sans',
        loadSystemFonts: true,
      },
    });
    const pngData = resvg.render();
    await fsp.mkdir(path.dirname(path.resolve(opts.preview)), { recursive: true });
    await fsp.writeFile(opts.preview, pngData.asPng());
  }

  if (opts.reportFormat === 'json') {
    process.stdout.write(JSON.stringify(report, null, 2) + '\n');
  } else {
    console.error(`Wrote ${opts.out} (${report.variantsPlotted}/${report.variantsInWindow} variants, ${report.labelsPlaced}/${report.labelsRequested} labels)`);
    if (opts.preview) console.error(`Wrote ${opts.preview}`);
    for (const w of report.warnings) console.error(`Warning: ${w}`);
  }
}

main().catch((err) => {
  console.error(err instanceof Error ? err.message : String(err));
  process.exit(1);
});
