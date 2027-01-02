import { findGeneOverlappingRegion, lookupCanonicalGene, suggestSimilarGenes } from './genes.js';
import {
  contigsMatch,
  parseRegionString,
  validateFigureSpec,
  type CanonicalGeneModel,
  type CoreVariant,
  type FigureSpec,
  type GenomicRegionSpec,
  type RenderFigureResult,
  type RenderReport,
  type VariantConsequenceCategory,
} from './spec.js';

const PT_PER_MM = 2.8346456693;

/**
 * Okabe-Ito colorblind-safe categorical palette (Nature Methods publication standard).
 * Strictly hex-only (zero CSS variables, zero rgba()).
 */
export const OKABE_ITO_PALETTE: Record<VariantConsequenceCategory, { color: string; label: string; priority: number }> = {
  pathogenic: { color: '#D55E00', label: 'Pathogenic', priority: 0 },
  likely_pathogenic: { color: '#E69F00', label: 'Likely Pathogenic', priority: 1 },
  plof: { color: '#D55E00', label: 'pLoF / High', priority: 2 },
  missense: { color: '#0072B2', label: 'Missense', priority: 3 },
  vus: { color: '#CC79A7', label: 'VUS / Conflicting', priority: 4 },
  synonymous: { color: '#009E73', label: 'Synonymous', priority: 5 },
  benign: { color: '#009E73', label: 'Benign', priority: 6 },
  other: { color: '#7F8C8D', label: 'Other', priority: 7 },
};

function escXml(s: string): string {
  return s
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

function r2(n: number): string {
  return Number.isFinite(n) ? n.toFixed(2) : '0.00';
}

const CATEGORY_SET = new Set<string>(Object.keys(OKABE_ITO_PALETTE));

function formatGenomicTick(pos: number, span: number): string {
  if (span < 5_000) return pos.toLocaleString('en-US');
  if (span < 150_000) return `${(pos / 1_000).toFixed(1)} kb`;
  if (span < 2_000_000) return `${(pos / 1_000_000).toFixed(3)} Mb`;
  return `${(pos / 1_000_000).toFixed(2)} Mb`;
}

function cleanHgvsToken(raw?: string): string | undefined {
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

export function classifyCoreVariant(v: CoreVariant): VariantConsequenceCategory {
  if (v.category && OKABE_ITO_PALETTE[v.category]) return v.category;
  const cln = (v.clnsig ?? '').toLowerCase();
  if (cln) {
    if (cln.includes('likely_pathogenic')) return 'likely_pathogenic';
    if (cln.includes('pathogenic') && !cln.includes('conflicting')) return 'pathogenic';
    if (cln.includes('benign') && !cln.includes('conflicting')) return 'benign';
    if (cln.includes('uncertain') || cln.includes('conflicting')) return 'vus';
  }
  const csq = `${v.vepSummary ?? ''} ${v.consequence ?? ''}`.toLowerCase();
  if (csq.trim()) {
    if (
      csq.includes('|high|') ||
      csq.includes('stop_gained') ||
      csq.includes('frameshift') ||
      csq.includes('splice_acceptor') ||
      csq.includes('splice_donor') ||
      csq.includes('start_lost')
    ) {
      return 'plof';
    }
    if (csq.includes('|moderate|') || csq.includes('missense') || csq.includes('inframe')) {
      return 'missense';
    }
    if (csq.includes('|low|') || csq.includes('synonymous')) {
      return 'synonymous';
    }
  }
  return 'other';
}

function computeNmdEscapeIntervals(gene: CanonicalGeneModel): Array<[number, number]> {
  const n = gene.exons.length;
  if (n === 0) return [];
  const asc = [...gene.exons].sort((a, b) => a[0] - b[0]);
  const out: Array<[number, number]> = [];
  const clipToCds = (s: number, e: number): [number, number] | null => {
    const cs = gene.cdsStart !== undefined ? Math.max(s, gene.cdsStart) : s;
    const ce = gene.cdsEnd !== undefined ? Math.min(e, gene.cdsEnd) : e;
    return ce >= cs ? [cs, ce] : null;
  };
  const last = gene.strand === 1 ? asc[n - 1] : asc[0];
  out.push(clipToCds(last[0], last[1]) ?? last);
  if (n >= 2) {
    const penult = gene.strand === 1 ? asc[n - 2] : asc[1];
    if (gene.strand === 1) {
      const c = clipToCds(Math.max(penult[0], penult[1] - 54), penult[1]);
      if (c) out.push(c);
    } else {
      const c = clipToCds(penult[0], Math.min(penult[1], penult[0] + 54));
      if (c) out.push(c);
    }
  }
  return out;
}

function splitExonUtrCds(
  es: number,
  ee: number,
  cdsStart?: number,
  cdsEnd?: number
): Array<{ start: number; end: number; isCds: boolean }> {
  if (cdsStart === undefined || cdsEnd === undefined) {
    return [{ start: es, end: ee, isCds: true }];
  }
  if (ee < cdsStart || es > cdsEnd) {
    return [{ start: es, end: ee, isCds: false }];
  }
  const segs: Array<{ start: number; end: number; isCds: boolean }> = [];
  if (es < cdsStart) segs.push({ start: es, end: cdsStart - 1, isCds: false });
  const cs = Math.max(es, cdsStart);
  const ce = Math.min(ee, cdsEnd);
  if (ce >= cs) segs.push({ start: cs, end: ce, isCds: true });
  if (ee > cdsEnd) segs.push({ start: cdsEnd + 1, end: ee, isCds: false });
  return segs;
}

interface CoordMapper {
  mapX(pos: number): number;
  intronBreaks: number[];
  intronSpans: Array<{ x1: number; x2: number; gSpan: number }>;
}

function buildCoordMapper(
  regionStart: number,
  regionEnd: number,
  padL: number,
  plotW: number,
  intronScale: 'linear' | 'compressed',
  gene?: CanonicalGeneModel
): CoordMapper {
  const span = Math.max(1, regionEnd - regionStart);
  const buildLinearIntrons = (mapFn: (p: number) => number): Array<{ x1: number; x2: number; gSpan: number }> => {
    if (!gene || gene.exons.length < 2) return [];
    const sorted = [...gene.exons].sort((a, b) => a[0] - b[0]);
    const out: Array<{ x1: number; x2: number; gSpan: number }> = [];
    for (let i = 0; i < sorted.length - 1; i++) {
      const s = Math.max(regionStart, sorted[i][1]);
      const e = Math.min(regionEnd, sorted[i + 1][0]);
      if (e > s) out.push({ x1: mapFn(s), x2: mapFn(e), gSpan: e - s });
    }
    return out;
  };

  if (intronScale !== 'compressed' || !gene || gene.exons.length < 2) {
    const mapX = (pos: number) =>
      padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW;
    return { mapX, intronBreaks: [], intronSpans: buildLinearIntrons(mapX) };
  }

  // Merge exons clipped to [regionStart, regionEnd] in ascending genomic order with 25 bp splice padding
  const rawExons = gene.exons
    .map(([s, e]) => [Math.max(regionStart, s - 25), Math.min(regionEnd, e + 25)] as [number, number])
    .filter(([s, e]) => e >= s)
    .sort((a, b) => a[0] - b[0]);

  if (rawExons.length < 2) {
    const mapX = (pos: number) =>
      padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW;
    return { mapX, intronBreaks: [], intronSpans: buildLinearIntrons(mapX) };
  }

  const merged: Array<[number, number]> = [rawExons[0]];
  for (let i = 1; i < rawExons.length; i++) {
    const prev = merged[merged.length - 1];
    if (rawExons[i][0] <= prev[1] + 50) {
      prev[1] = Math.max(prev[1], rawExons[i][1]);
    } else {
      merged.push(rawExons[i]);
    }
  }

  interface Seg {
    gStart: number;
    gEnd: number;
    isExon: boolean;
    xStart: number;
    xEnd: number;
  }
  const segs: Seg[] = [];
  let cursor = regionStart;
  for (const [es, ee] of merged) {
    if (es > cursor) segs.push({ gStart: cursor, gEnd: es, isExon: false, xStart: 0, xEnd: 0 });
    segs.push({ gStart: es, gEnd: ee, isExon: true, xStart: 0, xEnd: 0 });
    cursor = ee;
  }
  if (cursor < regionEnd) {
    segs.push({ gStart: cursor, gEnd: regionEnd, isExon: false, xStart: 0, xEnd: 0 });
  }

  const exonCount = segs.filter((s) => s.isExon).length;
  const intronCount = segs.length - exonCount;
  if (intronCount === 0) {
    const mapX = (pos: number) =>
      padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW;
    return { mapX, intronBreaks: [], intronSpans: [] };
  }

  const totalExonBp = segs.reduce((acc, s) => acc + (s.isExon ? Math.max(1, s.gEnd - s.gStart) : 0), 0);
  const intronWidthEach = Math.min((plotW * 0.25) / intronCount, Math.max(3.5, plotW * 0.018));
  const totalIntronW = intronWidthEach * intronCount;
  const availExonW = Math.max(10, plotW - totalIntronW);

  let xCursor = padL;
  const intronBreaks: number[] = [];
  const intronSpans: Array<{ x1: number; x2: number; gSpan: number }> = [];
  for (const seg of segs) {
    seg.xStart = xCursor;
    if (seg.isExon) {
      const w = (Math.max(1, seg.gEnd - seg.gStart) / Math.max(1, totalExonBp)) * availExonW;
      seg.xEnd = xCursor + w;
    } else {
      seg.xEnd = xCursor + intronWidthEach;
      const gSpan = seg.gEnd - seg.gStart;
      intronSpans.push({ x1: seg.xStart, x2: seg.xEnd, gSpan });
      // Only draw subtle compressed break ticks when the intron gap is visually wide enough (>= 6 pt)
      if (gSpan > 500 && seg.xEnd - seg.xStart >= 6) {
        intronBreaks.push((seg.xStart + seg.xEnd) / 2);
      }
    }
    xCursor = seg.xEnd;
  }

  const mapX = (pos: number): number => {
    const p = Math.max(regionStart, Math.min(regionEnd, pos));
    let lo = 0;
    let hi = segs.length - 1;
    while (lo <= hi) {
      const mid = (lo + hi) >>> 1;
      const seg = segs[mid];
      if (p < seg.gStart) {
        hi = mid - 1;
      } else if (p > seg.gEnd) {
        lo = mid + 1;
      } else {
        const frac = (p - seg.gStart) / Math.max(1, seg.gEnd - seg.gStart);
        return seg.xStart + frac * (seg.xEnd - seg.xStart);
      }
    }
    return p <= regionStart ? padL : padL + plotW;
  };

  return { mapX, intronBreaks, intronSpans };
}

function isHighlighted(v: CoreVariant, highlightSet: Set<string>): boolean {
  if (highlightSet.size === 0) return false;
  if (v.id && highlightSet.has(v.id.toLowerCase())) return true;
  if (highlightSet.has(String(v.pos))) return true;
  const bare = v.contig.replace(/^chr/i, '').toLowerCase();
  if (highlightSet.has(`${bare}:${v.pos}`)) return true;
  if (highlightSet.has(`chr${bare}:${v.pos}`)) return true;
  if (highlightSet.has(`${bare}-${v.pos}-${v.ref.toLowerCase()}-${v.alt.toLowerCase()}`)) return true;
  const cleanP = cleanHgvsToken(v.hgvsp);
  if (cleanP && highlightSet.has(cleanP.toLowerCase())) return true;
  return false;
}

function shortVariantLabel(v: CoreVariant): string {
  const cleanP = cleanHgvsToken(v.hgvsp);
  if (cleanP) return cleanP;
  if (v.vepSummary) {
    const parts = v.vepSummary.split('|');
    const pTok = cleanHgvsToken(parts[4]);
    if (pTok) return pTok;
    const cTok = cleanHgvsToken(parts[3]);
    if (cTok) return cTok;
  }
  if (v.id && v.id !== '.' && v.id.startsWith('rs')) return v.id;
  const ref = v.ref.length > 4 ? `${v.ref.slice(0, 3)}…` : v.ref;
  const alt = v.alt.length > 4 ? `${v.alt.slice(0, 3)}…` : v.alt;
  return `${v.pos.toLocaleString('en-US')} ${ref}>${alt}`;
}

export interface RenderFigureOptions {
  /** Optional explicit gene model (e.g. from Ensembl REST or parsed GFF3). Overrides built-in gene index. */
  gene?: CanonicalGeneModel;
  /** Optional list of custom genes (e.g. parsed from GFF3) to search when spec.gene is given. */
  customGenes?: CanonicalGeneModel[];
}

/**
 * Resolves a FigureSpec's gene/region into concrete coordinates + optional CanonicalGeneModel.
 * Throws a descriptive Error (with fuzzy gene typo suggestions) if invalid or unresolvable.
 */
export function resolveSpecRegionAndGene(
  spec: FigureSpec,
  options?: RenderFigureOptions
): { region: GenomicRegionSpec; gene?: CanonicalGeneModel } {
  let gene: CanonicalGeneModel | undefined = options?.gene;
  if (!gene && spec.gene) {
    gene = lookupCanonicalGene(spec.gene, spec.assembly, options?.customGenes);
    if (!gene && !spec.region) {
      const suggestions = suggestSimilarGenes(spec.gene, spec.assembly, 5, options?.customGenes);
      const hint = suggestions.length > 0 ? ` Did you mean: ${suggestions.join(', ')}?` : '';
      throw new Error(`Gene "${spec.gene}" not found in ${spec.assembly} canonical gene index.${hint}`);
    }
  }

  let region: GenomicRegionSpec | undefined;
  if (spec.region) {
    region = typeof spec.region === 'string' ? parseRegionString(spec.region) ?? undefined : spec.region;
  } else if (gene) {
    const pad = Math.max(500, Math.round((gene.end - gene.start) * 0.03));
    region = { contig: gene.contig, start: Math.max(1, gene.start - pad), end: gene.end + pad };
  }

  if (!region) {
    throw new Error('Could not resolve genomic region from FigureSpec.');
  }

  if (!gene) {
    gene = findGeneOverlappingRegion(region.contig, region.start, region.end, spec.assembly, options?.customGenes);
  }

  return { region, gene };
}

/**
 * Renders an Adobe Illustrator / Inkscape-clean publication SVG and structured RenderReport JSON.
 * Pure, deterministic, DOM-free — produces byte-identical output in browser, Node, and Bun.
 */
export function renderFigureSvg(
  rawSpec: FigureSpec,
  variants: CoreVariant[],
  options?: RenderFigureOptions
): RenderFigureResult {
  const val = validateFigureSpec(rawSpec);
  if (!val.ok || !val.spec) {
    throw new Error(`Invalid FigureSpec: ${val.errors.join('; ')}`);
  }
  const spec = val.spec;
  const { region, gene } = resolveSpecRegionAndGene(spec, options);

  // 1. Filter variants to genomic window (auto-normalizing "17" vs "chr17")
  const inWindow = variants.filter(
    (v) => contigsMatch(v.contig, region.contig) && v.pos >= region.start && v.pos <= region.end
  );

  // 2. Apply FigureSpec filters strictly (no silent bypass for pinned/highlighted IDs)
  const f = spec.filters;
  const csqFilters = f?.consequences && f.consequences.length > 0 ? f.consequences : null;
  const highlightSet = new Set((f?.highlightIds ?? []).map((s) => s.toLowerCase()));
  let excludedHighlights = 0;
  let excludedMissingAf = 0;

  const filtered = inWindow.filter((v) => {
    const hl = isHighlighted(v, highlightSet);
    let keep = true;
    if (f?.passOnly && v.filter !== 'PASS') {
      keep = false;
    }
    if (keep && f?.afMax !== undefined) {
      if (v.af === undefined || !Number.isFinite(v.af)) {
        excludedMissingAf++;
        keep = false;
      } else if (v.af > f.afMax) {
        keep = false;
      }
    }
    if (keep && csqFilters) {
      const cat = classifyCoreVariant(v);
      const soHay = `${v.vepSummary ?? ''} ${v.consequence ?? ''}`.toLowerCase();
      const matched = csqFilters.some((q) => {
        if (CATEGORY_SET.has(q)) return cat === q;
        return soHay.includes(q);
      });
      if (!matched) keep = false;
    }
    if (!keep && hl) excludedHighlights++;
    return keep;
  });

  // Deterministic sort by genomic position, then ref/alt (skip O(N log N) sort when already ordered)
  let isAlreadySorted = true;
  for (let i = 1; i < filtered.length; i++) {
    const a = filtered[i - 1];
    const b = filtered[i];
    if (
      a.pos > b.pos ||
      (a.pos === b.pos && (a.ref > b.ref || (a.ref === b.ref && a.alt > b.alt)))
    ) {
      isAlreadySorted = false;
      break;
    }
  }
  const plotted = isAlreadySorted
    ? filtered
    : [...filtered].sort(
        (a, b) =>
          a.pos - b.pos ||
          (a.ref < b.ref ? -1 : a.ref > b.ref ? 1 : a.alt < b.alt ? -1 : a.alt > b.alt ? 1 : 0)
      );

  // Classify every plotted variant ONCE (reused across legend, density, and lollipop)
  const plottedCats: VariantConsequenceCategory[] = new Array(plotted.length);
  const catCounts = new Map<VariantConsequenceCategory, number>();
  for (let i = 0; i < plotted.length; i++) {
    const c = classifyCoreVariant(plotted[i]);
    plottedCats[i] = c;
    catCounts.set(c, (catCounts.get(c) ?? 0) + 1);
  }

  // Determine lollipop sub-mode: Population AF vs. ProteinPaint/cBioPortal Site-Recurrence
  let afPositiveCount = 0;
  for (let i = 0; i < plotted.length; i++) {
    const afVal = plotted[i].af;
    if (afVal !== undefined && afVal > 0) afPositiveCount++;
  }
  const useRecurrenceLollipop =
    spec.layout.mode === 'lollipop' &&
    plotted.length > 0 &&
    afPositiveCount < Math.max(1, Math.ceil(plotted.length * 0.25));

  interface SiteGroup {
    pos: number;
    count: number;
    rep: CoreVariant;
    cat: VariantConsequenceCategory;
    hl: boolean;
  }
  const siteGroups: SiteGroup[] = [];
  if (useRecurrenceLollipop) {
    const byPos = new Map<number, Array<{ v: CoreVariant; cat: VariantConsequenceCategory }>>();
    for (let i = 0; i < plotted.length; i++) {
      const v = plotted[i];
      const entry = { v, cat: plottedCats[i] };
      const arr = byPos.get(v.pos);
      if (arr) arr.push(entry);
      else byPos.set(v.pos, [entry]);
    }
    for (const [pos, arr] of byPos.entries()) {
      const sorted = [...arr].sort((a, b) => {
        const ha = isHighlighted(a.v, highlightSet);
        const hb = isHighlighted(b.v, highlightSet);
        if (ha !== hb) return ha ? -1 : 1;
        return OKABE_ITO_PALETTE[a.cat].priority - OKABE_ITO_PALETTE[b.cat].priority;
      });
      const rep = sorted[0];
      siteGroups.push({
        pos,
        count: arr.length,
        rep: rep.v,
        cat: rep.cat,
        hl: sorted.some((item) => isHighlighted(item.v, highlightSet)),
      });
    }
    siteGroups.sort((a, b) => a.pos - b.pos);
  }

  // 3. Print-accurate physical geometry (exact mm -> pt viewBox so font-size="6".."8" is 6-8pt in Illustrator)
  const widthMm = spec.layout.widthMm;
  const widthPt = Number((widthMm * PT_PER_MM).toFixed(2));
  const compact = widthMm === 89;
  const padL = compact ? 32 : 40;
  const padR = compact ? 8 : 12;
  const plotW = widthPt - padL - padR;
  const regionSpan = Math.max(1, region.end - region.start);

  const titleText =
    spec.title ??
    (gene ? `${gene.symbol} (${gene.transcript}, ${spec.assembly})` : `${region.contig}:${region.start.toLocaleString('en-US')}-${region.end.toLocaleString('en-US')}`);
  const subtitleText =
    spec.subtitle ??
    (compact
      ? `${region.contig}:${region.start.toLocaleString('en-US')}–${region.end.toLocaleString('en-US')} · ${plotted.length.toLocaleString('en-US')} vars${
          f?.passOnly ? ' · PASS' : ''
        }${f?.afMax !== undefined ? ` · AF≤${f.afMax}` : ''}`
      : `${region.contig}:${region.start.toLocaleString('en-US')}–${region.end.toLocaleString('en-US')} · ${plotted.length.toLocaleString('en-US')} / ${inWindow.length.toLocaleString('en-US')} variants${
          f?.passOnly ? ' · PASS' : ''
        }${f?.afMax !== undefined ? ` · AF≤${f.afMax}` : ''}${spec.layout.intronScale === 'compressed' ? ' · Compressed introns' : ''}`);

  const headerH = 26;
  const exonTop = headerH + 4;
  const exonH = gene ? 30 : 0;
  const labelBandH = spec.layout.mode === 'lollipop' ? 26 : 10;
  const plotTop = exonTop + exonH + labelBandH + 4;
  const plotH = compact ? 92 : widthMm === 136 ? 112 : 124;
  const axisBottom = plotTop + plotH;
  const legendTop = axisBottom + 22;
  const legendH = compact ? 28 : 20;
  const totalPt = Number((legendTop + legendH + (spec.provenance ? 12 : 4)).toFixed(2));
  const heightMm = Number((totalPt / PT_PER_MM).toFixed(2));

  const mapper = buildCoordMapper(region.start, region.end, padL, plotW, spec.layout.intronScale, gene);
  const warnings: string[] = [];

  // 4. Build flat semantic layers (ZERO <clipPath>, ZERO CSS vars, ZERO rgba())
  const axesLines: string[] = [];
  const exonLines: string[] = [];
  const variantLines: string[] = [];
  const labelLines: string[] = [];
  const legendLines: string[] = [];

  // ── layer-axes ───────────────────────────────────────────────────────────────
  axesLines.push(`<rect x="0" y="0" width="${r2(widthPt)}" height="${r2(totalPt)}" fill="#FFFFFF"/>`);
  axesLines.push(
    `<text x="${r2(padL)}" y="12.00" font-size="8" font-weight="700" fill="#0F172A">${escXml(titleText)}</text>`
  );
  axesLines.push(
    `<text x="${r2(padL)}" y="21.50" font-size="6.5" fill="#475569">${escXml(subtitleText)}</text>`
  );

  // Compute y-axis scale & honest ticks (and single-pass stacked density bins)
  const DENSITY_CAT_ORDER: VariantConsequenceCategory[] = [
    'other',
    'benign',
    'synonymous',
    'vus',
    'missense',
    'likely_pathogenic',
    'plof',
    'pathogenic',
  ];
  const DENSITY_CAT_INDEX: Record<VariantConsequenceCategory, number> = {
    other: 0,
    benign: 1,
    synonymous: 2,
    vus: 3,
    missense: 4,
    likely_pathogenic: 5,
    plof: 6,
    pathogenic: 7,
  };
  let densityBins = 0;
  let densityStackCounts: Uint32Array | null = null;

  let maxYVal = 1;
  let yTicks: number[] = [];
  let yTitle = 'Variants / bin';

  if (spec.layout.mode === 'lollipop' && !useRecurrenceLollipop) {
    maxYVal = 6; // -log10(AF) from 0 (AF=1) to 6 (AF<=1e-6)
    yTicks = [0, 2, 4, 6];
    yTitle = 'Allele frequency';
  } else if (useRecurrenceLollipop) {
    maxYVal = Math.max(2, ...siteGroups.map((s) => s.count));
    const step = maxYVal <= 4 ? 1 : maxYVal <= 10 ? 2 : Math.ceil(maxYVal / 4);
    for (let t = 0; t < maxYVal; t += step) yTicks.push(t);
    if (yTicks[yTicks.length - 1] !== maxYVal) yTicks.push(maxYVal);
    yTitle = 'Alleles / site';
  } else {
    densityBins = compact ? 44 : widthMm === 136 ? 64 : 84;
    const binTotals = new Uint32Array(densityBins);
    densityStackCounts = new Uint32Array(densityBins * 8);
    const invPlotW = 1 / Math.max(1, plotW);
    for (let i = 0; i < plotted.length; i++) {
      const frac = Math.max(0, Math.min(0.999999, (mapper.mapX(plotted[i].pos) - padL) * invPlotW));
      const b = (frac * densityBins) | 0;
      binTotals[b]++;
      densityStackCounts[(b << 3) + DENSITY_CAT_INDEX[plottedCats[i]]]++;
    }
    let maxBin = 1;
    for (let b = 0; b < densityBins; b++) {
      if (binTotals[b] > maxBin) maxBin = binTotals[b];
    }
    maxYVal = maxBin;
    yTicks = [0, Math.ceil(maxYVal / 2), maxYVal];
    yTitle = 'Variants / bin';
  }

  // Horizontal gridlines & y-axis ticks
  const afTickLabels: Record<number, string> = { 0: '1', 2: '10⁻²', 4: '10⁻⁴', 6: '≤10⁻⁶' };
  for (const tv of yTicks) {
    const frac = tv / Math.max(1, maxYVal);
    const y = axisBottom - frac * plotH;
    axesLines.push(
      `<line x1="${r2(padL)}" y1="${r2(y)}" x2="${r2(padL + plotW)}" y2="${r2(y)}" stroke="#E2E8F0" stroke-width="0.5"/>`
    );
    const lbl =
      spec.layout.mode === 'lollipop' && !useRecurrenceLollipop
        ? (afTickLabels[tv] ?? `10⁻${tv}`)
        : String(tv);
    axesLines.push(
      `<text x="${r2(padL - 3.5)}" y="${r2(y + 2)}" font-size="6" fill="#475569" text-anchor="end">${escXml(lbl)}</text>`
    );
  }

  // Main X & Y axis lines
  axesLines.push(
    `<line x1="${r2(padL)}" y1="${r2(plotTop)}" x2="${r2(padL)}" y2="${r2(axisBottom)}" stroke="#334155" stroke-width="0.75"/>`
  );
  axesLines.push(
    `<line x1="${r2(padL)}" y1="${r2(axisBottom)}" x2="${r2(padL + plotW)}" y2="${r2(axisBottom)}" stroke="#334155" stroke-width="0.75"/>`
  );

  // Y-axis title (rotated editable text)
  axesLines.push(
    `<text x="9.00" y="${r2(plotTop + plotH / 2)}" font-size="6.5" font-weight="600" fill="#334155" text-anchor="middle" transform="rotate(-90 9.00 ${r2(plotTop + plotH / 2)})">${escXml(yTitle)}</text>`
  );

  // X-axis genomic coordinate ticks (span-aware; no orphan middle ticks in compressed mode)
  const tickCount = spec.layout.intronScale === 'compressed' ? 1 : compact ? 3 : 5;
  for (let t = 0; t <= tickCount; t++) {
    const frac = t / tickCount;
    const pos = Math.round(region.start + frac * regionSpan);
    const x = spec.layout.intronScale === 'compressed' ? padL + frac * plotW : mapper.mapX(pos);
    axesLines.push(
      `<line x1="${r2(x)}" y1="${r2(axisBottom)}" x2="${r2(x)}" y2="${r2(axisBottom + 3)}" stroke="#334155" stroke-width="0.6"/>`
    );
    const anchor = t === 0 ? 'start' : t === tickCount ? 'end' : 'middle';
    const labelStr = formatGenomicTick(pos, regionSpan);
    axesLines.push(
      `<text x="${r2(x)}" y="${r2(axisBottom + 10)}" font-size="6" fill="#475569" text-anchor="${anchor}">${escXml(labelStr)}</text>`
    );
  }
  const xAxisTitle =
    spec.layout.intronScale === 'compressed'
      ? `${region.contig} (${spec.assembly} · introns compressed)`
      : regionSpan < 5_000
        ? `${region.contig} position (bp · ${spec.assembly})`
        : `${region.contig} (${spec.assembly})`;
  axesLines.push(
    `<text x="${r2(padL + plotW / 2)}" y="${r2(axisBottom + 17)}" font-size="6.5" font-weight="600" fill="#334155" text-anchor="middle">${escXml(xAxisTitle)}</text>`
  );

  // ── layer-exons ──────────────────────────────────────────────────────────────
  let hasVisibleNmd = false;
  if (gene) {
    const trackMidY = exonTop + 15;
    exonLines.push(
      `<text x="${r2(padL)}" y="${r2(exonTop + 5)}" font-size="6.5" font-weight="700" fill="#0F172A">${escXml(gene.symbol)} (${escXml(gene.transcript)}, ${gene.strand === 1 ? '+' : '-'} strand)</text>`
    );
    // Transcript backbone
    const gX1 = mapper.mapX(Math.max(region.start, gene.start));
    const gX2 = mapper.mapX(Math.min(region.end, gene.end));
    exonLines.push(
      `<line x1="${r2(gX1)}" y1="${r2(trackMidY)}" x2="${r2(gX2)}" y2="${r2(trackMidY)}" stroke="#94A3B8" stroke-width="0.9"/>`
    );

    // Strand chevrons ONLY inside introns wide enough (>= 16 pt) so they never overlap exons or break marks
    const chevron = gene.strand === 1 ? '&gt;' : '&lt;';
    const stepPt = compact ? 20 : 26;
    for (const iv of mapper.intronSpans) {
      const ivW = iv.x2 - iv.x1;
      if (ivW < 16) continue;
      for (let cx = iv.x1 + 8; cx <= iv.x2 - 8; cx += stepPt) {
        exonLines.push(
          `<text x="${r2(cx)}" y="${r2(trackMidY + 2)}" font-size="5.5" fill="#94A3B8" text-anchor="middle">${chevron}</text>`
        );
      }
    }

    // 55bp + final exon NMD-escape highlight band
    for (const [ns, ne] of computeNmdEscapeIntervals(gene)) {
      if (ne < region.start || ns > region.end) continue;
      hasVisibleNmd = true;
      const nx1 = mapper.mapX(Math.max(region.start, ns));
      const nx2 = mapper.mapX(Math.min(region.end, ne));
      exonLines.push(
        `<rect x="${r2(nx1)}" y="${r2(trackMidY - 6.5)}" width="${r2(Math.max(1.5, nx2 - nx1))}" height="13.00" fill="#FDE68A" fill-opacity="0.55"/>`
      );
    }

    // Exons: CDS (100% height = 8pt) vs UTR (50% height = 4pt) + strand-aware Exon numbering
    const orderedExons = [...gene.exons].sort((a, b) => a[0] - b[0]);
    const totalExons = orderedExons.length;
    for (let idx = 0; idx < totalExons; idx++) {
      const [es, ee] = orderedExons[idx];
      if (ee < region.start || es > region.end) continue;
      const exonNum = gene.strand === 1 ? idx + 1 : totalExons - idx;
      let cdsLeft = Infinity;
      let cdsRight = -Infinity;
      for (const seg of splitExonUtrCds(es, ee, gene.cdsStart, gene.cdsEnd)) {
        const sx1 = mapper.mapX(Math.max(region.start, seg.start));
        const sx2 = mapper.mapX(Math.min(region.end, seg.end));
        const h = seg.isCds ? 8.0 : 4.0;
        const fill = seg.isCds ? '#1D4ED8' : '#93C5FD';
        if (seg.isCds) {
          cdsLeft = Math.min(cdsLeft, sx1);
          cdsRight = Math.max(cdsRight, sx2);
        }
        exonLines.push(
          `<rect x="${r2(sx1)}" y="${r2(trackMidY - h / 2)}" width="${r2(Math.max(0.8, sx2 - sx1))}" height="${r2(h)}" fill="${fill}" rx="0.5"/>`
        );
      }
      // Label exons that are visually wide enough (>= 16 pt inside CDS, or >= 11 pt just below)
      const cdsW = cdsRight - cdsLeft;
      if (cdsW >= 16) {
        exonLines.push(
          `<text x="${r2((cdsLeft + cdsRight) / 2)}" y="${r2(trackMidY + 1.8)}" font-size="5" font-weight="600" fill="#FFFFFF" text-anchor="middle">Ex${exonNum}</text>`
        );
      } else if (cdsW >= 10) {
        exonLines.push(
          `<text x="${r2((cdsLeft + cdsRight) / 2)}" y="${r2(trackMidY + 10.5)}" font-size="4.8" fill="#475569" text-anchor="middle">Ex${exonNum}</text>`
        );
      }
    }

    // Subtle compressed intron break marks (only when intron gap >= 6 pt)
    for (const bx of mapper.intronBreaks) {
      exonLines.push(
        `<line x1="${r2(bx - 1.2)}" y1="${r2(trackMidY + 2.8)}" x2="${r2(bx + 0.2)}" y2="${r2(trackMidY - 2.8)}" stroke="#94A3B8" stroke-width="0.5"/>`
      );
      exonLines.push(
        `<line x1="${r2(bx + 0.4)}" y1="${r2(trackMidY + 2.8)}" x2="${r2(bx + 1.8)}" y2="${r2(trackMidY - 2.8)}" stroke="#94A3B8" stroke-width="0.5"/>`
      );
    }
  }

  // ── layer-variants & layer-labels ────────────────────────────────────────────
  let labelsRequested = 0;
  let labelsPlaced = 0;
  let labelsDropped = 0;
  let drawnStemCount = plotted.length;

  if (spec.layout.mode === 'lollipop') {
    interface PlottedPoint {
      v: CoreVariant;
      x: number;
      y: number;
      cat: VariantConsequenceCategory;
      hl: boolean;
      count: number;
      radius: number;
    }
    const plottedPoints: PlottedPoint[] = [];

    if (useRecurrenceLollipop) {
      drawnStemCount = siteGroups.length;
      for (const s of siteGroups) {
        const x = mapper.mapX(s.pos);
        const y = axisBottom - (s.count / Math.max(1, maxYVal)) * (plotH - 6);
        const radius = s.hl
          ? Math.min(4.4, 2.8 + Math.sqrt(s.count - 1) * 0.6)
          : s.count === 1
            ? 1.6
            : Math.min(4.0, 2.1 + Math.sqrt(s.count - 1) * 0.65);
        plottedPoints.push({ v: s.rep, x, y, cat: s.cat, hl: s.hl, count: s.count, radius });
      }
    } else {
      for (let i = 0; i < plotted.length; i++) {
        const v = plotted[i];
        const cat = plottedCats[i];
        const hl = isHighlighted(v, highlightSet);
        const x = mapper.mapX(v.pos);
        const safeAf = v.af !== undefined && v.af > 0 ? Math.min(1, v.af) : 1e-6;
        const negLog = Math.min(6, Math.max(0, -Math.log10(safeAf)));
        const y = axisBottom - (negLog / 6) * (plotH - 4);
        const radius = hl ? 3.3 : cat === 'pathogenic' || cat === 'plof' ? 2.3 : 1.85;
        plottedPoints.push({ v, x, y, cat, hl, count: 1, radius });
      }
    }

    // Z-order: draw normal variants first (neutral thin gray stems, vivid Okabe-Ito heads),
    // then highlighted variants LAST on top so hotspots are never occluded
    const orderedDraw = [
      ...plottedPoints.filter((p) => !p.hl),
      ...plottedPoints.filter((p) => p.hl),
    ];
    for (const p of orderedDraw) {
      const color = OKABE_ITO_PALETTE[p.cat].color;
      const stemStroke = p.hl ? '#334155' : '#94A3B8';
      const stemW = p.hl ? '1.00' : '0.45';
      const stemOp = p.hl ? '1' : '0.75';
      const fillOp = !p.hl && useRecurrenceLollipop && p.count === 1 ? ' fill-opacity="0.85"' : '';
      variantLines.push(
        `<line x1="${r2(p.x)}" y1="${r2(axisBottom)}" x2="${r2(p.x)}" y2="${r2(p.y)}" stroke="${stemStroke}" stroke-width="${stemW}" stroke-opacity="${stemOp}"/>`
      );
      variantLines.push(
        `<circle cx="${r2(p.x)}" cy="${r2(p.y)}" r="${r2(p.radius)}" fill="${color}"${fillOp} stroke="${p.hl ? '#0F172A' : '#FFFFFF'}" stroke-width="${p.hl ? '1.05' : '0.40'}"/>`
      );
    }

    // 2-tier deterministic 1D label de-collision
    const defaultMax = compact ? 6 : widthMm === 136 ? 8 : 12;
    const maxLabels = spec.layout.maxLabels ?? defaultMax;
    const candidates = plottedPoints
      .filter((p) => p.hl || p.cat === 'pathogenic' || p.cat === 'likely_pathogenic' || p.cat === 'plof' || p.cat === 'missense')
      .sort((a, b) => {
        if (a.hl !== b.hl) return a.hl ? -1 : 1;
        if (useRecurrenceLollipop && a.count !== b.count) return b.count - a.count;
        const pa = OKABE_ITO_PALETTE[a.cat].priority;
        const pb = OKABE_ITO_PALETTE[b.cat].priority;
        if (pa !== pb) return pa - pb;
        const aAf = a.v.af !== undefined && Number.isFinite(a.v.af) ? a.v.af : Number.POSITIVE_INFINITY;
        const bAf = b.v.af !== undefined && Number.isFinite(b.v.af) ? b.v.af : Number.POSITIVE_INFINITY;
        if (aAf !== bAf) return aAf - bAf;
        return a.v.pos - b.v.pos;
      });

    labelsRequested =
      highlightSet.size > 0
        ? Math.max(candidates.filter((c) => c.hl).length, Math.min(candidates.length, maxLabels))
        : Math.min(candidates.length, maxLabels);

    const targetList = candidates.slice(0, maxLabels);
    const tierYs = [plotTop - 4.5, plotTop - 13.5];
    const placedByTier: Array<Array<{ left: number; right: number }>> = [[], []];

    for (const item of targetList) {
      const baseText = shortVariantLabel(item.v);
      const text = useRecurrenceLollipop && item.count > 1 ? `${baseText} (n=${item.count})` : baseText;
      const estW = Math.max(20, text.length * 3.15 + 4);
      const idealCenter = Math.max(padL + estW / 2, Math.min(padL + plotW - estW / 2, item.x));
      const offsets = [0, -estW * 0.4, estW * 0.4, -estW * 0.85, estW * 0.85];

      let chosenX: number | null = null;
      let chosenTier = 0;

      outer: for (let ti = 0; ti < tierYs.length; ti++) {
        for (const dx of offsets) {
          const cx = Math.max(padL + estW / 2, Math.min(padL + plotW - estW / 2, idealCenter + dx));
          const left = cx - estW / 2 - 2;
          const right = cx + estW / 2 + 2;
          const collides = placedByTier[ti].some((iv) => left < iv.right && right > iv.left);
          if (!collides) {
            chosenX = cx;
            chosenTier = ti;
            placedByTier[ti].push({ left, right });
            break outer;
          }
        }
      }

      if (chosenX === null) {
        labelsDropped++;
        continue;
      }

      labelsPlaced++;
      const labelY = tierYs[chosenTier];
      const color = OKABE_ITO_PALETTE[item.cat].color;
      labelLines.push(
        `<polyline points="${r2(item.x)},${r2(item.y - item.radius - 0.8)} ${r2(item.x)},${r2(labelY + 3.5)} ${r2(chosenX)},${r2(labelY + 1.4)}" fill="none" stroke="${color}" stroke-width="0.55" stroke-opacity="0.85"/>`
      );
      labelLines.push(
        `<text x="${r2(chosenX)}" y="${r2(labelY)}" font-size="5.8" font-weight="${item.hl ? '700' : '600'}" fill="#0F172A" text-anchor="middle">${escXml(text)}</text>`
      );
    }

    if (candidates.length > targetList.length && highlightSet.size > targetList.length) {
      labelsDropped += candidates.filter((c) => c.hl).length - targetList.filter((c) => c.hl).length;
    }
  } else {
    // Density stacked histogram mode (single-pass precomputed typed array, zero clutter even for 50,000+ variants!)
    const bins = densityBins || (compact ? 44 : widthMm === 136 ? 64 : 84);
    const binW = plotW / bins;
    const stackArr = densityStackCounts!;
    const invMaxY = 1 / Math.max(1, maxYVal);
    const barWStr = r2(Math.max(0.6, binW - 0.6));
    for (let b = 0; b < bins; b++) {
      let yCursor = axisBottom;
      const bxStr = r2(padL + b * binW + 0.3);
      const baseIdx = b << 3;
      for (let ci = 0; ci < 8; ci++) {
        const cnt = stackArr[baseIdx + ci];
        if (cnt === 0) continue;
        const bh = cnt * invMaxY * (plotH - 2);
        yCursor -= bh;
        variantLines.push(
          `<rect x="${bxStr}" y="${r2(yCursor)}" width="${barWStr}" height="${r2(bh)}" fill="${OKABE_ITO_PALETTE[DENSITY_CAT_ORDER[ci]].color}"/>`
        );
      }
    }

    // Place vertical markers for explicitly highlighted variants in density mode
    if (highlightSet.size > 0) {
      const hlVars = plotted.filter((v) => isHighlighted(v, highlightSet));
      labelsRequested = hlVars.length;
      const maxLabels = spec.layout.maxLabels ?? (compact ? 6 : 12);
      const placedIntervals: Array<{ left: number; right: number }> = [];
      for (const v of hlVars.slice(0, maxLabels)) {
        const x = mapper.mapX(v.pos);
        const text = shortVariantLabel(v);
        const estW = Math.max(22, text.length * 3.15 + 4);
        const cx = Math.max(padL + estW / 2, Math.min(padL + plotW - estW / 2, x));
        const left = cx - estW / 2 - 2;
        const right = cx + estW / 2 + 2;
        if (placedIntervals.some((iv) => left < iv.right && right > iv.left)) {
          labelsDropped++;
          continue;
        }
        placedIntervals.push({ left, right });
        labelsPlaced++;
        labelLines.push(
          `<line x1="${r2(x)}" y1="${r2(plotTop)}" x2="${r2(x)}" y2="${r2(axisBottom)}" stroke="#0F172A" stroke-width="0.65" stroke-dasharray="2,1.5"/>`
        );
        labelLines.push(
          `<text x="${r2(cx)}" y="${r2(plotTop - 2.5)}" font-size="6" font-weight="700" fill="#0F172A" text-anchor="middle">${escXml(text)}</text>`
        );
      }
      if (hlVars.length > maxLabels) labelsDropped += hlVars.length - maxLabels;
    }
  }

  // ── layer-legend ─────────────────────────────────────────────────────────────
  let lx = padL;
  let ly = legendTop + 7;
  let legendRows = 1;
  const legendItems: Array<{ label: string; color: string; opacity?: string }> = Array.from(
    catCounts.entries()
  )
    .sort((a, b) => OKABE_ITO_PALETTE[a[0]].priority - OKABE_ITO_PALETTE[b[0]].priority)
    .map(([cat, cnt]) => ({
      label: `${OKABE_ITO_PALETTE[cat].label} (${cnt.toLocaleString('en-US')})`,
      color: OKABE_ITO_PALETTE[cat].color,
    }));
  if (hasVisibleNmd) {
    legendItems.push({ label: 'NMD escape', color: '#FDE68A' });
  }

  for (const item of legendItems) {
    const itemW = 10 + item.label.length * 3.1 + 8;
    if (lx > padL && lx + itemW > widthPt - padR) {
      if (legendRows >= 2) break;
      lx = padL;
      ly += 10;
      legendRows++;
    }
    legendLines.push(
      `<rect x="${r2(lx)}" y="${r2(ly - 4.5)}" width="5.5" height="5.5" rx="1" fill="${item.color}"${item.label === 'NMD escape' ? ' stroke="#D97706" stroke-width="0.35"' : ''}/>`
    );
    legendLines.push(`<text x="${r2(lx + 8)}" y="${r2(ly)}" font-size="6" fill="#334155">${escXml(item.label)}</text>`);
    lx += itemW;
  }
  if (spec.provenance) {
    const provText = compact && spec.provenance.length > 62 ? `${spec.provenance.slice(0, 59)}...` : spec.provenance;
    legendLines.push(
      `<text x="${r2(padL)}" y="${r2(legendTop + legendH + 7)}" font-size="5.5" fill="#64748B">${escXml(provText)}</text>`
    );
  }

  // 5. Structured RenderReport warnings for humans & multimodal coding agents
  if (inWindow.length === 0) {
    warnings.push(
      `No variants found in ${region.contig}:${region.start}-${region.end}. Verify contig naming (e.g. "${region.contig}" vs "${region.contig.startsWith('chr') ? region.contig.slice(3) : `chr${region.contig}`}") and genome build (${spec.assembly}).`
    );
  } else if (plotted.length === 0) {
    if (f?.passOnly && inWindow.every((v) => !v.filter || v.filter === '.')) {
      warnings.push(
        `0 variants passed FILTER=PASS (all ${inWindow.length.toLocaleString('en-US')} variants in window have FILTER='.' unassessed). Disable passOnly to include unassessed records.`
      );
    } else {
      warnings.push(
        `${inWindow.length.toLocaleString('en-US')} variants exist in window, but 0 passed filters. Relax passOnly, afMax, or consequences.`
      );
    }
  }
  if (excludedHighlights > 0) {
    warnings.push(
      `${excludedHighlights} pinned/highlighted variant(s) excluded by active filters (passOnly/afMax/consequences). Relax filters to include them.`
    );
  }
  if (excludedMissingAf > 0 && f?.afMax !== undefined) {
    warnings.push(
      `${excludedMissingAf.toLocaleString('en-US')} variant(s) without AF were excluded by afMax ≤ ${f.afMax}.`
    );
  }
  if (spec.layout.mode === 'lollipop' && drawnStemCount > 150) {
    warnings.push(
      `Cluttered lollipop plot (${drawnStemCount.toLocaleString('en-US')} sites > 150). Tighten afMax (e.g. 0.0005), filter consequences (e.g. pathogenic/plof/missense), or switch to mode: "density".`
    );
  }
  if (labelsDropped > 0) {
    warnings.push(
      `${labelsDropped} label(s) dropped to prevent overlap (${labelsPlaced}/${labelsRequested} placed). Curate filters.highlightIds or increase layout.widthMm.`
    );
  }

  // Assemble flat, Illustrator/Inkscape-clean SVG (ZERO <clipPath>) without intermediate array copies
  const block = (id: string, lines: string[]): string =>
    lines.length > 0
      ? `  <g id="${id}">\n    ${lines.join('\n    ')}\n  </g>`
      : `  <g id="${id}">\n  </g>`;

  const svg =
    `<?xml version="1.0" encoding="UTF-8"?>\n` +
    `<svg xmlns="http://www.w3.org/2000/svg" width="${widthMm}mm" height="${heightMm}mm" viewBox="0 0 ${r2(widthPt)} ${r2(totalPt)}" font-family="Arial, Helvetica, sans-serif">\n` +
    `${block('layer-axes', axesLines)}\n` +
    `${block('layer-exons', exonLines)}\n` +
    `${block('layer-variants', variantLines)}\n` +
    `${block('layer-labels', labelLines)}\n` +
    `${block('layer-legend', legendLines)}\n` +
    `</svg>\n`;

  const report: RenderReport = {
    variantsInWindow: inWindow.length,
    variantsPlotted: plotted.length,
    labelsRequested,
    labelsPlaced,
    labelsDropped,
    warnings,
  };

  return {
    svg,
    report,
    resolvedRegion: region,
    resolvedGene: gene,
  };
}
