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

function fmtMb(pos: number): string {
  if (pos >= 1_000_000) return `${(pos / 1_000_000).toFixed(3)} Mb`;
  if (pos >= 1_000) return `${(pos / 1_000).toFixed(1)} kb`;
  return `${pos} bp`;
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
  const out: Array<[number, number]> = [];
  const clipToCds = (s: number, e: number): [number, number] | null => {
    const cs = gene.cdsStart !== undefined ? Math.max(s, gene.cdsStart) : s;
    const ce = gene.cdsEnd !== undefined ? Math.min(e, gene.cdsEnd) : e;
    return ce >= cs ? [cs, ce] : null;
  };
  const last = gene.exons[n - 1];
  out.push(clipToCds(last[0], last[1]) ?? last);
  if (n >= 2) {
    const penult = gene.exons[n - 2];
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
  if (intronScale !== 'compressed' || !gene || gene.exons.length < 2) {
    return {
      mapX: (pos: number) => padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW,
      intronBreaks: [],
    };
  }

  // Merge exons clipped to [regionStart, regionEnd] in ascending genomic order with 25 bp splice padding
  const rawExons = gene.exons
    .map(([s, e]) => [Math.max(regionStart, s - 25), Math.min(regionEnd, e + 25)] as [number, number])
    .filter(([s, e]) => e >= s)
    .sort((a, b) => a[0] - b[0]);

  if (rawExons.length < 2) {
    return {
      mapX: (pos: number) => padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW,
      intronBreaks: [],
    };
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

  // Build alternating segments (intron/flank vs exon) with compressed intron weights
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
    return {
      mapX: (pos: number) => padL + ((Math.max(regionStart, Math.min(regionEnd, pos)) - regionStart) / span) * plotW,
      intronBreaks: [],
    };
  }

  const totalExonBp = segs.reduce((acc, s) => acc + (s.isExon ? Math.max(1, s.gEnd - s.gStart) : 0), 0);
  const intronWidthEach = Math.min(plotW * 0.25 / intronCount, Math.max(3.5, plotW * 0.018));
  const totalIntronW = intronWidthEach * intronCount;
  const availExonW = Math.max(10, plotW - totalIntronW);

  let xCursor = padL;
  const intronBreaks: number[] = [];
  for (const seg of segs) {
    seg.xStart = xCursor;
    if (seg.isExon) {
      const w = (Math.max(1, seg.gEnd - seg.gStart) / Math.max(1, totalExonBp)) * availExonW;
      seg.xEnd = xCursor + w;
    } else {
      seg.xEnd = xCursor + intronWidthEach;
      if (seg.gEnd - seg.gStart > 500) {
        intronBreaks.push((seg.xStart + seg.xEnd) / 2);
      }
    }
    xCursor = seg.xEnd;
  }

  const mapX = (pos: number): number => {
    const p = Math.max(regionStart, Math.min(regionEnd, pos));
    for (const seg of segs) {
      if (p >= seg.gStart && p <= seg.gEnd) {
        const frac = (p - seg.gStart) / Math.max(1, seg.gEnd - seg.gStart);
        return seg.xStart + frac * (seg.xEnd - seg.xStart);
      }
    }
    return p <= regionStart ? padL : padL + plotW;
  };

  return { mapX, intronBreaks };
}

function isHighlighted(v: CoreVariant, highlightSet: Set<string>): boolean {
  if (highlightSet.size === 0) return false;
  if (v.id && highlightSet.has(v.id.toLowerCase())) return true;
  if (highlightSet.has(String(v.pos))) return true;
  const bare = v.contig.replace(/^chr/i, '').toLowerCase();
  if (highlightSet.has(`${bare}:${v.pos}`)) return true;
  if (highlightSet.has(`chr${bare}:${v.pos}`)) return true;
  if (highlightSet.has(`${bare}-${v.pos}-${v.ref.toLowerCase()}-${v.alt.toLowerCase()}`)) return true;
  if (v.hgvsp && highlightSet.has(v.hgvsp.toLowerCase())) return true;
  return false;
}

function shortVariantLabel(v: CoreVariant): string {
  if (v.hgvsp) return v.hgvsp;
  if (v.vepSummary) {
    const parts = v.vepSummary.split('|');
    if (parts[3]) return parts[3].replace(/^p\./, 'p.');
  }
  if (v.id && v.id !== '.' && v.id.startsWith('rs')) return v.id;
  const ref = v.ref.length > 4 ? `${v.ref.slice(0, 3)}…` : v.ref;
  const alt = v.alt.length > 4 ? `${v.alt.slice(0, 3)}…` : v.alt;
  return `${v.pos.toLocaleString()} ${ref}>${alt}`;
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

  // 2. Apply FigureSpec filters
  const f = spec.filters;
  const csqFilters = f?.consequences && f.consequences.length > 0 ? f.consequences : null;
  const highlightSet = new Set((f?.highlightIds ?? []).map((s) => s.toLowerCase()));

  const filtered = inWindow.filter((v) => {
    const hl = isHighlighted(v, highlightSet);
    if (hl) return true; // always keep explicitly highlighted variants
    if (f?.passOnly && v.filter && v.filter !== 'PASS' && v.filter !== '.') return false;
    if (f?.afMax !== undefined && Number.isFinite(v.af) && v.af > f.afMax) return false;
    if (csqFilters) {
      const cat = classifyCoreVariant(v);
      const hay = `${cat} ${v.clnsig ?? ''} ${v.vepSummary ?? ''} ${v.consequence ?? ''}`.toLowerCase();
      if (!csqFilters.some((q) => hay.includes(q))) return false;
    }
    return true;
  });

  // Deterministic sort by genomic position, then ref/alt
  const plotted = [...filtered].sort(
    (a, b) => a.pos - b.pos || a.ref.localeCompare(b.ref) || a.alt.localeCompare(b.alt)
  );

  // 3. Print-accurate physical geometry (exact mm -> pt viewBox so font-size="6".."8" is 6-8pt in Illustrator)
  const widthMm = spec.layout.widthMm;
  const widthPt = Number((widthMm * PT_PER_MM).toFixed(2));
  const compact = widthMm === 89;
  const padL = compact ? 30 : 38;
  const padR = compact ? 8 : 12;
  const plotW = widthPt - padL - padR;

  const titleText =
    spec.title ??
    (gene ? `${gene.symbol} (${gene.transcript}, ${spec.assembly})` : `${region.contig}:${region.start.toLocaleString()}-${region.end.toLocaleString()}`);
  const subtitleText =
    spec.subtitle ??
    (compact
      ? `${region.contig}:${region.start.toLocaleString()}–${region.end.toLocaleString()} · ${plotted.length.toLocaleString()} vars${
          f?.passOnly ? ' · PASS' : ''
        }${f?.afMax !== undefined ? ` · AF≤${f.afMax}` : ''}`
      : `${region.contig}:${region.start.toLocaleString()}–${region.end.toLocaleString()} · ${plotted.length.toLocaleString()} / ${inWindow.length.toLocaleString()} variants${
          f?.passOnly ? ' · PASS' : ''
        }${f?.afMax !== undefined ? ` · AF≤${f.afMax}` : ''}${spec.layout.intronScale === 'compressed' ? ' · Compressed introns' : ''}`);

  const headerH = 26;
  const exonTop = headerH + 4;
  const exonH = gene ? 28 : 0;
  const labelBandH = spec.layout.mode === 'lollipop' ? 22 : 10;
  const plotTop = exonTop + exonH + labelBandH + 4;
  const plotH = compact ? 92 : widthMm === 136 ? 112 : 124;
  const axisBottom = plotTop + plotH;
  const legendTop = axisBottom + 22;
  const legendH = compact ? 28 : 20;
  const totalPt = Number((legendTop + legendH + (spec.provenance ? 12 : 4)).toFixed(2));
  const heightMm = Number((totalPt / PT_PER_MM).toFixed(2));

  const mapper = buildCoordMapper(region.start, region.end, padL, plotW, spec.layout.intronScale, gene);
  const warnings: string[] = [];

  // Category tally for legend
  const catCounts = new Map<VariantConsequenceCategory, number>();
  for (const v of plotted) {
    const c = classifyCoreVariant(v);
    catCounts.set(c, (catCounts.get(c) ?? 0) + 1);
  }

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

  // Compute y-axis scale
  let maxYVal = 1;
  if (spec.layout.mode === 'lollipop') {
    maxYVal = 6; // -log10(AF) from 0 to 6
  } else {
    const bins = compact ? 44 : widthMm === 136 ? 64 : 84;
    const binTotals = new Array<number>(bins).fill(0);
    for (const v of plotted) {
      const frac = Math.max(0, Math.min(0.999999, (mapper.mapX(v.pos) - padL) / Math.max(1, plotW)));
      binTotals[Math.floor(frac * bins)]++;
    }
    maxYVal = Math.max(1, ...binTotals);
  }

  // Horizontal gridlines & y-axis ticks
  const yTicks = spec.layout.mode === 'lollipop' ? [0, 2, 4, 6] : [0, Math.ceil(maxYVal / 2), maxYVal];
  for (const tv of yTicks) {
    const frac = tv / Math.max(1, maxYVal);
    const y = axisBottom - frac * plotH;
    axesLines.push(
      `<line x1="${r2(padL)}" y1="${r2(y)}" x2="${r2(padL + plotW)}" y2="${r2(y)}" stroke="#E2E8F0" stroke-width="0.5"/>`
    );
    const lbl = spec.layout.mode === 'lollipop' ? (tv === 0 ? '1' : `1e-${tv}`) : String(tv);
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
  const yTitle = spec.layout.mode === 'lollipop' ? '-log10(AF)' : 'Variants / bin';
  axesLines.push(
    `<text x="9.00" y="${r2(plotTop + plotH / 2)}" font-size="6.5" font-weight="600" fill="#334155" text-anchor="middle" transform="rotate(-90 9.00 ${r2(plotTop + plotH / 2)})">${escXml(yTitle)}</text>`
  );

  // X-axis genomic coordinate ticks
  const tickCount = compact ? 3 : 5;
  for (let t = 0; t <= tickCount; t++) {
    const frac = t / tickCount;
    const pos = Math.round(region.start + frac * (region.end - region.start));
    const x = spec.layout.intronScale === 'compressed' ? padL + frac * plotW : mapper.mapX(pos);
    axesLines.push(
      `<line x1="${r2(x)}" y1="${r2(axisBottom)}" x2="${r2(x)}" y2="${r2(axisBottom + 3)}" stroke="#334155" stroke-width="0.6"/>`
    );
    const anchor = t === 0 ? 'start' : t === tickCount ? 'end' : 'middle';
    const labelStr =
      spec.layout.intronScale === 'compressed' && t > 0 && t < tickCount
        ? ''
        : fmtMb(pos);
    if (labelStr) {
      axesLines.push(
        `<text x="${r2(x)}" y="${r2(axisBottom + 10)}" font-size="6" fill="#475569" text-anchor="${anchor}">${escXml(labelStr)}</text>`
      );
    }
  }
  axesLines.push(
    `<text x="${r2(padL + plotW / 2)}" y="${r2(axisBottom + 17)}" font-size="6.5" font-weight="600" fill="#334155" text-anchor="middle">${escXml(region.contig)} (${spec.assembly})</text>`
  );

  // ── layer-exons ──────────────────────────────────────────────────────────────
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

    // Strand chevrons along introns (XML-escaped for strict XML parsers & Illustrator)
    const chevron = gene.strand === 1 ? '&gt;' : '&lt;';
    const stepPt = compact ? 18 : 24;
    for (let cx = gX1 + 10; cx < gX2 - 10; cx += stepPt) {
      exonLines.push(
        `<text x="${r2(cx)}" y="${r2(trackMidY + 2)}" font-size="5.5" fill="#94A3B8" text-anchor="middle">${chevron}</text>`
      );
    }

    // 55bp + final exon NMD-escape highlight band
    for (const [ns, ne] of computeNmdEscapeIntervals(gene)) {
      if (ne < region.start || ns > region.end) continue;
      const nx1 = mapper.mapX(Math.max(region.start, ns));
      const nx2 = mapper.mapX(Math.min(region.end, ne));
      exonLines.push(
        `<rect x="${r2(nx1)}" y="${r2(trackMidY - 6.5)}" width="${r2(Math.max(1.5, nx2 - nx1))}" height="13.00" fill="#FDE68A" fill-opacity="0.55"/>`
      );
    }

    // Exons: CDS (100% height = 8pt) vs UTR (50% height = 4pt)
    for (const [es, ee] of gene.exons) {
      if (ee < region.start || es > region.end) continue;
      for (const seg of splitExonUtrCds(es, ee, gene.cdsStart, gene.cdsEnd)) {
        const sx1 = mapper.mapX(Math.max(region.start, seg.start));
        const sx2 = mapper.mapX(Math.min(region.end, seg.end));
        const h = seg.isCds ? 8.0 : 4.0;
        const fill = seg.isCds ? '#1D4ED8' : '#93C5FD';
        exonLines.push(
          `<rect x="${r2(sx1)}" y="${r2(trackMidY - h / 2)}" width="${r2(Math.max(0.8, sx2 - sx1))}" height="${r2(h)}" fill="${fill}" rx="0.5"/>`
        );
      }
    }

    // Compressed intron break marks (//)
    for (const bx of mapper.intronBreaks) {
      exonLines.push(
        `<line x1="${r2(bx - 1.5)}" y1="${r2(trackMidY + 4)}" x2="${r2(bx + 0.5)}" y2="${r2(trackMidY - 4)}" stroke="#64748B" stroke-width="0.6"/>`
      );
      exonLines.push(
        `<line x1="${r2(bx + 0.5)}" y1="${r2(trackMidY + 4)}" x2="${r2(bx + 2.5)}" y2="${r2(trackMidY - 4)}" stroke="#64748B" stroke-width="0.6"/>`
      );
    }
  }

  // ── layer-variants & layer-labels ────────────────────────────────────────────
  let labelsRequested = 0;
  let labelsPlaced = 0;
  let labelsDropped = 0;

  if (spec.layout.mode === 'lollipop') {
    const plottedPoints: Array<{ v: CoreVariant; x: number; y: number; cat: VariantConsequenceCategory; hl: boolean }> = [];
    for (const v of plotted) {
      const cat = classifyCoreVariant(v);
      const hl = isHighlighted(v, highlightSet);
      const x = mapper.mapX(v.pos);
      const safeAf = v.af > 0 ? Math.min(1, v.af) : 1e-6;
      const negLog = Math.min(6, Math.max(0, -Math.log10(safeAf)));
      const y = axisBottom - (negLog / 6) * (plotH - 4);
      const color = OKABE_ITO_PALETTE[cat].color;
      const radius = hl ? 3.2 : cat === 'pathogenic' || cat === 'plof' ? 2.4 : 1.9;

      variantLines.push(
        `<line x1="${r2(x)}" y1="${r2(axisBottom)}" x2="${r2(x)}" y2="${r2(y)}" stroke="${color}" stroke-width="${hl ? '1.10' : '0.60'}" stroke-opacity="${hl ? '1' : '0.65'}"/>`
      );
      variantLines.push(
        `<circle cx="${r2(x)}" cy="${r2(y)}" r="${r2(radius)}" fill="${color}" stroke="${hl ? '#0F172A' : '#FFFFFF'}" stroke-width="${hl ? '0.90' : '0.40'}"/>`
      );
      plottedPoints.push({ v, x, y, cat, hl });
    }

    // Deterministic 1D label de-collision
    const defaultMax = compact ? 6 : widthMm === 136 ? 10 : 14;
    const maxLabels = spec.layout.maxLabels ?? defaultMax;
    const candidates = plottedPoints
      .filter((p) => p.hl || p.cat === 'pathogenic' || p.cat === 'likely_pathogenic' || p.cat === 'plof' || p.cat === 'missense')
      .sort((a, b) => {
        if (a.hl !== b.hl) return a.hl ? -1 : 1;
        const pa = OKABE_ITO_PALETTE[a.cat].priority;
        const pb = OKABE_ITO_PALETTE[b.cat].priority;
        if (pa !== pb) return pa - pb;
        return a.v.af - b.v.af || a.v.pos - b.v.pos;
      });

    // If user requested explicit highlights or there are candidates, track requested count
    labelsRequested = highlightSet.size > 0
      ? Math.max(candidates.filter((c) => c.hl).length, Math.min(candidates.length, maxLabels))
      : Math.min(candidates.length, maxLabels);

    const targetList = candidates.slice(0, maxLabels);
    const labelY = plotTop - 5;
    const placedIntervals: Array<{ left: number; right: number }> = [];

    // Place in priority order (highlights & pathogenic first), dropping any that collide cleanly
    for (const item of targetList) {
      const text = shortVariantLabel(item.v);
      const estW = Math.max(22, text.length * 3.4 + 4);
      const idealCenter = Math.max(padL + estW / 2, Math.min(padL + plotW - estW / 2, item.x));

      // Try ideal position, then small deterministic nudges left/right
      const offsets = [0, -estW * 0.45, estW * 0.45, -estW * 0.9, estW * 0.9];
      let chosenX: number | null = null;
      for (const dx of offsets) {
        const cx = Math.max(padL + estW / 2, Math.min(padL + plotW - estW / 2, idealCenter + dx));
        const left = cx - estW / 2 - 2;
        const right = cx + estW / 2 + 2;
        const collides = placedIntervals.some((iv) => left < iv.right && right > iv.left);
        if (!collides) {
          chosenX = cx;
          placedIntervals.push({ left, right });
          break;
        }
      }

      if (chosenX === null) {
        labelsDropped++;
        continue;
      }

      labelsPlaced++;
      const color = OKABE_ITO_PALETTE[item.cat].color;
      labelLines.push(
        `<polyline points="${r2(item.x)},${r2(item.y - 2.5)} ${r2(item.x)},${r2(labelY + 4)} ${r2(chosenX)},${r2(labelY + 1.5)}" fill="none" stroke="${color}" stroke-width="0.55" stroke-opacity="0.85"/>`
      );
      labelLines.push(
        `<text x="${r2(chosenX)}" y="${r2(labelY)}" font-size="6" font-weight="${item.hl ? '700' : '600'}" fill="#0F172A" text-anchor="middle">${escXml(text)}</text>`
      );
    }

    if (candidates.length > targetList.length && highlightSet.size > targetList.length) {
      labelsDropped += candidates.filter((c) => c.hl).length - targetList.filter((c) => c.hl).length;
    }
  } else {
    // Density stacked histogram mode (zero clutter even for 50,000+ variants!)
    const bins = compact ? 44 : widthMm === 136 ? 64 : 84;
    const binW = plotW / bins;
    const catOrder: VariantConsequenceCategory[] = [
      'other',
      'benign',
      'synonymous',
      'vus',
      'missense',
      'likely_pathogenic',
      'plof',
      'pathogenic',
    ];
    const stacks = Array.from({ length: bins }, () => new Map<VariantConsequenceCategory, number>());
    for (const v of plotted) {
      const cat = classifyCoreVariant(v);
      const frac = Math.max(0, Math.min(0.999999, (mapper.mapX(v.pos) - padL) / Math.max(1, plotW)));
      const b = Math.floor(frac * bins);
      stacks[b].set(cat, (stacks[b].get(cat) ?? 0) + 1);
    }
    for (let b = 0; b < bins; b++) {
      let yCursor = axisBottom;
      const bx = padL + b * binW;
      for (const cat of catOrder) {
        const cnt = stacks[b].get(cat) ?? 0;
        if (cnt === 0) continue;
        const bh = (cnt / Math.max(1, maxYVal)) * (plotH - 2);
        yCursor -= bh;
        variantLines.push(
          `<rect x="${r2(bx + 0.3)}" y="${r2(yCursor)}" width="${r2(Math.max(0.6, binW - 0.6))}" height="${r2(bh)}" fill="${OKABE_ITO_PALETTE[cat].color}"/>`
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
        const estW = Math.max(22, text.length * 3.4 + 4);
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
  const activeCats = Array.from(catCounts.entries()).sort(
    (a, b) => OKABE_ITO_PALETTE[a[0]].priority - OKABE_ITO_PALETTE[b[0]].priority
  );
  for (const [cat, cnt] of activeCats) {
    const meta = OKABE_ITO_PALETTE[cat];
    const itemLabel = `${meta.label} (${cnt.toLocaleString()})`;
    const itemW = 10 + itemLabel.length * 3.4 + 8;
    if (lx > padL && lx + itemW > widthPt - padR) {
      if (legendRows >= 2) break;
      lx = padL;
      ly += 10;
      legendRows++;
    }
    legendLines.push(`<rect x="${r2(lx)}" y="${r2(ly - 4.5)}" width="5.5" height="5.5" rx="1" fill="${meta.color}"/>`);
    legendLines.push(`<text x="${r2(lx + 8)}" y="${r2(ly)}" font-size="6" fill="#334155">${escXml(itemLabel)}</text>`);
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
    warnings.push(
      `${inWindow.length.toLocaleString()} variants exist in window, but 0 passed filters. Relax passOnly, afMax, or consequences.`
    );
  }
  if (spec.layout.mode === 'lollipop' && plotted.length > 500) {
    warnings.push(
      `Cluttered lollipop plot (${plotted.length.toLocaleString()} variants > 500). Tighten afMax (e.g. 0.005), filter consequences (e.g. pathogenic/plof/missense), or switch to mode: "density".`
    );
  }
  if (labelsDropped > 0) {
    warnings.push(
      `${labelsDropped} label(s) dropped to prevent overlap (${labelsPlaced}/${labelsRequested} placed). Curate filters.highlightIds or increase layout.widthMm.`
    );
  }

  // Assemble flat, Illustrator/Inkscape-clean SVG (ZERO <clipPath>)
  const svgParts: string[] = [
    `<?xml version="1.0" encoding="UTF-8"?>`,
    `<svg xmlns="http://www.w3.org/2000/svg" width="${widthMm}mm" height="${heightMm}mm" viewBox="0 0 ${r2(widthPt)} ${r2(totalPt)}" font-family="Arial, Helvetica, sans-serif">`,
    `  <g id="layer-axes">`,
    ...axesLines.map((l) => `    ${l}`),
    `  </g>`,
    `  <g id="layer-exons">`,
    ...exonLines.map((l) => `    ${l}`),
    `  </g>`,
    `  <g id="layer-variants">`,
    ...variantLines.map((l) => `    ${l}`),
    `  </g>`,
    `  <g id="layer-labels">`,
    ...labelLines.map((l) => `    ${l}`),
    `  </g>`,
    `  <g id="layer-legend">`,
    ...legendLines.map((l) => `    ${l}`),
    `  </g>`,
    `</svg>`,
  ];

  const report: RenderReport = {
    variantsInWindow: inWindow.length,
    variantsPlotted: plotted.length,
    labelsRequested,
    labelsPlaced,
    labelsDropped,
    warnings,
  };

  return {
    svg: svgParts.join('\n') + '\n',
    report,
    resolvedRegion: region,
    resolvedGene: gene,
  };
}
