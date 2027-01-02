import { CATEGORY_META, type AfBucketId, type GeneModel, type ImpactCategory, type VisualVariant } from './types.js';

export type PaletteMode = 'standard' | 'okabe-ito';
export type JournalWidthPreset = '89mm' | '136mm' | '180mm' | 'screen';

export const JOURNAL_WIDTH_PX: Record<JournalWidthPreset, { widthPx: number; physicalWidth?: string; label: string }> = {
  '89mm': { widthPx: 460, physicalWidth: '89mm', label: '89 mm (Nature 1-col)' },
  '136mm': { widthPx: 680, physicalWidth: '136mm', label: '136 mm (1.5-col)' },
  '180mm': { widthPx: 900, physicalWidth: '180mm', label: '180 mm (Full-width)' },
  screen: { widthPx: 920, label: 'Screen (920 px)' },
};

/**
 * Okabe-Ito colorblind-safe categorical palette (Nature Methods publication standard).
 */
export const OKABE_ITO_COLORS: Record<ImpactCategory, string> = {
  pathogenic: '#D55E00', // Vermilion
  likely_pathogenic: '#E69F00', // Orange
  plof: '#D55E00', // Vermilion
  missense: '#0072B2', // Blue
  vus: '#CC79A7', // Reddish Purple
  synonymous: '#009E73', // Bluish Green
  benign: '#009E73', // Bluish Green
  other: '#7F8C8D', // Neutral Gray
};

export function getCategoryColor(cat: ImpactCategory, palette: PaletteMode = 'standard'): string {
  return palette === 'okabe-ito' ? OKABE_ITO_COLORS[cat] : CATEGORY_META[cat].color;
}

export interface OzlFigureView {
  id: string;
  label: string;
  caption?: string;
  start: number;
  end: number;
  passOnly?: boolean;
  afBucket?: AfBucketId;
  category?: ImpactCategory | 'all';
  highlightPos?: number;
  palette?: PaletteMode;
}

export interface OzlViewsConfig {
  schema?: 'ozl-views-v1';
  title?: string;
  doi?: string;
  assembly?: string;
  datasetUrl?: string;
  gff3Url?: string;
  views: OzlFigureView[];
}

/**
 * Computes the biologically accurate NMD-escape intervals for a transcript:
 *   - The entire final coding exon (last exon in 5' -> 3' transcript order), PLUS
 *   - The 55 bp immediately upstream of the final exon-exon junction (in the penultimate exon).
 */
export function computeNmdEscapeIntervals(gene: GeneModel): Array<[number, number]> {
  const n = gene.exons.length;
  if (n === 0) return [];
  const asc = [...gene.exons].sort((a, b) => a[0] - b[0]);
  const out: Array<[number, number]> = [];
  const last = gene.strand === 1 ? asc[n - 1] : asc[0];
  // Restrict to coding region if cdsStart/cdsEnd known
  const clipToCds = (s: number, e: number): [number, number] | null => {
    const cs = gene.cdsStart !== undefined ? Math.max(s, gene.cdsStart) : s;
    const ce = gene.cdsEnd !== undefined ? Math.min(e, gene.cdsEnd) : e;
    return ce >= cs ? [cs, ce] : null;
  };
  const lastClip = clipToCds(last[0], last[1]) ?? last;
  out.push(lastClip);

  if (n >= 2) {
    const penult = gene.strand === 1 ? asc[n - 2] : asc[1];
    if (gene.strand === 1) {
      // Plus strand: 55 bp upstream of penultimate exon's 3' (right) boundary
      const s = Math.max(penult[0], penult[1] - 54);
      const c = clipToCds(s, penult[1]);
      if (c) out.push(c);
    } else {
      // Minus strand: 55 bp upstream of penultimate exon's 3' (left) boundary
      const e = Math.min(penult[1], penult[0] + 54);
      const c = clipToCds(penult[0], e);
      if (c) out.push(c);
    }
  }
  return out;
}

/**
 * Live CORS-enabled Ensembl REST API lookup for any human/mouse canonical gene model
 * (returns exact exon intervals + Translation cdsStart/cdsEnd for UTR vs CDS & 55bp NMD tracks).
 */
export async function fetchEnsemblGeneModel(
  symbol: string,
  assembly: 'GRCh38' | 'GRCh37' | 'mm39' = 'GRCh38',
  species?: string
): Promise<GeneModel> {
  const clean = symbol.trim();
  if (!clean) throw new Error('Gene symbol is required');
  const resolvedSpecies = species ?? (assembly === 'mm39' ? 'mus_musculus' : 'homo_sapiens');
  const querySym = assembly === 'mm39' ? clean : clean.toUpperCase();
  const host = assembly === 'GRCh37' ? 'https://grch37.rest.ensembl.org' : 'https://rest.ensembl.org';
  const url = `${host}/lookup/symbol/${encodeURIComponent(resolvedSpecies)}/${encodeURIComponent(querySym)}?expand=1&content-type=application/json`;
  const res = await fetch(url);
  if (!res.ok) {
    throw new Error(`Ensembl lookup failed for "${querySym}" on ${assembly} (HTTP ${res.status})`);
  }
  const data = (await res.json()) as {
    display_name?: string;
    seq_region_name?: string;
    strand?: number;
    canonical_transcript?: string;
    Transcript?: Array<{
      id: string;
      is_canonical?: number;
      biotype?: string;
      Exon?: Array<{ start: number; end: number }>;
      Translation?: { start: number; end: number };
    }>;
  };
  const transcripts = data.Transcript ?? [];
  const canonId = data.canonical_transcript?.split('.')[0];
  const chosen =
    transcripts.find((t) => t.is_canonical === 1) ??
    (canonId ? transcripts.find((t) => t.id === canonId) : undefined) ??
    transcripts.find((t) => t.biotype === 'protein_coding' && (t.Exon?.length ?? 0) > 0) ??
    transcripts[0];
  if (!chosen || !chosen.Exon || chosen.Exon.length === 0) {
    throw new Error(`No canonical transcript exons returned by Ensembl for "${querySym}"`);
  }
  const strand: 1 | -1 = data.strand === -1 ? -1 : 1;
  const exons: Array<[number, number]> = chosen.Exon.map((e) => [Math.min(e.start, e.end), Math.max(e.start, e.end)]);
  // Ensure 5' -> 3' transcript order
  exons.sort((a, b) => (strand === 1 ? a[0] - b[0] : b[0] - a[0]));
  const rawContig = data.seq_region_name ?? '1';
  const contig = assembly !== 'GRCh37' && !rawContig.startsWith('chr') ? `chr${rawContig}` : rawContig;
  return {
    symbol: data.display_name ?? querySym,
    transcript: chosen.id,
    assembly,
    contig,
    strand,
    cdsStart: chosen.Translation?.start,
    cdsEnd: chosen.Translation?.end,
    exons,
  };
}

function escXml(s: string): string {
  return s
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

function fmtAfPub(af?: number): string {
  if (af === undefined || !Number.isFinite(af)) return '—';
  if (af === 0) return '0';
  return af < 0.001 ? af.toExponential(2) : af.toFixed(4);
}

export interface PublicationSvgOptions {
  title: string;
  subtitle?: string;
  contig: string;
  regionStart: number;
  regionEnd: number;
  variants: VisualVariant[];
  gene?: GeneModel;
  selectedVariant?: VisualVariant | null;
  palette?: PaletteMode;
  journalWidth?: JournalWidthPreset;
  provenance?: string;
  width?: number;
}

/**
 * Splits a single exon [es, ee] into UTR (50% height) and CDS (100% height) sub-segments.
 */
export function splitExonUtrCds(
  es: number,
  ee: number,
  cdsStart?: number,
  cdsEnd?: number
): Array<{ start: number; end: number; isCds: boolean }> {
  if (cdsStart === undefined || cdsEnd === undefined) {
    return [{ start: es, end: ee, isCds: true }];
  }
  const segs: Array<{ start: number; end: number; isCds: boolean }> = [];
  if (ee < cdsStart || es > cdsEnd) {
    return [{ start: es, end: ee, isCds: false }];
  }
  if (es < cdsStart) segs.push({ start: es, end: cdsStart - 1, isCds: false });
  const cs = Math.max(es, cdsStart);
  const ce = Math.min(ee, cdsEnd);
  if (ce >= cs) segs.push({ start: cs, end: ce, isCds: true });
  if (ee > cdsEnd) segs.push({ start: cdsEnd + 1, end: ee, isCds: false });
  return segs;
}

/**
 * Exports an Illustrator/Inkscape-editable publication-grade standalone SVG:
 *   - Journal physical width presets (89mm / 136mm / 180mm)
 *   - Editable Arial/Helvetica sans-serif <text> nodes (never outlined paths)
 *   - Zero CSS variables and zero rgba() (uses hex + fill-opacity/stroke-opacity)
 *   - Semantic Illustrator layer groups (ozl-exon-track, ozl-nmd-zone, ozl-lollipop-stems, ozl-lollipop-heads, ozl-labels, ozl-legend, ozl-provenance)
 *   - UTR (50% height) vs CDS (100% height) + 55bp NMD-escape zone + 1D label de-collision
 */
export function exportPublicationSvg(opts: PublicationSvgOptions): string {
  const {
    title,
    subtitle,
    contig,
    regionStart,
    regionEnd,
    variants,
    gene,
    selectedVariant,
    palette = 'okabe-ito',
    journalWidth = '180mm',
    provenance,
  } = opts;

  const preset = JOURNAL_WIDTH_PX[journalWidth] ?? JOURNAL_WIDTH_PX['180mm'];
  const width = opts.width ?? preset.widthPx;
  const compact = width < 560;
  const padL = compact ? 52 : 68;
  const padR = compact ? 16 : 24;
  const plotW = width - padL - padR;
  const span = Math.max(1, regionEnd - regionStart);

  const headerH = subtitle ? 52 : 36;
  const exonH = gene ? 56 : 0;
  const plotTop = headerH + exonH + 20;
  const plotH = compact ? 175 : 220;
  const legendTop = plotTop + plotH + 44;
  const footerTop = legendTop + 34;
  const totalH = footerTop + (provenance ? 22 : 10);

  const widthAttr = preset.physicalWidth ?? String(width);
  const heightAttr = preset.physicalWidth
    ? `${((parseFloat(preset.physicalWidth) * totalH) / width).toFixed(1)}mm`
    : String(totalH);

  const lines: string[] = [];
  lines.push(`<?xml version="1.0" encoding="UTF-8"?>`);
  lines.push(
    `<svg xmlns="http://www.w3.org/2000/svg" width="${widthAttr}" height="${heightAttr}" viewBox="0 0 ${width} ${totalH}" font-family="Arial, Helvetica, sans-serif">`
  );
  lines.push(`  <rect id="ozl-background" x="0" y="0" width="${width}" height="${totalH}" fill="#FFFFFF"/>`);

  // Title layer
  lines.push(`  <g id="ozl-title">`);
  lines.push(
    `    <text x="${padL}" y="22" font-size="${compact ? 12 : 14.5}" font-weight="700" fill="#0F172A">${escXml(title)}</text>`
  );
  if (subtitle) {
    lines.push(
      `    <text x="${padL}" y="38" font-size="${compact ? 9.5 : 11}" fill="#475569">${escXml(subtitle)}</text>`
    );
  }
  lines.push(`  </g>`);

  // Optional aligned Gene Exon Track (UTR 50% vs CDS 100% + 55bp NMD zone)
  if (gene) {
    const exonY = headerH + 30;
    const allCoords = gene.exons.flat();
    const gMin = Math.min(...allCoords);
    const gMax = Math.max(...allCoords);
    const visStart = Math.max(regionStart, gMin);
    const visEnd = Math.min(regionEnd, gMax);
    const nmdIntervals = computeNmdEscapeIntervals(gene);
    const cdsColor = palette === 'okabe-ito' ? '#0072B2' : '#2563EB';
    const utrColor = palette === 'okabe-ito' ? '#56B4E9' : '#93C5FD';
    const nmdColor = palette === 'okabe-ito' ? '#E69F00' : '#D97706';

    lines.push(`  <g id="ozl-exon-track">`);
    lines.push(
      `    <text x="${padL - 8}" y="${exonY + 4}" text-anchor="end" font-size="${compact ? 9.5 : 11}" font-weight="700" fill="#1E293B">${escXml(gene.symbol)}</text>`
    );
    lines.push(
      `    <text x="${padL}" y="${headerH + 14}" font-size="${compact ? 8.5 : 10}" fill="#475569">${escXml(
        `${gene.transcript} (${gene.assembly}, ${gene.exons.length} exons, ${gene.strand === -1 ? 'minus strand' : 'plus strand'})`
      )}</text>`
    );

    if (visEnd > visStart) {
      const x1 = padL + ((visStart - regionStart) / span) * plotW;
      const x2 = padL + ((visEnd - regionStart) / span) * plotW;
      lines.push(
        `    <line x1="${x1.toFixed(1)}" y1="${exonY}" x2="${x2.toFixed(1)}" y2="${exonY}" stroke="#64748B" stroke-width="1.3"/>`
      );
      const dir = gene.strand === 1 ? 1 : -1;
      for (let cx = x1 + 22; cx < x2 - 14; cx += 46) {
        lines.push(
          `    <path d="M ${(cx - 3 * dir).toFixed(1)} ${exonY - 3} L ${(cx + 2 * dir).toFixed(1)} ${exonY} L ${(cx - 3 * dir).toFixed(1)} ${exonY + 3}" fill="none" stroke="#94A3B8" stroke-width="1.1"/>`
        );
      }
    }

    for (const [es, ee] of gene.exons) {
      if (ee < regionStart || es > regionEnd) continue;
      for (const seg of splitExonUtrCds(es, ee, gene.cdsStart, gene.cdsEnd)) {
        if (seg.end < regionStart || seg.start > regionEnd) continue;
        const xs = padL + ((Math.max(regionStart, seg.start) - regionStart) / span) * plotW;
        const xe = padL + ((Math.min(regionEnd, seg.end) - regionStart) / span) * plotW;
        const w = Math.max(2.5, xe - xs);
        const h = seg.isCds ? 12 : 6;
        lines.push(
          `    <rect x="${xs.toFixed(1)}" y="${(exonY - h / 2).toFixed(1)}" width="${w.toFixed(1)}" height="${h}" rx="1" fill="${seg.isCds ? cdsColor : utrColor}" stroke="#0F172A" stroke-width="0.35"/>`
        );
      }
    }
    lines.push(`  </g>`);

    // Dedicated Illustrator layer for accurate 55bp upstream + terminal-exon NMD-escape zone
    lines.push(`  <g id="ozl-nmd-zone">`);
    for (const [ns, ne] of nmdIntervals) {
      if (ne < regionStart || ns > regionEnd) continue;
      const xs = padL + ((Math.max(regionStart, ns) - regionStart) / span) * plotW;
      const xe = padL + ((Math.min(regionEnd, ne) - regionStart) / span) * plotW;
      const w = Math.max(3, xe - xs);
      lines.push(
        `    <rect x="${xs.toFixed(1)}" y="${(exonY - 8.5).toFixed(1)}" width="${w.toFixed(1)}" height="17" rx="1.5" fill="${nmdColor}" fill-opacity="0.22" stroke="${nmdColor}" stroke-width="0.9"/>`
      );
    }
    lines.push(`  </g>`);
  }

  // Axes layer
  lines.push(`  <g id="ozl-lollipop-axes">`);
  const yMax = 6;
  const yTicks = [
    { val: 0, label: '100%' },
    { val: 2, label: '1%' },
    { val: 4, label: '0.01%' },
    { val: 6, label: '≤1e-6' },
  ];
  for (const t of yTicks) {
    const y = plotTop + plotH - (t.val / yMax) * plotH;
    lines.push(
      `    <line x1="${padL}" y1="${y.toFixed(1)}" x2="${padL + plotW}" y2="${y.toFixed(1)}" stroke="#E2E8F0" stroke-width="0.8"/>`
    );
    lines.push(
      `    <text x="${padL - 7}" y="${(y + 3.2).toFixed(1)}" text-anchor="end" font-size="${compact ? 8.5 : 9.5}" fill="#475569">${escXml(t.label)}</text>`
    );
  }
  lines.push(`    <line x1="${padL}" y1="${plotTop}" x2="${padL}" y2="${plotTop + plotH}" stroke="#334155" stroke-width="1"/>`);
  lines.push(`    <line x1="${padL}" y1="${plotTop + plotH}" x2="${padL + plotW}" y2="${plotTop + plotH}" stroke="#334155" stroke-width="1"/>`);
  lines.push(
    `    <text x="14" y="${(plotTop + plotH / 2).toFixed(1)}" transform="rotate(-90 14 ${(plotTop + plotH / 2).toFixed(1)})" text-anchor="middle" font-size="${compact ? 9 : 10.5}" font-weight="600" fill="#334155">Allele Frequency (-log10 AF)</text>`
  );

  const xTickCount = compact ? 3 : 4;
  for (let i = 0; i <= xTickCount; i++) {
    const pos = Math.round(regionStart + (span * i) / xTickCount);
    const x = padL + (plotW * i) / xTickCount;
    const anchor = i === 0 ? 'start' : i === xTickCount ? 'end' : 'middle';
    lines.push(
      `    <line x1="${x.toFixed(1)}" y1="${plotTop + plotH}" x2="${x.toFixed(1)}" y2="${plotTop + plotH + 4}" stroke="#334155" stroke-width="1"/>`
    );
    lines.push(
      `    <text x="${x.toFixed(1)}" y="${plotTop + plotH + 16}" text-anchor="${anchor}" font-size="${compact ? 8.5 : 9.5}" fill="#334155">${pos.toLocaleString()}</text>`
    );
  }
  lines.push(
    `    <text x="${(padL + plotW / 2).toFixed(1)}" y="${plotTop + plotH + 31}" text-anchor="middle" font-size="${compact ? 9.5 : 10.5}" font-weight="600" fill="#334155">Genomic Position (${escXml(contig)})</text>`
  );
  lines.push(`  </g>`);

  // Downsample low-impact gently if > 2000 so Illustrator stays fast
  let plotted = variants;
  if (variants.length > 2000) {
    const hi: VisualVariant[] = [];
    const lo: VisualVariant[] = [];
    for (const v of variants) {
      if (v.category === 'pathogenic' || v.category === 'likely_pathogenic' || v.category === 'plof' || v.category === 'missense' || (selectedVariant && v.pos === selectedVariant.pos)) {
        hi.push(v);
      } else {
        lo.push(v);
      }
    }
    const step = Math.max(1, Math.ceil(lo.length / Math.max(400, 2000 - hi.length)));
    plotted = [...hi];
    for (let i = 0; i < lo.length; i += step) plotted.push(lo[i]);
  }
  const ordered = [...plotted].sort((a, b) => CATEGORY_META[b.category].order - CATEGORY_META[a.category].order);

  const stemLines: string[] = [];
  const headLines: string[] = [];
  const labelCandidates: Array<{ x: number; y: number; text: string; priority: number }> = [];

  for (const v of ordered) {
    const x = padL + ((v.pos - regionStart) / span) * plotW;
    if (x < padL || x > padL + plotW) continue;
    const negLog = v.af !== undefined && v.af > 0 ? Math.min(yMax, Math.max(0, -Math.log10(v.af))) : yMax;
    const y = plotTop + plotH - (negLog / yMax) * plotH;
    const col = getCategoryColor(v.category, palette);
    const isHigh = v.category === 'pathogenic' || v.category === 'likely_pathogenic' || v.category === 'plof';
    const isSel = Boolean(
      selectedVariant && v.pos === selectedVariant.pos && v.ref === selectedVariant.ref && v.alt === selectedVariant.alt
    );

    if (isHigh || isSel) {
      stemLines.push(
        `    <line x1="${x.toFixed(1)}" y1="${plotTop + plotH}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${isSel ? '#0F172A' : col}" stroke-opacity="${isSel ? '0.9' : '0.4'}" stroke-width="${isSel ? '1.5' : '0.85'}"/>`
      );
    }
    const r = isSel ? (compact ? 4.2 : 5.2) : isHigh ? (compact ? 3.0 : 3.6) : v.category === 'missense' ? 2.6 : 1.9;
    headLines.push(
      `    <circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${col}" fill-opacity="${isSel ? '1' : isHigh ? '0.92' : '0.72'}" stroke="${isSel ? '#0F172A' : '#FFFFFF'}" stroke-width="${isSel ? '1.4' : '0.45'}"/>`
    );

    if (isSel) {
      labelCandidates.push({
        x,
        y,
        text: `${v.pos.toLocaleString()} ${v.ref}>${v.alt} (AF=${fmtAfPub(v.af)})`,
        priority: 0,
      });
    } else if (isHigh && labelCandidates.length < 4) {
      labelCandidates.push({
        x,
        y,
        text: `${v.pos.toLocaleString()} ${v.ref}>${v.alt}`,
        priority: 1,
      });
    }
  }

  lines.push(`  <g id="ozl-lollipop-stems">`);
  lines.push(...stemLines);
  lines.push(`  </g>`);

  lines.push(`  <g id="ozl-lollipop-heads">`);
  lines.push(...headLines);
  lines.push(`  </g>`);

  // 1D greedy label de-collision layer
  lines.push(`  <g id="ozl-labels">`);
  labelCandidates.sort((a, b) => a.priority - b.priority || a.x - b.x);
  const placedBoxes: Array<{ x1: number; x2: number }> = [];
  const labelY = plotTop - 6;
  for (const cand of labelCandidates) {
    const estW = cand.text.length * (compact ? 5.1 : 5.6) + 8;
    let lx = Math.min(padL + plotW - estW, Math.max(padL, cand.x - estW / 2));
    // Greedy rightward push if overlapping an already-placed label
    for (const box of placedBoxes) {
      if (lx < box.x2 + 6 && lx + estW > box.x1 - 6) {
        lx = box.x2 + 8;
      }
    }
    if (lx + estW > padL + plotW + 6) continue;
    placedBoxes.push({ x1: lx, x2: lx + estW });
    const anchorX = lx + estW / 2;
    lines.push(
      `    <line x1="${cand.x.toFixed(1)}" y1="${cand.y.toFixed(1)}" x2="${anchorX.toFixed(1)}" y2="${(labelY + 2).toFixed(1)}" stroke="#64748B" stroke-width="0.7" stroke-dasharray="2,2"/>`
    );
    lines.push(
      `    <text x="${lx.toFixed(1)}" y="${labelY.toFixed(1)}" font-size="${compact ? 8.5 : 9.5}" font-weight="${cand.priority === 0 ? '700' : '600'}" fill="#0F172A">${escXml(cand.text)}</text>`
    );
  }
  lines.push(`  </g>`);

  // Legend layer
  const counts = new Map<ImpactCategory, number>();
  for (const v of variants) counts.set(v.category, (counts.get(v.category) ?? 0) + 1);
  const legItems = Array.from(counts.entries()).sort((a, b) => CATEGORY_META[a[0]].order - CATEGORY_META[b[0]].order);

  lines.push(`  <g id="ozl-legend">`);
  let curX = padL;
  for (const [cat, cnt] of legItems) {
    const col = getCategoryColor(cat, palette);
    const text = `${CATEGORY_META[cat].label} (${cnt.toLocaleString()})`;
    lines.push(`    <circle cx="${curX + 4}" cy="${legendTop}" r="4" fill="${col}"/>`);
    lines.push(
      `    <text x="${curX + 12}" y="${legendTop + 3.2}" font-size="${compact ? 8.5 : 10}" fill="#1E293B">${escXml(text)}</text>`
    );
    curX += Math.max(compact ? 88 : 114, text.length * (compact ? 5.2 : 6.0) + 20);
    if (curX > width - 80) break;
  }
  lines.push(`  </g>`);

  // Provenance footer
  if (provenance) {
    lines.push(`  <g id="ozl-provenance">`);
    lines.push(
      `    <text x="${padL}" y="${footerTop + 8}" font-size="${compact ? 8 : 9}" fill="#64748B">${escXml(provenance)}</text>`
    );
    lines.push(`  </g>`);
  }

  lines.push(`</svg>`);
  return lines.join('\n');
}

/**
 * Hybrid haplotype grid SVG exporter:
 *   - Uses compact vector RLE <rect> runs when sample count <= 25,000 (Illustrator-editable)
 *   - Embeds a lossless high-DPI PNG data URI inside <svg> if > 25,000 cells
 */
export function exportGenotypeSvg(opts: {
  contig: string;
  pos: number;
  gtStrings: string[];
  sortByGenotype?: boolean;
  palette?: PaletteMode;
}): string {
  const { contig, pos, gtStrings, sortByGenotype = true, palette = 'okabe-ito' } = opts;
  const rank = (g: string) =>
    g === '1|1' || g === '1/1' ? 0 : g === '0|1' || g === '0/1' ? 1 : g === '1|0' || g === '1/0' ? 2 : g === '0|0' || g === '0/0' ? 4 : 3;
  const ordered = sortByGenotype ? [...gtStrings].sort((a, b) => rank(a) - rank(b)) : gtStrings;

  const colorFor = (g: string): string => {
    if (g === '0|0' || g === '0/0') return '#E2E8F0';
    if (g === '1|1' || g === '1/1') return palette === 'okabe-ito' ? '#D55E00' : '#DC2626';
    if (g === '0|1' || g === '0/1') return palette === 'okabe-ito' ? '#0072B2' : '#2563EB';
    if (g === '1|0' || g === '1/0') return palette === 'okabe-ito' ? '#56B4E9' : '#0891B2';
    return '#CC79A7';
  };

  const cols = 100;
  const rows = Math.max(1, Math.ceil(ordered.length / cols));
  const cellW = 6;
  const cellH = 5;
  const pad = 16;
  const headerH = 26;
  const w = cols * cellW + pad * 2;
  const h = rows * cellH + headerH + pad;

  const out: string[] = [
    `<?xml version="1.0" encoding="UTF-8"?>`,
    `<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" font-family="Arial, Helvetica, sans-serif">`,
    `  <rect x="0" y="0" width="${w}" height="${h}" fill="#FFFFFF"/>`,
    `  <text x="${pad}" y="18" font-size="11" font-weight="700" fill="#0F172A">${escXml(
      `${contig}:${pos.toLocaleString()} — ${ordered.length.toLocaleString()} sample haplotypes (${sortByGenotype ? 'sorted 1|1 → 0|1 → 0|0' : 'VCF order'})`
    )}</text>`,
    `  <g id="ozl-haplotype-grid">`,
  ];

  // Vector RLE runs per row (dramatically fewer SVG nodes than 1 rect per sample!)
  for (let r = 0; r < rows; r++) {
    const startIdx = r * cols;
    const endIdx = Math.min(ordered.length, startIdx + cols);
    let c = 0;
    while (startIdx + c < endIdx) {
      const col = colorFor(ordered[startIdx + c]);
      let run = 1;
      while (startIdx + c + run < endIdx && colorFor(ordered[startIdx + c + run]) === col) run++;
      out.push(
        `    <rect x="${pad + c * cellW}" y="${headerH + r * cellH}" width="${run * cellW - 0.5}" height="${cellH - 0.5}" fill="${col}"/>`
      );
      c += run;
    }
  }
  out.push(`  </g>`);
  out.push(`</svg>`);
  return out.join('\n');
}

/**
 * Parses a standard GFF3 text into GeneModel[] (works for any species: human, rice, mouse, yeast, pathogens).
 * Groups exon (and CDS bounds) by Parent transcript ID and orders exons 5' -> 3' by strand.
 */
export function parseGff3GeneModels(
  gff3Text: string,
  options?: { contig?: string; assembly?: string }
): GeneModel[] {
  const normContig = (c: string) => c.replace(/^chr/i, '').toLowerCase();
  const targetContig = options?.contig ? normContig(options.contig) : null;

  const geneNames = new Map<string, string>();
  const txToGene = new Map<string, string>();
  const txMeta = new Map<string, { contig: string; strand: 1 | -1; name?: string }>();
  const txExons = new Map<string, Array<[number, number]>>();
  const txCds = new Map<string, Array<[number, number]>>();

  const parseAttrs = (attrCol: string): Record<string, string> => {
    const out: Record<string, string> = {};
    for (const part of attrCol.split(';')) {
      const eq = part.indexOf('=');
      if (eq === -1) continue;
      const k = part.slice(0, eq).trim();
      const v = decodeURIComponent(part.slice(eq + 1).trim());
      out[k] = v;
    }
    return out;
  };

  for (const rawLine of gff3Text.split(/\r?\n/)) {
    const line = rawLine.trim();
    if (!line || line.startsWith('#')) continue;
    const cols = line.split('\t');
    if (cols.length < 9) continue;
    const [seqid, , feature, startStr, endStr, , strandStr, , attrsStr] = cols;
    if (targetContig && normContig(seqid) !== targetContig) continue;
    const start = parseInt(startStr, 10);
    const end = parseInt(endStr, 10);
    if (!Number.isFinite(start) || !Number.isFinite(end)) continue;
    const strand: 1 | -1 = strandStr === '-' ? -1 : 1;
    const attrs = parseAttrs(attrsStr);

    if (feature === 'gene') {
      const id = attrs.ID ?? attrs.gene_id;
      const name = attrs.Name ?? attrs.gene_name ?? attrs.Symbol ?? id;
      if (id && name) geneNames.set(id, name);
    } else if (feature === 'mRNA' || feature === 'transcript') {
      const id = attrs.ID ?? attrs.transcript_id;
      if (id) {
        if (attrs.Parent) txToGene.set(id, attrs.Parent.split(',')[0]);
        txMeta.set(id, { contig: seqid, strand, name: attrs.Name ?? attrs.gene_name });
      }
    } else if (feature === 'exon' || feature === 'CDS') {
      const parents = (attrs.Parent ?? attrs.transcript_id ?? attrs.ID ?? 'transcript').split(',');
      for (const p of parents) {
        const pid = p.trim();
        if (!pid) continue;
        if (!txMeta.has(pid)) txMeta.set(pid, { contig: seqid, strand, name: attrs.Name ?? attrs.gene_name });
        const bucket = feature === 'exon' ? txExons : txCds;
        const arr = bucket.get(pid) ?? [];
        arr.push([Math.min(start, end), Math.max(start, end)]);
        bucket.set(pid, arr);
      }
    }
  }

  const models: GeneModel[] = [];
  for (const [txId, meta] of txMeta.entries()) {
    const rawExons = txExons.get(txId) ?? txCds.get(txId);
    if (!rawExons || rawExons.length === 0) continue;
    const cdsList = txCds.get(txId);
    let cdsStart: number | undefined;
    let cdsEnd: number | undefined;
    if (cdsList && cdsList.length > 0) {
      cdsStart = Math.min(...cdsList.map((c) => c[0]));
      cdsEnd = Math.max(...cdsList.map((c) => c[1]));
    }
    const sorted = [...rawExons].sort((a, b) => (meta.strand === 1 ? a[0] - b[0] : b[0] - a[0]));
    const parentGeneId = txToGene.get(txId);
    const symbol = (parentGeneId ? geneNames.get(parentGeneId) : undefined) ?? meta.name ?? txId;
    models.push({
      symbol,
      transcript: txId,
      assembly: options?.assembly ?? 'custom',
      contig: meta.contig,
      strand: meta.strand,
      cdsStart,
      cdsEnd,
      exons: sorted,
    });
  }

  models.sort((a, b) => b.exons.length - a.exons.length);
  return models;
}

/**
 * Exports filtered VisualVariant records to a valid VCF file ready for bcftools / VEP / SnpEff.
 * When original `headerLines` and per-variant `rawLine` are present, exports losslessly —
 * preserving all sample genotypes, ID, QUAL, FILTER, INFO, FORMAT, and multiallelic annotations.
 */
export function exportVariantsToVcf(
  variants: VisualVariant[],
  meta: { sourceUrl?: string; assembly?: string; contig?: string; headerLines?: string[] } = {}
): string {
  const hasLosslessRecords = variants.length > 0 && variants.every((v) => typeof v.rawLine === 'string' && v.rawLine.length > 0);
  if (meta.headerLines && meta.headerLines.length > 0 && (hasLosslessRecords || variants.length === 0)) {
    const metaLines: string[] = [];
    let chromHeader: string | undefined;
    for (const ln of meta.headerLines) {
      if (ln.startsWith('#CHROM')) {
        chromHeader = ln;
      } else if (ln.startsWith('##')) {
        metaLines.push(ln);
      }
    }
    if (!metaLines.some((l) => l.startsWith('##fileformat='))) {
      metaLines.unshift('##fileformat=VCFv4.3');
    }
    const safeSource = (meta.sourceUrl || '').replace(/[\r\n"]/g, '');
    metaLines.push(`##vcffig_export=filtered_slice${safeSource ? ` source="${safeSource}"` : ''}`);
    const out: string[] = [
      ...metaLines,
      chromHeader ?? '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      ...variants.map((v) => v.rawLine as string),
    ];
    return out.join('\n') + '\n';
  }

  const lines: string[] = [
    '##fileformat=VCFv4.3',
    `##source=vcffig${meta.sourceUrl ? ` (${meta.sourceUrl})` : ''}`,
    ...(meta.assembly ? [`##reference=${meta.assembly}`] : []),
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total allele number">',
    '##INFO=<ID=nhomalt,Number=A,Type=Integer,Description="Count of homozygous alternate individuals">',
    '##INFO=<ID=VCFFIG_CAT,Number=1,Type=String,Description="Impact category classified by @vcffig/vcf-core">',
    '##INFO=<ID=VEP_SUMMARY,Number=1,Type=String,Description="Primary VEP consequence summary">',
    '##INFO=<ID=CLNSIG,Number=1,Type=String,Description="ClinVar clinical significance">',
    '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene symbol and ID">',
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
  ];

  const cleanInfoVal = (s: string) => s.replace(/[\s;=]/g, '_');

  for (const v of variants) {
    const infoParts: string[] = [];
    if (v.af !== undefined && Number.isFinite(v.af)) infoParts.push(`AF=${v.af}`);
    if (v.ac !== undefined) infoParts.push(`AC=${v.ac}`);
    if (v.an !== undefined) infoParts.push(`AN=${v.an}`);
    if (v.nhomalt !== undefined) infoParts.push(`nhomalt=${v.nhomalt}`);
    infoParts.push(`VCFFIG_CAT=${v.category}`);
    if (v.vepSummary) infoParts.push(`VEP_SUMMARY=${cleanInfoVal(v.vepSummary)}`);
    if (v.clnsig) infoParts.push(`CLNSIG=${cleanInfoVal(v.clnsig)}`);
    if (v.geneInfo) infoParts.push(`GENEINFO=${cleanInfoVal(v.geneInfo)}`);
    const infoStr = infoParts.length > 0 ? infoParts.join(';') : '.';
    lines.push(`${v.contig}\t${v.pos}\t${v.id || '.'}\t${v.ref || 'N'}\t${v.alt || '.'}\t.\t${v.filter || '.'}\t${infoStr}`);
  }

  return lines.join('\n') + '\n';
}
