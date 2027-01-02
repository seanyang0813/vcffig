import {
  AF_BUCKETS,
  CATEGORY_META,
  parseVcfInfo,
  type AfBucketId,
  type GeneModel,
  type ImpactCategory,
  type VisualVariant,
} from './types.js';
import { computeNmdEscapeIntervals, getCategoryColor, splitExonUtrCds, type PaletteMode } from './paper-tools.js';

const SVG_NS = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(
  tag: K,
  attrs: Record<string, string | number> = {}
): SVGElementTagNameMap[K] {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    node.setAttribute(k, String(v));
  }
  return node;
}

function fmtAfShort(af?: number): string {
  if (af === undefined || !Number.isFinite(af)) return '—';
  if (af === 0) return '0';
  return af < 0.001 ? af.toExponential(2) : af.toFixed(4);
}

function fmtBp(pos: number): string {
  if (pos >= 1e6) return `${(pos / 1e6).toFixed(2)} Mb`;
  if (pos >= 1e3) return `${(pos / 1e3).toFixed(1)} kb`;
  return String(pos);
}

// ============================================================================
// 1. VariantLollipopTrack — Coordinate scatter/lollipop with drag-to-zoom brush
// ============================================================================
export interface LollipopOptions {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  selectedPos?: number | null;
  height?: number;
  palette?: PaletteMode;
  onSelectVariant?: (v: VisualVariant) => void;
  onBrushRange?: (start: number, end: number) => void;
}

export function renderVariantLollipop(container: HTMLElement, opts: LollipopOptions): void {
  const { variants, regionStart, regionEnd, selectedPos, height = 220, palette = 'standard', onSelectVariant, onBrushRange } = opts;
  container.innerHTML = '';
  container.style.position = 'relative';

  const width = Math.max(container.clientWidth || 760, 420);
  const padL = 52;
  const padR = 16;
  const padT = 18;
  const padB = 34;
  const plotW = width - padL - padR;
  const plotH = height - padT - padB;
  const span = Math.max(1, regionEnd - regionStart);

  const svg = el('svg', {
    viewBox: `0 0 ${width} ${height}`,
    width: '100%',
    height,
    style: 'display:block; user-select:none; cursor:crosshair; background:#ffffff;',
  });

  // Subtle horizontal gridlines for -log10(AF): 0 (AF=1), 2 (1%), 4 (0.01%), 6 (1e-6 / singleton)
  const yMax = 6;
  const yTicks = [
    { val: 0, label: '1' },
    { val: 2, label: '10⁻²' },
    { val: 4, label: '10⁻⁴' },
    { val: 6, label: '≤10⁻⁶' },
  ];
  for (const t of yTicks) {
    const y = padT + plotH - (t.val / yMax) * plotH;
    svg.appendChild(el('line', { x1: padL, x2: padL + plotW, y1: y, y2: y, stroke: '#f1f5f9', 'stroke-width': 1 }));
    const lbl = el('text', {
      x: padL - 6,
      y: y + 3.5,
      'text-anchor': 'end',
      fill: '#64748b',
      'font-size': 10,
      'font-family': 'ui-monospace, monospace',
    });
    lbl.textContent = t.label;
    svg.appendChild(lbl);
  }

  // Axis baseline
  svg.appendChild(
    el('line', { x1: padL, x2: padL + plotW, y1: padT + plotH, y2: padT + plotH, stroke: '#cbd5e1', 'stroke-width': 1 })
  );

  // X ticks (5 ticks)
  for (let i = 0; i <= 4; i++) {
    const pos = Math.round(regionStart + (span * i) / 4);
    const x = padL + (plotW * i) / 4;
    svg.appendChild(el('line', { x1: x, x2: x, y1: padT + plotH, y2: padT + plotH + 4, stroke: '#94a3b8' }));
    const lbl = el('text', {
      x,
      y: padT + plotH + 17,
      'text-anchor': i === 0 ? 'start' : i === 4 ? 'end' : 'middle',
      fill: '#475569',
      'font-size': 10,
      'font-family': 'ui-monospace, monospace',
    });
    lbl.textContent = pos.toLocaleString();
    svg.appendChild(lbl);
  }

  // Y-axis caption
  const yCap = el('text', {
    x: 12,
    y: padT + plotH / 2,
    transform: `rotate(-90 12 ${padT + plotH / 2})`,
    'text-anchor': 'middle',
    fill: '#64748b',
    'font-size': 10,
    'font-weight': 600,
  });
  yCap.textContent = 'Allele frequency';
  svg.appendChild(yCap);

  // Cap interactive dots to <= 1,200 representative points while ALWAYS preserving selected & high-impact
  const MAX_INTERACTIVE_DOTS = 1200;
  let plotted = variants;
  if (variants.length > MAX_INTERACTIVE_DOTS) {
    const selected: VisualVariant[] = [];
    const high: VisualVariant[] = [];
    const rest: VisualVariant[] = [];
    for (const v of variants) {
      if (selectedPos !== undefined && selectedPos !== null && v.pos === selectedPos) {
        selected.push(v);
      } else if (v.category === 'pathogenic' || v.category === 'likely_pathogenic' || v.category === 'plof') {
        high.push(v);
      } else {
        rest.push(v);
      }
    }
    const sampled: VisualVariant[] = [...selected];
    const highBudget = Math.max(200, MAX_INTERACTIVE_DOTS - sampled.length - 300);
    if (high.length <= highBudget) {
      for (const v of high) sampled.push(v);
    } else {
      const step = Math.ceil(high.length / highBudget);
      for (let i = 0; i < high.length; i += step) sampled.push(high[i]);
    }
    const restBudget = Math.max(200, MAX_INTERACTIVE_DOTS - sampled.length);
    if (rest.length <= restBudget) {
      for (const v of rest) sampled.push(v);
    } else {
      const step = Math.ceil(rest.length / restBudget);
      for (let i = 0; i < rest.length; i += step) sampled.push(rest[i]);
    }
    plotted = sampled;
  }

  // Tooltip overlay
  const tooltip = document.createElement('div');
  tooltip.style.cssText =
    'position:absolute; pointer-events:none; display:none; z-index:20; background:#0f172a; color:#f8fafc; ' +
    'padding:6px 10px; border-radius:6px; font-size:11.5px; line-height:1.4; box-shadow:0 4px 12px rgba(0,0,0,0.2); max-width:290px;';
  container.appendChild(tooltip);

  // Brush overlay rect
  const brushRect = el('rect', {
    x: 0,
    y: padT,
    width: 0,
    height: plotH,
    fill: 'rgba(37, 99, 235, 0.14)',
    stroke: '#2563eb',
    'stroke-width': 1,
    visibility: 'hidden',
  });
  svg.appendChild(brushRect);

  // Draw stems + circles (background low-impact first, high-impact & selected on top)
  const ordered = [...plotted].sort((a, b) => CATEGORY_META[b.category].order - CATEGORY_META[a.category].order);
  const gDots = el('g');
  const stemPathParts: string[] = [];
  const baseYStr = (padT + plotH).toFixed(1);
  const selStemLines: SVGElement[] = [];

  for (let i = 0; i < ordered.length; i++) {
    const v = ordered[i];
    const x = padL + ((v.pos - regionStart) / span) * plotW;
    if (x < padL - 2 || x > padL + plotW + 2) continue;
    const negLog = v.af !== undefined && v.af > 0 ? Math.min(yMax, Math.max(0, -Math.log10(v.af))) : yMax;
    const y = padT + plotH - (negLog / yMax) * plotH;
    const isHigh = v.category === 'pathogenic' || v.category === 'likely_pathogenic' || v.category === 'plof';
    const isSel = selectedPos !== undefined && selectedPos !== null && v.pos === selectedPos;

    const col = getCategoryColor(v.category, palette);
    if (isSel) {
      selStemLines.push(
        el('line', {
          x1: x,
          x2: x,
          y1: padT + plotH,
          y2: y,
          stroke: '#0f172a',
          'stroke-opacity': 0.95,
          'stroke-width': 1.8,
        })
      );
    } else if (isHigh) {
      stemPathParts.push(`M${x.toFixed(1)},${baseYStr}V${y.toFixed(1)}`);
    }

    const r = isSel ? 6 : isHigh ? 4.2 : v.category === 'missense' ? 3.2 : 2.3;
    const c = el('circle', {
      cx: x,
      cy: y,
      r,
      fill: col,
      'fill-opacity': isSel ? 1 : isHigh ? 0.92 : 0.65,
      stroke: isSel ? '#0f172a' : '#ffffff',
      'stroke-width': isSel ? 2 : 0.6,
      style: 'cursor:pointer;',
      'data-vidx': i,
    });
    gDots.appendChild(c);
  }

  if (stemPathParts.length > 0) {
    gDots.insertBefore(
      el('path', {
        d: stemPathParts.join(''),
        fill: 'none',
        stroke: '#94a3b8',
        'stroke-opacity': 0.6,
        'stroke-width': 0.75,
      }),
      gDots.firstChild
    );
  }
  for (const l of selStemLines) {
    gDots.insertBefore(l, gDots.firstChild);
  }

  // Event delegation: 3 listeners total on gDots instead of 3 * N closures
  const getVariantFromTarget = (target: EventTarget | null): VisualVariant | null => {
    const elem = target as Element | null;
    if (!elem || elem.tagName !== 'circle') return null;
    const idxAttr = elem.getAttribute('data-vidx');
    if (idxAttr === null) return null;
    const idx = parseInt(idxAttr, 10);
    return Number.isFinite(idx) && idx >= 0 && idx < ordered.length ? ordered[idx] : null;
  };

  gDots.addEventListener('mouseover', (ev) => {
    const v = getVariantFromTarget(ev.target);
    if (!v) return;
    const rect = container.getBoundingClientRect();
    const mx = (ev as MouseEvent).clientX - rect.left;
    const my = (ev as MouseEvent).clientY - rect.top;
    const hgvsLine = v.hgvsp ? ` · <strong style="color:#93c5fd">${v.hgvsp}</strong>` : '';
    const extra = v.clnsig
      ? `<br/><span style="color:#fca5a5">${v.clnsig}</span>${v.geneInfo ? ` · ${v.geneInfo}` : ''}`
      : v.vepSummary
      ? `<br/><span style="color:#fde68a">${v.vepSummary}</span>`
      : '';
    tooltip.innerHTML =
      `<strong>${v.contig}:${v.pos.toLocaleString()}</strong> ${v.ref}>${v.alt}${hgvsLine}<br/>` +
      `AF: <strong>${fmtAfShort(v.af)}</strong>${v.ac !== undefined ? ` · AC=${v.ac}` : ''}${v.nhomalt !== undefined ? ` · Hom=${v.nhomalt}` : ''}` +
      extra;
    tooltip.style.display = 'block';
    tooltip.style.left = `${Math.min(Math.max(8, mx + 12), rect.width - 280)}px`;
    tooltip.style.top = `${Math.max(4, my - 56)}px`;
  });
  gDots.addEventListener('mouseout', (ev) => {
    if ((ev.target as Element | null)?.tagName === 'circle') {
      tooltip.style.display = 'none';
    }
  });
  gDots.addEventListener('click', (ev) => {
    const v = getVariantFromTarget(ev.target);
    if (!v) return;
    ev.stopPropagation();
    onSelectVariant?.(v);
  });

  svg.appendChild(gDots);

  // Drag-to-zoom brush interaction (window listeners attached ONLY during active drag)
  if (onBrushRange) {
    let x0 = 0;
    const toLocalX = (clientX: number) => {
      const r = svg.getBoundingClientRect();
      const raw = ((clientX - r.left) / Math.max(1, r.width)) * width;
      return Math.min(padL + plotW, Math.max(padL, raw));
    };
    const onMove = (ev: MouseEvent) => {
      const x1 = toLocalX(ev.clientX);
      brushRect.setAttribute('x', String(Math.min(x0, x1)));
      brushRect.setAttribute('width', String(Math.abs(x1 - x0)));
    };
    const onUp = (ev: MouseEvent) => {
      window.removeEventListener('mousemove', onMove);
      window.removeEventListener('mouseup', onUp);
      const x1 = toLocalX(ev.clientX);
      brushRect.setAttribute('visibility', 'hidden');
      if (Math.abs(x1 - x0) >= 10) {
        const sPos = Math.round(regionStart + ((Math.min(x0, x1) - padL) / plotW) * span);
        const ePos = Math.round(regionStart + ((Math.max(x0, x1) - padL) / plotW) * span);
        if (ePos > sPos + 20) onBrushRange(sPos, ePos);
      }
    };
    svg.addEventListener('mousedown', (ev) => {
      if ((ev.target as Element).tagName === 'circle') return;
      x0 = toLocalX(ev.clientX);
      brushRect.setAttribute('x', String(x0));
      brushRect.setAttribute('width', '0');
      brushRect.setAttribute('visibility', 'visible');
      window.addEventListener('mousemove', onMove, { passive: true });
      window.addEventListener('mouseup', onUp);
    });
  }

  container.appendChild(svg);

  const hint = document.createElement('div');
  hint.style.cssText = 'font-size:11px; color:#64748b; display:flex; justify-content:space-between; margin-top:4px;';
  hint.innerHTML =
    `<span>Showing ${plotted.length.toLocaleString()} of ${variants.length.toLocaleString()} variants (${fmtBp(span)} window)</span>` +
    `<span>Drag horizontally to zoom · Click any dot to inspect</span>`;
  container.appendChild(hint);
}

// ============================================================================
// 2. VariantDensityBrush — 80-bin coordinate density bar track
// ============================================================================
export interface DensityOptions {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  height?: number;
  onBrushRange?: (start: number, end: number) => void;
}

export function renderDensityBrush(container: HTMLElement, opts: DensityOptions): void {
  const { variants, regionStart, regionEnd, height = 64, onBrushRange } = opts;
  container.innerHTML = '';
  const width = Math.max(container.clientWidth || 760, 360);
  const bins = 80;
  const counts = new Uint32Array(bins);
  const span = Math.max(1, regionEnd - regionStart);
  let maxC = 1;

  for (const v of variants) {
    const idx = Math.min(bins - 1, Math.max(0, Math.floor(((v.pos - regionStart) / span) * bins)));
    counts[idx]++;
    if (counts[idx] > maxC) maxC = counts[idx];
  }

  const svg = el('svg', {
    viewBox: `0 0 ${width} ${height}`,
    width: '100%',
    height,
    style: 'display:block; background:#f8fafc; border-radius:6px; cursor:pointer;',
  });
  const barW = width / bins;
  for (let i = 0; i < bins; i++) {
    const h = (counts[i] / maxC) * (height - 12);
    if (h <= 0) continue;
    const rect = el('rect', {
      x: i * barW + 0.5,
      y: height - h - 2,
      width: Math.max(1, barW - 1),
      height: h,
      fill: '#3b82f6',
      'fill-opacity': 0.72,
      rx: 1,
    });
    if (onBrushRange) {
      rect.addEventListener('click', () => {
        const bStart = Math.round(regionStart + (i / bins) * span);
        const bEnd = Math.round(regionStart + ((i + 1) / bins) * span);
        onBrushRange(bStart, Math.max(bStart + 500, bEnd));
      });
    }
    svg.appendChild(rect);
  }
  container.appendChild(svg);
}

// ============================================================================
// 3. AlleleFrequencySpectrum — Interactive clickable SFS histogram
// ============================================================================
export interface AfSpectrumOptions {
  variants: VisualVariant[];
  activeBucket: AfBucketId;
  onSelectBucket?: (bucket: AfBucketId) => void;
}

export function renderAfSpectrum(container: HTMLElement, opts: AfSpectrumOptions): void {
  const { variants, activeBucket, onSelectBucket } = opts;
  container.innerHTML = '';

  const counts = AF_BUCKETS.map((b) => ({
    ...b,
    count: variants.reduce((acc, v) => acc + (b.test(v) ? 1 : 0), 0),
  }));
  const maxC = Math.max(1, ...counts.map((c) => c.count));

  const wrap = document.createElement('div');
  wrap.style.cssText = 'display:grid; grid-template-columns:repeat(5, 1fr); gap:8px; align-items:end; height:128px; padding-top:8px;';

  for (const c of counts) {
    const isSel = activeBucket === c.id;
    const col = document.createElement('button');
    col.type = 'button';
    col.title = `${c.label}: ${c.count.toLocaleString()} variants (click to filter)`;
    col.style.cssText =
      'display:flex; flex-direction:column; align-items:center; justify-content:flex-end; height:100%; border:none; ' +
      `background:${isSel ? '#eff6ff' : 'transparent'}; border-radius:6px; padding:4px 2px; cursor:pointer; ` +
      `outline:${isSel ? '2px solid #2563eb' : 'none'};`;

    const num = document.createElement('div');
    num.style.cssText = 'font-size:11px; font-weight:700; font-family:ui-monospace, monospace; color:#0f172a; margin-bottom:4px;';
    num.textContent = c.count.toLocaleString();

    const barTrack = document.createElement('div');
    barTrack.style.cssText = 'width:100%; max-width:44px; height:72px; display:flex; align-items:flex-end;';
    const bar = document.createElement('div');
    const pct = Math.max(c.count > 0 ? 6 : 2, (c.count / maxC) * 100);
    bar.style.cssText =
      `width:100%; height:${pct}%; border-radius:4px 4px 0 0; ` +
      `background:${isSel ? '#2563eb' : '#60a5fa'}; transition:height 180ms ease;`;
    barTrack.appendChild(bar);

    const lbl = document.createElement('div');
    lbl.style.cssText = 'font-size:10.5px; color:#475569; margin-top:5px; font-weight:600; white-space:nowrap;';
    lbl.textContent = c.shortLabel;

    col.appendChild(num);
    col.appendChild(barTrack);
    col.appendChild(lbl);
    col.addEventListener('click', () => {
      onSelectBucket?.(isSel ? 'all' : c.id);
    });
    wrap.appendChild(col);
  }

  container.appendChild(wrap);
}

// ============================================================================
// 4. ConsequenceBreakdownBar — Interactive stacked proportion bar + pills
// ============================================================================
export interface ConsequenceBarOptions {
  variants: VisualVariant[];
  activeCategory: ImpactCategory | 'all';
  palette?: PaletteMode;
  onSelectCategory?: (cat: ImpactCategory | 'all') => void;
}

export function renderConsequenceBar(container: HTMLElement, opts: ConsequenceBarOptions): void {
  const { variants, activeCategory, palette = 'standard', onSelectCategory } = opts;
  container.innerHTML = '';

  const counts = new Map<ImpactCategory, number>();
  for (const v of variants) {
    counts.set(v.category, (counts.get(v.category) ?? 0) + 1);
  }
  const items = Array.from(counts.entries())
    .sort((a, b) => CATEGORY_META[a[0]].order - CATEGORY_META[b[0]].order)
    .map(([cat, count]) => ({ cat, count, ...CATEGORY_META[cat], color: getCategoryColor(cat, palette) }));
  const total = Math.max(1, variants.length);

  // Stacked horizontal bar
  const bar = document.createElement('div');
  bar.style.cssText =
    'display:flex; height:18px; width:100%; border-radius:99px; overflow:hidden; background:#f1f5f9; margin-bottom:12px;';
  for (const it of items) {
    const seg = document.createElement('div');
    const pct = (it.count / total) * 100;
    seg.title = `${it.label}: ${it.count.toLocaleString()} (${pct.toFixed(1)}%)`;
    seg.style.cssText =
      `width:${Math.max(1.2, pct)}%; background:${it.color}; cursor:pointer; ` +
      `opacity:${activeCategory === 'all' || activeCategory === it.cat ? 1 : 0.25};`;
    seg.addEventListener('click', () => onSelectCategory?.(activeCategory === it.cat ? 'all' : it.cat));
    bar.appendChild(seg);
  }
  container.appendChild(bar);

  // Clickable pills
  const pills = document.createElement('div');
  pills.style.cssText = 'display:flex; flex-wrap:wrap; gap:6px;';
  for (const it of items) {
    const isSel = activeCategory === it.cat;
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.style.cssText =
      'display:inline-flex; align-items:center; gap:6px; padding:4px 9px; border-radius:99px; font-size:11.5px; font-weight:600; cursor:pointer; ' +
      `border:${isSel ? `2px solid ${it.color}` : '1px solid #cbd5e1'}; background:${isSel ? '#f8fafc' : '#ffffff'}; color:#0f172a;`;
    btn.innerHTML =
      `<span style="width:8px; height:8px; border-radius:50%; background:${it.color}; display:inline-block;"></span>` +
      `<span>${it.label}</span>` +
      `<span style="font-family:ui-monospace, monospace; color:#475569">${it.count.toLocaleString()}</span>`;
    btn.addEventListener('click', () => onSelectCategory?.(isSel ? 'all' : it.cat));
    pills.appendChild(btn);
  }
  container.appendChild(pills);
}

// ============================================================================
// 5. AncestryComparisonChart — gnomAD AFR/AMR/EAS/NFE/SAS horizontal bars
// ============================================================================
const ANCESTRY_POPS: Array<{ key: 'AFR' | 'AMR' | 'EAS' | 'NFE' | 'SAS'; name: string; color: string }> = [
  { key: 'AFR', name: 'African / African American (AFR)', color: '#7c3aed' },
  { key: 'AMR', name: 'Admixed American (AMR)', color: '#ea580c' },
  { key: 'EAS', name: 'East Asian (EAS)', color: '#059669' },
  { key: 'NFE', name: 'Non-Finnish European (NFE)', color: '#2563eb' },
  { key: 'SAS', name: 'South Asian (SAS)', color: '#db2777' },
];

export function renderAncestryComparison(container: HTMLElement, variant: VisualVariant): void {
  container.innerHTML = '';
  const anc = variant.ancestryAf;
  if (!anc) {
    container.innerHTML = '<div style="font-size:12px; color:#64748b;">No ancestry AF columns in this dataset.</div>';
    return;
  }
  const vals = ANCESTRY_POPS.map((p) => ({ ...p, val: anc[p.key] ?? 0 }));
  const maxVal = Math.max(1e-6, ...vals.map((v) => v.val));

  // Highlight if non-NFE ancestry is >= 5x higher than NFE (classic European-blind clinical insight!)
  const nfe = anc.NFE ?? 0;
  const maxPop = vals.reduce((a, b) => (b.val > a.val ? b : a), vals[0]);
  const isEnriched = maxPop.key !== 'NFE' && maxPop.val > 0 && (nfe === 0 || maxPop.val / nfe >= 5);

  if (isEnriched) {
    const callout = document.createElement('div');
    callout.style.cssText =
      'margin-bottom:8px; padding:5px 9px; border-radius:6px; background:#f5f3ff; border:1px solid #ddd6fe; color:#5b21b6; font-size:11.5px; font-weight:600;';
    callout.textContent = `Ancestry-enriched in ${maxPop.key} (${fmtAfShort(maxPop.val)} vs NFE ${fmtAfShort(nfe)})`;
    container.appendChild(callout);
  }

  for (const row of vals) {
    const r = document.createElement('div');
    r.style.cssText = 'margin-bottom:6px;';
    const pct = row.val > 0 ? Math.max(3, (row.val / maxVal) * 100) : 0;
    r.innerHTML =
      `<div style="display:flex; justify-content:space-between; font-size:11.5px; margin-bottom:2px;">` +
      `<span style="color:#334155; font-weight:500;">${row.name}</span>` +
      `<span style="font-family:ui-monospace, monospace; font-weight:700; color:#0f172a;">${fmtAfShort(row.val)}</span>` +
      `</div>` +
      `<div style="height:8px; background:#f1f5f9; border-radius:99px; overflow:hidden;">` +
      `<div style="width:${pct}%; height:100%; background:${row.color}; border-radius:99px;"></div>` +
      `</div>`;
    container.appendChild(r);
  }
}

// ============================================================================
// 6. GenotypeHaplotypeStrip — High-density Canvas barcode of all 2,504 samples
// ============================================================================
export interface GenotypeCanvasOptions {
  gtStrings: string[];
  sampleNames: string[];
  pos: number;
  contig: string;
  /** Default true: clusters 1|1 -> 0|1/1|0 -> other -> 0|0 like IGV's "Sort by genotype". */
  sortByGenotype?: boolean;
}

function gtSortRank(g: string): number {
  if (g === '1|1' || g === '1/1') return 0;
  if (g === '0|1' || g === '0/1') return 1;
  if (g === '1|0' || g === '1/0') return 2;
  if (g === '0|0' || g === '0/0') return 4;
  return 3; // missing / multiallelic / non-diploid
}

export function renderGenotypeCanvas(container: HTMLElement, opts: GenotypeCanvasOptions): void {
  const { gtStrings, sampleNames, pos, contig } = opts;
  let sortedMode = opts.sortByGenotype ?? true;

  let homRef = 0;
  let het = 0;
  let homAlt = 0;
  let other = 0;
  for (const g of gtStrings) {
    if (g === '0|0' || g === '0/0') homRef++;
    else if (g === '0|1' || g === '1|0' || g === '0/1' || g === '1/0') het++;
    else if (g === '1|1' || g === '1/1') homAlt++;
    else other++;
  }

  function paint() {
    container.innerHTML = '';

    const order = new Int32Array(gtStrings.length);
    for (let i = 0; i < gtStrings.length; i++) order[i] = i;
    if (sortedMode) {
      order.sort((a, b) => gtSortRank(gtStrings[a]) - gtSortRank(gtStrings[b]) || a - b);
    }

    const hdr = document.createElement('div');
    hdr.style.cssText = 'display:flex; flex-wrap:wrap; gap:12px; font-size:12px; margin-bottom:8px; align-items:center;';
    const summarySpan = document.createElement('div');
    summarySpan.style.cssText = 'display:flex; flex-wrap:wrap; gap:12px; align-items:center;';
    summarySpan.innerHTML =
      `<strong>${contig}:${pos.toLocaleString()} (${gtStrings.length.toLocaleString()} samples)</strong>` +
      `<span><span style="display:inline-block;width:9px;height:9px;background:#dc2626;margin-right:4px;"></span>1|1: <strong>${homAlt.toLocaleString()}</strong></span>` +
      `<span><span style="display:inline-block;width:9px;height:9px;background:#2563eb;margin-right:4px;"></span>0|1 / 1|0: <strong>${het.toLocaleString()}</strong></span>` +
      `<span><span style="display:inline-block;width:9px;height:9px;background:#e2e8f0;border:1px solid #cbd5e1;margin-right:4px;"></span>0|0: <strong>${homRef.toLocaleString()}</strong></span>` +
      (other > 0 ? `<span>Other: <strong>${other}</strong></span>` : '');
    hdr.appendChild(summarySpan);

    const sortBtn = document.createElement('button');
    sortBtn.type = 'button';
    sortBtn.textContent = sortedMode ? 'Sorted: Genotype (1|1 → 0|1 → 0|0)' : 'Sorted: VCF Sample Order';
    sortBtn.title = 'Toggle IGV-style genotype clustering vs original VCF sample order';
    sortBtn.style.cssText =
      'margin-left:auto; padding:3px 9px; border-radius:6px; font-size:11.5px; font-weight:600; cursor:pointer; ' +
      `border:1px solid ${sortedMode ? '#2563eb' : '#cbd5e1'}; background:${sortedMode ? '#eff6ff' : '#ffffff'}; color:${sortedMode ? '#1d4ed8' : '#334155'};`;
    sortBtn.addEventListener('click', () => {
      sortedMode = !sortedMode;
      paint();
    });
    hdr.appendChild(sortBtn);
    container.appendChild(hdr);

    // 2D grid canvas (e.g. 100 columns x 26 rows for 2,504 samples)
    const cols = 100;
    const rows = Math.max(1, Math.ceil(gtStrings.length / cols));
    const cellW = 7;
    const cellH = 6;
    const canvas = document.createElement('canvas');
    canvas.width = cols * cellW;
    canvas.height = rows * cellH;
    canvas.style.cssText = 'width:100%; max-width:720px; height:auto; display:block; border:1px solid #cbd5e1; border-radius:6px; cursor:crosshair;';

    const ctx = canvas.getContext('2d');
    if (ctx) {
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      for (let slot = 0; slot < order.length; slot++) {
        const g = gtStrings[order[slot]];
        const r = Math.floor(slot / cols);
        const c = slot % cols;
        if (g === '0|0' || g === '0/0') ctx.fillStyle = '#e2e8f0';
        else if (g === '0|1' || g === '0/1') ctx.fillStyle = '#2563eb';
        else if (g === '1|0' || g === '1/0') ctx.fillStyle = '#0891b2';
        else if (g === '1|1' || g === '1/1') ctx.fillStyle = '#dc2626';
        else ctx.fillStyle = '#a855f7';
        ctx.fillRect(c * cellW + 0.5, r * cellH + 0.5, cellW - 1, cellH - 1);
      }
    }

    const hoverLine = document.createElement('div');
    hoverLine.style.cssText = 'font-size:11.5px; font-family:ui-monospace, monospace; color:#475569; margin-top:6px; min-height:16px;';
    hoverLine.textContent = 'Hover any cell in the haplotype grid to inspect exact sample ID & genotype';

    canvas.addEventListener('mousemove', (ev) => {
      const rect = canvas.getBoundingClientRect();
      const cx = Math.floor((((ev.clientX - rect.left) / Math.max(1, rect.width)) * canvas.width) / cellW);
      const cy = Math.floor((((ev.clientY - rect.top) / Math.max(1, rect.height)) * canvas.height) / cellH);
      const slot = cy * cols + cx;
      if (slot >= 0 && slot < order.length) {
        const origIdx = order[slot];
        hoverLine.textContent = `Sample #${origIdx + 1}: ${sampleNames[origIdx] ?? `S${origIdx}`}  →  GT = ${gtStrings[origIdx]}`;
      }
    });

    container.appendChild(canvas);
    container.appendChild(hoverLine);
  }

  paint();
}

// ============================================================================
// 7. GeneExonTrack — Aligned transcript exon/intron structure (padL=52, padR=16)
// ============================================================================
export interface ExonTrackOptions {
  gene: GeneModel;
  regionStart: number;
  regionEnd: number;
  height?: number;
  onSelectExon?: (start: number, end: number, exonNumber: number) => void;
}

export function renderExonTrack(container: HTMLElement, opts: ExonTrackOptions): void {
  const { gene, regionStart, regionEnd, height = 46, onSelectExon } = opts;
  container.innerHTML = '';
  container.style.position = 'relative';

  const width = Math.max(container.clientWidth || 760, 420);
  const padL = 52;
  const padR = 16;
  const plotW = width - padL - padR;
  const span = Math.max(1, regionEnd - regionStart);
  const midY = 25;

  const svg = el('svg', {
    viewBox: `0 0 ${width} ${height}`,
    width: '100%',
    height,
    style: 'display:block; user-select:none; background:#f8fafc; border-radius:6px;',
  });

  // Left label
  const lbl = el('text', {
    x: padL - 6,
    y: midY + 3.5,
    'text-anchor': 'end',
    fill: '#1e3a8a',
    'font-size': 10.5,
    'font-weight': 700,
    'font-family': 'ui-monospace, monospace',
  });
  lbl.textContent = gene.symbol;
  svg.appendChild(lbl);

  // Compute gene span inside current view
  const allCoords = gene.exons.flat();
  const gMin = Math.min(...allCoords);
  const gMax = Math.max(...allCoords);
  const visStart = Math.max(regionStart, gMin);
  const visEnd = Math.min(regionEnd, gMax);

  if (visEnd > visStart) {
    const x1 = padL + ((visStart - regionStart) / span) * plotW;
    const x2 = padL + ((visEnd - regionStart) / span) * plotW;
    // Intron backbone
    svg.appendChild(el('line', { x1, x2, y1: midY, y2: midY, stroke: '#64748b', 'stroke-width': 1.5 }));
    // Directional strand chevrons along intron line
    const step = 42;
    for (let cx = x1 + 20; cx < x2 - 14; cx += step) {
      const dir = gene.strand === 1 ? 1 : -1;
      const d = `M ${cx - 3 * dir} ${midY - 3} L ${cx + 2 * dir} ${midY} L ${cx - 3 * dir} ${midY + 3}`;
      svg.appendChild(el('path', { d, fill: 'none', stroke: '#94a3b8', 'stroke-width': 1.2 }));
    }
  }

  // Top metadata caption
  const hasCdsBounds = gene.cdsStart !== undefined && gene.cdsEnd !== undefined;
  const cap = el('text', {
    x: padL,
    y: 11,
    fill: '#475569',
    'font-size': 10,
    'font-family': 'ui-monospace, monospace',
  });
  cap.textContent = `${gene.transcript} (${gene.assembly}, ${gene.exons.length} exons, ${gene.strand === -1 ? '← minus strand' : 'plus strand →'})${
    hasCdsBounds ? ' · Tall=CDS, Half=UTR' : ''
  } · Amber band = 55 bp + final-exon NMD-escape zone · Click exon to zoom`;
  svg.appendChild(cap);

  // Accurate 55 bp upstream of final exon-exon junction + terminal coding exon NMD-escape band
  const nmdIntervals = computeNmdEscapeIntervals(gene);
  for (const [ns, ne] of nmdIntervals) {
    if (ne < regionStart || ns > regionEnd) continue;
    const nx1 = padL + ((Math.max(regionStart, ns) - regionStart) / span) * plotW;
    const nx2 = padL + ((Math.min(regionEnd, ne) - regionStart) / span) * plotW;
    const nw = Math.max(5, nx2 - nx1);
    const nmdBand = el('rect', {
      x: nx1 - (nw > nx2 - nx1 ? (nw - (nx2 - nx1)) / 2 : 0),
      y: midY - 11,
      width: nw,
      height: 22,
      rx: 3,
      fill: '#f59e0b',
      'fill-opacity': 0.22,
      stroke: '#d97706',
      'stroke-width': 0.9,
      'stroke-dasharray': '2,2',
    });
    const titleNode = el('title');
    titleNode.textContent = `NMD-escape zone (55 bp upstream of final exon-exon junction + final coding exon): ${ns.toLocaleString()}–${ne.toLocaleString()}`;
    nmdBand.appendChild(titleNode);
    svg.appendChild(nmdBand);
  }

  const tooltip = document.createElement('div');
  tooltip.style.cssText =
    'position:absolute; pointer-events:none; display:none; z-index:20; background:#0f172a; color:#f8fafc; ' +
    'padding:4px 8px; border-radius:5px; font-size:11px; white-space:nowrap; box-shadow:0 3px 10px rgba(0,0,0,0.2);';
  container.appendChild(tooltip);

  const totalExons = gene.exons.length;
  for (let i = 0; i < totalExons; i++) {
    const [es, ee] = gene.exons[i];
    if (ee < regionStart || es > regionEnd) continue;
    const exonNum = i + 1;
    const isLastExon = i === totalExons - 1;
    const overlapsNmd = nmdIntervals.some(([ns, ne]) => ee >= ns && es <= ne);
    const segs = splitExonUtrCds(es, ee, gene.cdsStart, gene.cdsEnd);
    const hasCds = segs.some((s) => s.isCds);
    const hasUtr = segs.some((s) => !s.isCds);
    const segSummary = hasCds && hasUtr ? 'CDS+UTR' : hasCds ? 'CDS' : 'UTR';

    const grp = el('g', { style: 'cursor:pointer;' });
    for (const seg of segs) {
      if (seg.end < regionStart || seg.start > regionEnd) continue;
      const sx1 = padL + ((Math.max(regionStart, seg.start) - regionStart) / span) * plotW;
      const sx2 = padL + ((Math.min(regionEnd, seg.end) - regionStart) / span) * plotW;
      const sw = Math.max(seg.isCds ? 4 : 3, sx2 - sx1);
      const h = seg.isCds ? 14 : 7;
      const fill = isLastExon
        ? seg.isCds
          ? '#d97706'
          : '#fcd34d'
        : seg.isCds
        ? '#2563eb'
        : '#93c5fd';
      const stroke = isLastExon
        ? '#92400e'
        : seg.isCds
        ? '#1e40af'
        : '#3b82f6';
      grp.appendChild(
        el('rect', {
          x: sx1 - (sw > sx2 - sx1 ? (sw - (sx2 - sx1)) / 2 : 0),
          y: midY - h / 2,
          width: sw,
          height: h,
          rx: seg.isCds ? 2 : 1,
          fill,
          stroke,
          'stroke-width': 0.8,
        })
      );
    }

    grp.addEventListener('mouseenter', (ev) => {
      const r = container.getBoundingClientRect();
      tooltip.textContent = `Exon ${exonNum}/${totalExons} (${segSummary}): ${es.toLocaleString()}–${ee.toLocaleString()} (${(ee - es + 1).toLocaleString()} bp)${
        isLastExon
          ? ' · Last exon (NMD escape)'
          : overlapsNmd
          ? ' · Contains 55 bp NMD-escape boundary'
          : ''
      }`;
      tooltip.style.display = 'block';
      tooltip.style.left = `${Math.min(Math.max(8, (ev as MouseEvent).clientX - r.left + 10), r.width - 300)}px`;
      tooltip.style.top = '2px';
    });
    grp.addEventListener('mouseleave', () => {
      tooltip.style.display = 'none';
    });
    grp.addEventListener('click', () => {
      onSelectExon?.(es, ee, exonNum);
    });
    svg.appendChild(grp);
  }

  container.appendChild(svg);
}

// ============================================================================
// 8. ClinvarOverlayTrack — Aligned Pathogenic/LP ClinVar pin track (padL=52)
// ============================================================================
export interface ClinvarOverlayOptions {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  height?: number;
  onSelectVariant?: (v: VisualVariant) => void;
}

export function renderClinvarOverlayTrack(container: HTMLElement, opts: ClinvarOverlayOptions): void {
  const { variants, regionStart, regionEnd, height = 34, onSelectVariant } = opts;
  container.innerHTML = '';
  container.style.position = 'relative';

  const width = Math.max(container.clientWidth || 760, 420);
  const padL = 52;
  const padR = 16;
  const plotW = width - padL - padR;
  const span = Math.max(1, regionEnd - regionStart);

  const pathVars = variants.filter((v) => v.category === 'pathogenic' || v.category === 'likely_pathogenic');

  const svg = el('svg', {
    viewBox: `0 0 ${width} ${height}`,
    width: '100%',
    height,
    style: 'display:block; user-select:none; background:#fef2f2; border:1px solid #fecaca; border-radius:6px;',
  });

  const lbl = el('text', {
    x: padL - 6,
    y: 21,
    'text-anchor': 'end',
    fill: '#991b1b',
    'font-size': 10,
    'font-weight': 700,
    'font-family': 'ui-monospace, monospace',
  });
  lbl.textContent = 'ClinVar';
  svg.appendChild(lbl);

  svg.appendChild(el('line', { x1: padL, x2: padL + plotW, y1: 18, y2: 18, stroke: '#fca5a5', 'stroke-width': 1 }));

  const cap = el('text', {
    x: padL + 2,
    y: 10,
    fill: '#991b1b',
    'font-size': 9.5,
    'font-weight': 600,
  });
  cap.textContent = `ClinVar Pathogenic / Likely Pathogenic overlay (${pathVars.length.toLocaleString()} clinical hits aligned to window)`;
  svg.appendChild(cap);

  const tooltip = document.createElement('div');
  tooltip.style.cssText =
    'position:absolute; pointer-events:none; display:none; z-index:20; background:#7f1d1d; color:#fef2f2; ' +
    'padding:4px 8px; border-radius:5px; font-size:11px; max-width:290px; box-shadow:0 3px 10px rgba(0,0,0,0.2);';
  container.appendChild(tooltip);

  // Cap rendered diamonds gently while spanning full locus
  const step = Math.max(1, Math.ceil(pathVars.length / 800));
  for (let i = 0; i < pathVars.length; i += step) {
    const v = pathVars[i];
    const x = padL + ((v.pos - regionStart) / span) * plotW;
    if (x < padL - 2 || x > padL + plotW + 2) continue;
    const cy = 22;
    const diamond = el('polygon', {
      points: `${x},${cy - 4.5} ${x + 4},${cy} ${x},${cy + 4.5} ${x - 4},${cy}`,
      fill: v.category === 'pathogenic' ? '#dc2626' : '#ea580c',
      'fill-opacity': 0.85,
      stroke: '#ffffff',
      'stroke-width': 0.5,
      style: 'cursor:pointer;',
    });
    diamond.addEventListener('mouseenter', (ev) => {
      const r = container.getBoundingClientRect();
      tooltip.innerHTML = `<strong>${v.contig}:${v.pos.toLocaleString()}</strong> ${v.ref}>${v.alt} · ${v.clnsig ?? 'Pathogenic'}${
        v.clndn ? `<br/>${v.clndn}` : ''
      }`;
      tooltip.style.display = 'block';
      tooltip.style.left = `${Math.min(Math.max(8, (ev as MouseEvent).clientX - r.left + 10), r.width - 280)}px`;
      tooltip.style.top = '0px';
    });
    diamond.addEventListener('mouseleave', () => {
      tooltip.style.display = 'none';
    });
    diamond.addEventListener('click', () => onSelectVariant?.(v));
    svg.appendChild(diamond);
  }

  container.appendChild(svg);
}

// ============================================================================
// 9. ParsedInfoPanel — Clean categorized Key-Value INFO inspector + raw toggle
// ============================================================================
export function renderParsedInfoTable(container: HTMLElement, rawInfo: string): void {
  let showRaw = false;

  function paint() {
    container.innerHTML = '';
    const groups = parseVcfInfo(rawInfo);
    const totalKeys =
      groups.clinical.length + groups.predictions.length + groups.qc.length + groups.other.length;

    const top = document.createElement('div');
    top.style.cssText = 'display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; font-size:12px;';
    const title = document.createElement('span');
    title.style.cssText = 'font-weight:700; color:#0f172a;';
    title.textContent = `Parsed VCF INFO (${totalKeys} annotations)`;
    top.appendChild(title);

    const rawBtn = document.createElement('button');
    rawBtn.type = 'button';
    rawBtn.textContent = showRaw ? 'View Parsed Groups' : 'View Raw INFO';
    rawBtn.style.cssText =
      'padding:2px 8px; border-radius:5px; border:1px solid #cbd5e1; background:#ffffff; color:#334155; font-size:11px; font-weight:600; cursor:pointer;';
    rawBtn.addEventListener('click', () => {
      showRaw = !showRaw;
      paint();
    });
    top.appendChild(rawBtn);
    container.appendChild(top);

    if (showRaw) {
      const rawBox = document.createElement('div');
      rawBox.style.cssText =
        'max-height:150px; overflow:auto; padding:8px; border-radius:6px; background:#f8fafc; border:1px solid #e2e8f0; ' +
        'font-family:ui-monospace, monospace; font-size:11px; word-break:break-all; color:#334155;';
      rawBox.textContent = rawInfo;
      container.appendChild(rawBox);
      return;
    }

    const sections: Array<{ label: string; color: string; bg: string; rows: Array<[string, string]> }> = [
      { label: 'Clinical & Population Frequencies', color: '#1d4ed8', bg: '#eff6ff', rows: groups.clinical },
      { label: 'In-Silico & Functional Predictions', color: '#7c3aed', bg: '#f5f3ff', rows: groups.predictions },
      { label: 'Variant Quality & QC Flags', color: '#b45309', bg: '#fffbeb', rows: groups.qc },
      { label: 'Other Annotations', color: '#475569', bg: '#f8fafc', rows: groups.other },
    ];

    const grid = document.createElement('div');
    grid.style.cssText = 'display:grid; grid-template-columns:repeat(auto-fit, minmax(260px, 1fr)); gap:10px;';

    for (const sec of sections) {
      if (sec.rows.length === 0) continue;
      const card = document.createElement('div');
      card.style.cssText = `border:1px solid #e2e8f0; border-radius:7px; background:${sec.bg}; padding:8px 10px; max-height:185px; overflow:auto;`;
      const h = document.createElement('div');
      h.style.cssText = `font-size:11px; font-weight:700; color:${sec.color}; margin-bottom:6px; text-transform:uppercase; letter-spacing:0.04em;`;
      h.textContent = `${sec.label} (${sec.rows.length})`;
      card.appendChild(h);

      const tbl = document.createElement('div');
      tbl.style.cssText = 'display:grid; grid-template-columns:auto 1fr; gap:3px 10px; font-size:11px; font-family:ui-monospace, monospace;';
      const shown = sec.rows.slice(0, 24);
      for (const [k, v] of shown) {
        const kEl = document.createElement('span');
        kEl.style.cssText = 'font-weight:700; color:#0f172a; white-space:nowrap;';
        kEl.textContent = k;
        const vEl = document.createElement('span');
        vEl.style.cssText = 'color:#334155; overflow:hidden; text-overflow:ellipsis; white-space:nowrap;';
        vEl.title = v;
        vEl.textContent = v.length > 90 ? `${v.slice(0, 90)}…` : v;
        tbl.appendChild(kEl);
        tbl.appendChild(vEl);
      }
      if (sec.rows.length > shown.length) {
        const more = document.createElement('div');
        more.style.cssText = 'grid-column:1 / -1; color:#64748b; font-size:10.5px; margin-top:4px;';
        more.textContent = `+ ${sec.rows.length - shown.length} more keys (click "View Raw INFO" for all)`;
        tbl.appendChild(more);
      }
      card.appendChild(tbl);
      grid.appendChild(card);
    }

    container.appendChild(grid);
  }

  paint();
}

