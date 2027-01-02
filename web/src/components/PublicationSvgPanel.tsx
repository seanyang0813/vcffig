import { useDeferredValue, useEffect, useMemo, useState } from 'react';
import {
  OKABE_ITO_PALETTE,
  classifyCoreVariant,
  renderFigureSvg,
  type AssemblyId,
  type CanonicalGeneModel,
  type CoreVariant,
  type FigureSpec,
  type IntronScaleMode,
  type PlotMode,
  type VariantConsequenceCategory,
  type WidthMmPreset,
} from '@vcffig/svg-core';
import type { GeneModel, VisualVariant } from '@vcffig/vcf-core';

interface PublicationSvgPanelProps {
  contig: string;
  regionStart: number;
  regionEnd: number;
  assembly: AssemblyId;
  variants: VisualVariant[];
  gene?: GeneModel;
  defaultTitle?: string;
  defaultPassOnly?: boolean;
  defaultCategories?: VariantConsequenceCategory[];
  defaultAfMax?: string;
  unrepresentedExplorerFilters?: string[];
  truncationWarning?: string | null;
  pinnedHighlightIds?: string[];
  sourceLabel?: string;
  onClose?: () => void;
}

const ALL_CATEGORIES: VariantConsequenceCategory[] = [
  'pathogenic',
  'likely_pathogenic',
  'plof',
  'missense',
  'vus',
  'synonymous',
  'benign',
  'other',
];

const AF_CHIPS: Array<{ label: string; value: string }> = [
  { label: 'Any', value: '' },
  { label: '≤ 1%', value: '0.01' },
  { label: '≤ 0.1%', value: '0.001' },
  { label: '≤ 10⁻⁴', value: '0.0001' },
];

function toCanonicalGene(gene: GeneModel | undefined, assembly: AssemblyId): CanonicalGeneModel | undefined {
  if (!gene || gene.exons.length === 0) return undefined;
  const start = Math.min(...gene.exons.map((e) => e[0]));
  const end = Math.max(...gene.exons.map((e) => e[1]));
  return {
    symbol: gene.symbol,
    transcript: gene.transcript,
    assembly:
      gene.assembly === 'GRCh38' || gene.assembly === 'GRCh37' || gene.assembly === 'mm39'
        ? gene.assembly
        : assembly,
    contig: gene.contig,
    start,
    end,
    strand: gene.strand,
    cdsStart: gene.cdsStart,
    cdsEnd: gene.cdsEnd,
    exons: gene.exons,
  };
}

export function PublicationSvgPanel(props: PublicationSvgPanelProps) {
  const {
    contig,
    regionStart,
    regionEnd,
    assembly,
    variants,
    gene,
    defaultTitle,
    defaultPassOnly = false,
    defaultCategories = [],
    defaultAfMax = '',
    unrepresentedExplorerFilters = [],
    truncationWarning = null,
    pinnedHighlightIds = [],
    sourceLabel,
    onClose,
  } = props;

  const initialTitle =
    defaultTitle ??
    (gene
      ? `${gene.symbol} (${gene.transcript} · ${assembly})`
      : `${contig}:${regionStart.toLocaleString('en-US')}–${regionEnd.toLocaleString('en-US')} (${assembly})`);

  const [titleStr, setTitleStr] = useState<string>(initialTitle);
  const [widthMm, setWidthMm] = useState<WidthMmPreset>(136);
  const [mode, setMode] = useState<PlotMode>(variants.length > 150 ? 'density' : 'lollipop');
  const [intronScale, setIntronScale] = useState<IntronScaleMode>(gene && gene.exons.length >= 2 ? 'compressed' : 'linear');
  const [passOnly, setPassOnly] = useState<boolean>(defaultPassOnly);
  const [afMaxStr, setAfMaxStr] = useState<string>(defaultAfMax);
  const [selectedCats, setSelectedCats] = useState<VariantConsequenceCategory[]>(defaultCategories);
  const [highlightStr, setHighlightStr] = useState<string>(pinnedHighlightIds.join(', '));
  const [maxLabels, setMaxLabels] = useState<number>(6);
  const [previewFit, setPreviewFit] = useState<'fit' | 'actual'>('fit');
  const [copiedCli, setCopiedCli] = useState<boolean>(false);
  const [copiedCaption, setCopiedCaption] = useState<boolean>(false);
  const [pngBusy, setPngBusy] = useState<boolean>(false);

  // Single-pass mapping + pre-classification (avoids repeated string scans inside svg-core while staying 100% byte-identical)
  const { coreVariants, categoryCounts } = useMemo(() => {
    const counts = new Map<VariantConsequenceCategory, number>();
    const list: CoreVariant[] = new Array(variants.length);
    for (let i = 0; i < variants.length; i++) {
      const v = variants[i];
      const base: CoreVariant = {
        contig: v.contig,
        pos: v.pos,
        id: v.id,
        ref: v.ref,
        alt: v.alt,
        filter: v.filter,
        af: v.af,
        ac: v.ac,
        an: v.an,
        clnsig: v.clnsig,
        vepSummary: v.vepSummary,
        hgvsp: v.hgvsp,
        consequence: v.consequence,
      };
      const cat = classifyCoreVariant(base);
      base.category = cat;
      list[i] = base;
      counts.set(cat, (counts.get(cat) ?? 0) + 1);
    }
    return { coreVariants: list, categoryCounts: counts };
  }, [variants]);

  const presentCategories = useMemo(
    () => ALL_CATEGORIES.filter((c) => (categoryCounts.get(c) ?? 0) > 0),
    [categoryCounts]
  );

  const canonicalGene = useMemo(() => toCanonicalGene(gene, assembly), [gene, assembly]);
  const deferredTitleStr = useDeferredValue(titleStr);
  const deferredAfMaxStr = useDeferredValue(afMaxStr);
  const deferredHighlightStr = useDeferredValue(highlightStr);

  const spec: FigureSpec = useMemo(() => {
    const afNum = deferredAfMaxStr.trim() ? Number.parseFloat(deferredAfMaxStr.trim()) : undefined;
    const highlightIds = deferredHighlightStr
      .split(',')
      .map((s) => s.trim())
      .filter(Boolean);

    return {
      region: { contig, start: regionStart, end: regionEnd },
      ...(canonicalGene ? { gene: canonicalGene.symbol } : {}),
      assembly,
      filters: {
        passOnly,
        ...(afNum !== undefined && Number.isFinite(afNum) && afNum >= 0 && afNum <= 1 ? { afMax: afNum } : {}),
        ...(selectedCats.length > 0 ? { consequences: selectedCats } : {}),
        ...(highlightIds.length > 0 ? { highlightIds } : {}),
      },
      layout: {
        widthMm,
        mode,
        intronScale,
        maxLabels,
      },
      title: deferredTitleStr.trim() || initialTitle,
      provenance: `vcffig svg-core · ${widthMm}mm · ${mode} · ${intronScale} introns · Okabe-Ito palette`,
    };
  }, [
    contig,
    regionStart,
    regionEnd,
    canonicalGene,
    assembly,
    passOnly,
    deferredAfMaxStr,
    selectedCats,
    deferredHighlightStr,
    widthMm,
    mode,
    intronScale,
    maxLabels,
    deferredTitleStr,
    initialTitle,
  ]);

  const rendered = useMemo(() => {
    try {
      return { ok: true as const, data: renderFigureSvg(spec, coreVariants, { gene: canonicalGene }) };
    } catch (err) {
      return { ok: false as const, error: err instanceof Error ? err.message : String(err) };
    }
  }, [spec, coreVariants, canonicalGene]);

  const [previewBlobUrl, setPreviewBlobUrl] = useState<string | null>(null);
  useEffect(() => {
    if (!rendered.ok) {
      setPreviewBlobUrl(null);
      return;
    }
    const blob = new Blob([rendered.data.svg], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    setPreviewBlobUrl(url);
    return () => {
      URL.revokeObjectURL(url);
    };
  }, [rendered]);

  const cliCommand = useMemo(() => {
    const fileArg = sourceLabel || 'input.vcf.gz';
    const safeTitle = (titleStr.trim() || initialTitle).replace(/"/g, '\\"');
    const parts = [
      `node packages/vcf-fig/bin/vcf-fig.mjs render ${fileArg}`,
      `--region ${contig}:${regionStart}-${regionEnd}`,
      ...(canonicalGene ? [`--gene ${canonicalGene.symbol}`] : []),
      `--assembly ${assembly}`,
      ...(passOnly ? ['--pass-only'] : []),
      ...(afMaxStr.trim() ? [`--af-max ${afMaxStr.trim()}`] : []),
      ...(selectedCats.length > 0 ? [`--consequences ${selectedCats.join(',')}`] : []),
      ...(highlightStr.trim() ? [`--highlight ${highlightStr.replace(/\s+/g, '')}`] : []),
      `--width ${widthMm}mm`,
      `--mode ${mode}`,
      `--intron-scale ${intronScale}`,
      `--max-labels ${maxLabels}`,
      `--title "${safeTitle}"`,
      `--provenance "vcffig svg-core · ${widthMm}mm · ${mode} · ${intronScale} introns · Okabe-Ito palette"`,
      `--out fig.svg --preview fig.png --report json`,
    ];
    return parts.join(' ');
  }, [
    sourceLabel,
    titleStr,
    initialTitle,
    contig,
    regionStart,
    regionEnd,
    canonicalGene,
    assembly,
    passOnly,
    afMaxStr,
    selectedCats,
    highlightStr,
    widthMm,
    mode,
    intronScale,
    maxLabels,
  ]);

  const figureCaption = useMemo(() => {
    if (!rendered.ok) return '';
    const r = rendered.data.report;
    const locusStr = canonicalGene
      ? `${canonicalGene.symbol} (${canonicalGene.transcript}, ${assembly}, ${contig}:${regionStart.toLocaleString('en-US')}–${regionEnd.toLocaleString('en-US')})`
      : `${contig}:${regionStart.toLocaleString('en-US')}–${regionEnd.toLocaleString('en-US')} (${assembly})`;
    const filterBits: string[] = [];
    if (passOnly) filterBits.push('FILTER=PASS');
    if (afMaxStr.trim()) filterBits.push(`AF ≤ ${afMaxStr.trim()}`);
    if (selectedCats.length > 0) {
      filterBits.push(selectedCats.map((c) => OKABE_ITO_PALETTE[c].label).join(', '));
    }
    const filterClause = filterBits.length > 0 ? ` filtered to ${filterBits.join('; ')}` : '';
    const scaleClause = intronScale === 'compressed' ? ' with compressed introns' : '';
    return `Variant distribution across ${locusStr} showing n = ${r.variantsPlotted.toLocaleString('en-US')} variants${filterClause} (${mode} plot${scaleClause}; ${widthMm} mm journal column width). Colors follow the colorblind-safe Okabe-Ito palette; shaded amber regions mark the 55 bp penultimate-exon and final-exon NMD-escape zone. Generated with vcffig.`;
  }, [rendered, canonicalGene, assembly, contig, regionStart, regionEnd, passOnly, afMaxStr, selectedCats, intronScale, mode, widthMm]);

  function toggleCategory(cat: VariantConsequenceCategory) {
    setSelectedCats((prev) => (prev.includes(cat) ? prev.filter((c) => c !== cat) : [...prev, cat]));
  }

  function applyPreset(cats: VariantConsequenceCategory[], autoSwitchMode = true) {
    setSelectedCats(cats);
    if (autoSwitchMode) {
      const count =
        cats.length === 0
          ? coreVariants.length
          : cats.reduce((acc, c) => acc + (categoryCounts.get(c) ?? 0), 0);
      setMode(count > 150 ? 'density' : 'lollipop');
    }
  }

  function handleDownloadSvg() {
    if (!rendered.ok) return;
    const blob = new Blob([rendered.data.svg], { type: 'image/svg+xml;charset=utf-8;' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    const namePart = canonicalGene?.symbol ?? `${contig}_${regionStart}-${regionEnd}`;
    a.download = `vcffig_${namePart}_${widthMm}mm_${mode}.svg`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  async function handleDownloadPng() {
    if (!rendered.ok || pngBusy) return;
    setPngBusy(true);
    try {
      const svgStr = rendered.data.svg;
      const vbMatch = /viewBox="0 0 ([\d.]+) ([\d.]+)"/.exec(svgStr);
      const vbW = vbMatch ? parseFloat(vbMatch[1]) : widthMm * 2.83465;
      const vbH = vbMatch ? parseFloat(vbMatch[2]) : vbW * 0.75;
      const targetW = Math.round((widthMm / 25.4) * 300);
      const targetH = Math.max(1, Math.round(targetW * (vbH / vbW)));

      const blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      try {
        const img = await new Promise<HTMLImageElement>((resolve, reject) => {
          const i = new Image();
          i.onload = () => resolve(i);
          i.onerror = (e) => reject(e);
          i.src = url;
        });
        const canvas = document.createElement('canvas');
        canvas.width = targetW;
        canvas.height = targetH;
        const ctx = canvas.getContext('2d');
        if (!ctx) throw new Error('Canvas 2D context unavailable');
        ctx.fillStyle = '#FFFFFF';
        ctx.fillRect(0, 0, targetW, targetH);
        ctx.drawImage(img, 0, 0, targetW, targetH);
        const pngBlob = await new Promise<Blob | null>((resolve) => canvas.toBlob(resolve, 'image/png'));
        if (!pngBlob) throw new Error('Failed to encode PNG');
        const pngUrl = URL.createObjectURL(pngBlob);
        const a = document.createElement('a');
        a.href = pngUrl;
        const namePart = canonicalGene?.symbol ?? `${contig}_${regionStart}-${regionEnd}`;
        a.download = `vcffig_${namePart}_${widthMm}mm_${mode}_300dpi.png`;
        a.click();
        setTimeout(() => URL.revokeObjectURL(pngUrl), 1000);
      } finally {
        URL.revokeObjectURL(url);
      }
    } finally {
      setPngBusy(false);
    }
  }

  return (
    <div style={{ background: '#ffffff' }}>
      <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'flex-start', gap: 10, marginBottom: 12 }}>
        <div>
          <div style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap' }}>
            <h3 style={{ margin: 0, fontSize: 16, fontWeight: 800, color: '#0f172a' }}>
              Publication Figure Studio
            </h3>
            <span
              style={{
                fontSize: 11,
                fontWeight: 700,
                padding: '2px 8px',
                borderRadius: 99,
                background: '#f0fdfa',
                color: '#0f766e',
                border: '1px solid #99f6e4',
                fontFamily: 'monospace',
              }}
            >
              Illustrator / Inkscape clean · byte-identical to CLI
            </span>
          </div>
          <div style={{ fontSize: 12, color: '#475569', marginTop: 3 }}>
            Physical <code>mm</code> print scale, 5 flat semantic layers, zero <code>&lt;clipPath&gt;</code>, editable
            Arial text, Okabe-Ito colorblind-safe palette.
          </div>
        </div>
        {onClose && (
          <button
            type="button"
            onClick={onClose}
            aria-label="Close Publication Figure Studio"
            style={{
              padding: '4px 9px',
              borderRadius: 6,
              border: '1px solid #cbd5e1',
              background: '#f8fafc',
              cursor: 'pointer',
              fontWeight: 700,
            }}
          >
            ✕
          </button>
        )}
      </div>

      {/* Editable Publication Title */}
      <div style={{ marginBottom: 8 }}>
        <label style={{ display: 'flex', alignItems: 'center', gap: 8, fontSize: 12 }}>
          <span style={{ fontWeight: 700, color: '#334155', whiteSpace: 'nowrap' }}>Figure Title</span>
          <input
            type="text"
            aria-label="Figure Title"
            value={titleStr}
            onChange={(e) => setTitleStr(e.target.value)}
            placeholder={initialTitle}
            style={{ flex: 1, padding: '5px 9px', borderRadius: 6, border: '1px solid #cbd5e1', fontSize: 13 }}
          />
        </label>
      </div>

      {/* Primary Layout Controls */}
      <div
        style={{
          display: 'grid',
          gridTemplateColumns: 'repeat(auto-fit, minmax(145px, 1fr))',
          gap: 8,
          marginBottom: 8,
          padding: '8px 10px',
          borderRadius: 8,
          background: '#f8fafc',
          border: '1px solid #e2e8f0',
          fontSize: 12,
        }}
      >
        <div>
          <div style={{ fontWeight: 700, color: '#334155', marginBottom: 4 }}>Journal Width</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {([89, 136, 180] as WidthMmPreset[]).map((w) => (
              <button
                key={w}
                type="button"
                onClick={() => setWidthMm(w)}
                style={{
                  flex: 1,
                  padding: '4px 6px',
                  borderRadius: 5,
                  border: widthMm === w ? '1.5px solid #0f766e' : '1px solid #cbd5e1',
                  background: widthMm === w ? '#f0fdfa' : '#ffffff',
                  color: widthMm === w ? '#0f766e' : '#334155',
                  fontSize: 11.5,
                  fontWeight: 700,
                  cursor: 'pointer',
                }}
              >
                {w}mm
              </button>
            ))}
          </div>
        </div>

        <div>
          <div style={{ fontWeight: 700, color: '#334155', marginBottom: 4 }}>Plot Mode</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {(['lollipop', 'density'] as PlotMode[]).map((m) => (
              <button
                key={m}
                type="button"
                onClick={() => setMode(m)}
                style={{
                  flex: 1,
                  padding: '4px 6px',
                  borderRadius: 5,
                  border: mode === m ? '1.5px solid #2563eb' : '1px solid #cbd5e1',
                  background: mode === m ? '#eff6ff' : '#ffffff',
                  color: mode === m ? '#1d4ed8' : '#334155',
                  fontSize: 11.5,
                  fontWeight: 700,
                  cursor: 'pointer',
                  textTransform: 'capitalize',
                }}
              >
                {m}
              </button>
            ))}
          </div>
        </div>

        <div>
          <div style={{ fontWeight: 700, color: '#334155', marginBottom: 4 }}>Intron Scale</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {(['linear', 'compressed'] as IntronScaleMode[]).map((s) => (
              <button
                key={s}
                type="button"
                onClick={() => setIntronScale(s)}
                style={{
                  flex: 1,
                  padding: '4px 6px',
                  borderRadius: 5,
                  border: intronScale === s ? '1.5px solid #0f766e' : '1px solid #cbd5e1',
                  background: intronScale === s ? '#f0fdfa' : '#ffffff',
                  color: intronScale === s ? '#0f766e' : '#334155',
                  fontSize: 11.5,
                  fontWeight: 700,
                  cursor: 'pointer',
                  textTransform: 'capitalize',
                }}
              >
                {s}
              </button>
            ))}
          </div>
        </div>

        <div>
          <div style={{ fontWeight: 700, color: '#334155', marginBottom: 4 }}>Max AF</div>
          <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap' }}>
            <input
              type="text"
              aria-label="Max AF"
              value={afMaxStr}
              onChange={(e) => setAfMaxStr(e.target.value)}
              placeholder="Any"
              style={{ width: 64, padding: '3px 6px', borderRadius: 5, border: '1px solid #cbd5e1', fontSize: 11.5 }}
            />
            {AF_CHIPS.map((c) => (
              <button
                key={c.label}
                type="button"
                onClick={() => setAfMaxStr(c.value)}
                style={{
                  padding: '3px 6px',
                  borderRadius: 4,
                  border: afMaxStr === c.value ? '1px solid #0f766e' : '1px solid #cbd5e1',
                  background: afMaxStr === c.value ? '#f0fdfa' : '#ffffff',
                  color: afMaxStr === c.value ? '#0f766e' : '#475569',
                  fontSize: 11,
                  fontWeight: 600,
                  cursor: 'pointer',
                }}
              >
                {c.label}
              </button>
            ))}
          </div>
        </div>

        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', marginBottom: 4 }}>
            <span style={{ fontWeight: 700, color: '#334155' }}>Highlight IDs / POS / p.</span>
            {highlightStr && (
              <button
                type="button"
                onClick={() => setHighlightStr('')}
                style={{ border: 'none', background: 'transparent', color: '#0f766e', fontSize: 11, fontWeight: 600, cursor: 'pointer' }}
              >
                Clear
              </button>
            )}
          </div>
          <input
            type="text"
            aria-label="Highlight IDs"
            value={highlightStr}
            onChange={(e) => setHighlightStr(e.target.value)}
            placeholder="Pin variants in table or enter IDs"
            style={{ width: '100%', padding: '4px 7px', borderRadius: 5, border: '1px solid #cbd5e1', fontSize: 12 }}
          />
        </div>

        <div style={{ display: 'flex', flexDirection: 'column', justifyContent: 'space-between', gap: 4 }}>
          <label style={{ display: 'inline-flex', alignItems: 'center', gap: 6, cursor: 'pointer', fontWeight: 700, color: '#334155' }}>
            <input type="checkbox" checked={passOnly} onChange={(e) => setPassOnly(e.target.checked)} />
            <span>PASS only</span>
          </label>
          <label style={{ display: 'inline-flex', alignItems: 'center', gap: 6, color: '#334155' }}>
            <span>Max labels:</span>
            <input
              type="number"
              min={0}
              max={40}
              value={maxLabels}
              onChange={(e) => setMaxLabels(Math.max(0, Math.min(40, parseInt(e.target.value, 10) || 0)))}
              style={{ width: 48, padding: '2px 5px', borderRadius: 4, border: '1px solid #cbd5e1', fontSize: 12 }}
            />
          </label>
        </div>
      </div>

      {/* Smart Consequence Presets + Clickable Category Filter Pills */}
      <div
        style={{
          marginBottom: 10,
          padding: '8px 10px',
          borderRadius: 8,
          background: '#f8fafc',
          border: '1px solid #e2e8f0',
          fontSize: 12,
        }}
      >
        <div style={{ display: 'flex', flexWrap: 'wrap', alignItems: 'center', gap: 6, marginBottom: 6 }}>
          <span style={{ fontWeight: 700, color: '#334155' }}>Quick presets:</span>
          <button
            type="button"
            className={`vf-pill${selectedCats.length === 0 ? ' active' : ''}`}
            onClick={() => applyPreset([])}
          >
            All ({coreVariants.length.toLocaleString()})
          </button>
          {(categoryCounts.get('pathogenic') || categoryCounts.get('likely_pathogenic')) ? (
            <button
              type="button"
              className="vf-pill"
              onClick={() => applyPreset(['pathogenic', 'likely_pathogenic'])}
            >
              Pathogenic + LP
            </button>
          ) : null}
          {(categoryCounts.get('plof') || categoryCounts.get('missense') || categoryCounts.get('synonymous')) ? (
            <button
              type="button"
              className="vf-pill"
              onClick={() => applyPreset(['plof', 'missense', 'synonymous'])}
            >
              Coding (pLoF/Mis/Syn)
            </button>
          ) : null}
          <button
            type="button"
            className="vf-pill"
            onClick={() => applyPreset(['pathogenic', 'likely_pathogenic', 'plof'])}
          >
            High Impact (pLoF/Path)
          </button>
        </div>

        <div style={{ display: 'flex', flexWrap: 'wrap', gap: 6 }}>
          {presentCategories.map((cat) => {
            const meta = OKABE_ITO_PALETTE[cat];
            const active = selectedCats.includes(cat);
            const cnt = categoryCounts.get(cat) ?? 0;
            return (
              <button
                key={cat}
                type="button"
                onClick={() => toggleCategory(cat)}
                style={{
                  display: 'inline-flex',
                  alignItems: 'center',
                  gap: 5,
                  padding: '3px 9px',
                  borderRadius: 999,
                  border: active ? `1.5px solid ${meta.color}` : '1px solid #cbd5e1',
                  background: active ? '#ffffff' : '#f1f5f9',
                  color: '#0f172a',
                  fontSize: 11.5,
                  fontWeight: active ? 700 : 500,
                  cursor: 'pointer',
                  boxShadow: active ? `0 0 0 1px ${meta.color}33` : 'none',
                }}
              >
                <span style={{ width: 8, height: 8, borderRadius: '50%', background: meta.color }} />
                {meta.label} ({cnt.toLocaleString()})
              </button>
            );
          })}
        </div>
      </div>

      {/* RenderReport Telemetry + Export Actions */}
      {rendered.ok ? (
        <>
          <div
            style={{
              display: 'flex',
              flexWrap: 'wrap',
              alignItems: 'center',
              gap: 10,
              marginBottom: 10,
              fontSize: 12,
              color: '#334155',
            }}
          >
            <span>
              Plotted: <strong>{rendered.data.report.variantsPlotted.toLocaleString()}</strong> /{' '}
              {rendered.data.report.variantsInWindow.toLocaleString()}
            </span>
            <span>
              Labels: <strong>{rendered.data.report.labelsPlaced}</strong> / {rendered.data.report.labelsRequested}
              {rendered.data.report.labelsDropped > 0 && (
                <span style={{ color: '#b45309', fontWeight: 700 }}>
                  {' '}
                  ({rendered.data.report.labelsDropped} dropped)
                </span>
              )}
            </span>

            <div style={{ marginLeft: 'auto', display: 'flex', gap: 6, flexWrap: 'wrap' }}>
              <button
                type="button"
                className="vf-btn"
                style={{ padding: '5px 9px', fontSize: 12 }}
                onClick={() => setPreviewFit((f) => (f === 'fit' ? 'actual' : 'fit'))}
              >
                {previewFit === 'fit' ? 'Preview: Fit Width' : 'Preview: 1× Print'}
              </button>
              <button
                type="button"
                className="vf-btn"
                style={{ padding: '5px 9px', fontSize: 12 }}
                onClick={() => {
                  void navigator.clipboard?.writeText(figureCaption);
                  setCopiedCaption(true);
                  setTimeout(() => setCopiedCaption(false), 1800);
                }}
              >
                {copiedCaption ? 'Copied Caption ✓' : 'Copy Caption'}
              </button>
              <button
                type="button"
                className="vf-btn"
                style={{ padding: '5px 9px', fontSize: 12 }}
                onClick={() => {
                  void navigator.clipboard?.writeText(cliCommand);
                  setCopiedCli(true);
                  setTimeout(() => setCopiedCli(false), 1800);
                }}
              >
                {copiedCli ? 'Copied CLI ✓' : 'Copy vcf-fig CLI'}
              </button>
              <button
                type="button"
                className="vf-btn"
                style={{ padding: '5px 10px', fontSize: 12 }}
                disabled={pngBusy}
                onClick={() => void handleDownloadPng()}
              >
                {pngBusy ? 'Rendering PNG…' : 'Download 300-DPI PNG'}
              </button>
              <button
                type="button"
                className="vf-btn vf-btn-primary"
                style={{ padding: '6px 13px', fontSize: 12.5 }}
                onClick={handleDownloadSvg}
              >
                Download Publication SVG ({widthMm}mm)
              </button>
            </div>
          </div>

          {truncationWarning && (
            <div
              role="alert"
              style={{
                padding: '7px 10px',
                borderRadius: 6,
                background: '#fef3c7',
                border: '1px solid #f59e0b',
                color: '#92400e',
                fontSize: 12,
                marginBottom: 8,
              }}
            >
              ⚠ {truncationWarning}
            </div>
          )}

          {unrepresentedExplorerFilters.length > 0 && (
            <div
              role="status"
              style={{
                padding: '7px 10px',
                borderRadius: 6,
                background: '#eff6ff',
                border: '1px solid #93c5fd',
                color: '#1e3a8a',
                fontSize: 12,
                marginBottom: 8,
              }}
            >
              ℹ Reproducible CLI mode: Figure Studio plots the full genomic window using the Studio filters above (matching <code>Copy vcf-fig CLI</code> byte-for-byte). Explorer-only filters not represented in CLI flags (<strong>{unrepresentedExplorerFilters.join(', ')}</strong>) are not applied here.
            </div>
          )}

          {rendered.data.report.warnings.length > 0 && (
            <div
              role="alert"
              style={{
                padding: '7px 10px',
                borderRadius: 6,
                background: '#fef3c7',
                border: '1px solid #f59e0b',
                color: '#92400e',
                fontSize: 12,
                marginBottom: 10,
              }}
            >
              {rendered.data.report.warnings.map((w, idx) => (
                <div key={idx}>⚠ {w}</div>
              ))}
            </div>
          )}

          {/* Live Vector Preview (Blob URL <img> avoids 30k SVG DOM nodes in Lollipop mode) */}
          <div
            style={{
              border: '1px solid #cbd5e1',
              borderRadius: 8,
              background: '#ffffff',
              padding: 12,
              overflowX: 'auto',
              display: 'flex',
              justifyContent: 'center',
            }}
          >
            {previewBlobUrl && (
              <img
                src={previewBlobUrl}
                alt="Publication figure preview"
                style={
                  previewFit === 'fit'
                    ? {
                        width: '100%',
                        maxWidth: widthMm === 89 ? 470 : widthMm === 136 ? 630 : 780,
                        maxHeight: 'min(340px, 38vh)',
                        height: 'auto',
                        objectFit: 'contain',
                        display: 'block',
                        transition: 'max-width 0.2s ease',
                      }
                    : { width: `${widthMm}mm`, maxWidth: 'none', height: 'auto', display: 'block' }
                }
              />
            )}
          </div>
        </>
      ) : (
        <div role="alert" style={{ padding: 10, borderRadius: 6, background: '#fef2f2', color: '#991b1b', fontSize: 12.5 }}>
          {rendered.error}
        </div>
      )}
    </div>
  );
}
