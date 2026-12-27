import { useMemo, useState } from 'react';
import {
  renderFigureSvg,
  type AssemblyId,
  type CanonicalGeneModel,
  type CoreVariant,
  type FigureSpec,
  type IntronScaleMode,
  type PlotMode,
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
  defaultSelectedPos?: number | null;
  sourceLabel?: string;
  onClose?: () => void;
}

function toCanonicalGene(gene: GeneModel | undefined, assembly: AssemblyId): CanonicalGeneModel | undefined {
  if (!gene || gene.exons.length === 0) return undefined;
  const start = Math.min(...gene.exons.map((e) => e[0]));
  const end = Math.max(...gene.exons.map((e) => e[1]));
  return {
    symbol: gene.symbol,
    transcript: gene.transcript,
    assembly: (gene.assembly === 'GRCh38' || gene.assembly === 'GRCh37' || gene.assembly === 'mm39'
      ? gene.assembly
      : assembly),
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
    defaultSelectedPos,
    sourceLabel,
    onClose,
  } = props;

  const [widthMm, setWidthMm] = useState<WidthMmPreset>(89);
  const [mode, setMode] = useState<PlotMode>(variants.length > 500 ? 'density' : 'lollipop');
  const [intronScale, setIntronScale] = useState<IntronScaleMode>('linear');
  const [passOnly, setPassOnly] = useState<boolean>(defaultPassOnly);
  const [afMaxStr, setAfMaxStr] = useState<string>('');
  const [consequencesStr, setConsequencesStr] = useState<string>('');
  const [highlightStr, setHighlightStr] = useState<string>(defaultSelectedPos ? String(defaultSelectedPos) : '');
  const [maxLabels, setMaxLabels] = useState<number>(8);
  const [copiedCli, setCopiedCli] = useState<boolean>(false);

  const coreVariants: CoreVariant[] = useMemo(
    () =>
      variants.map((v) => ({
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
      })),
    [variants]
  );

  const canonicalGene = useMemo(() => toCanonicalGene(gene, assembly), [gene, assembly]);

  const spec: FigureSpec = useMemo(() => {
    const afNum = afMaxStr.trim() ? Number.parseFloat(afMaxStr.trim()) : undefined;
    const consequences = consequencesStr
      .split(',')
      .map((s) => s.trim().toLowerCase())
      .filter(Boolean);
    const highlightIds = highlightStr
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
        ...(consequences.length > 0 ? { consequences } : {}),
        ...(highlightIds.length > 0 ? { highlightIds } : {}),
      },
      layout: {
        widthMm,
        mode,
        intronScale,
        maxLabels,
      },
      ...(defaultTitle ? { title: defaultTitle } : {}),
      provenance: `vcffig svg-core · ${widthMm}mm · ${mode} · ${intronScale} introns · Okabe-Ito · editable Arial text`,
    };
  }, [
    contig,
    regionStart,
    regionEnd,
    canonicalGene,
    assembly,
    passOnly,
    afMaxStr,
    consequencesStr,
    highlightStr,
    widthMm,
    mode,
    intronScale,
    maxLabels,
    defaultTitle,
  ]);

  const rendered = useMemo(() => {
    try {
      return { ok: true as const, data: renderFigureSvg(spec, coreVariants, { gene: canonicalGene }) };
    } catch (err) {
      return { ok: false as const, error: err instanceof Error ? err.message : String(err) };
    }
  }, [spec, coreVariants, canonicalGene]);

  const cliCommand = useMemo(() => {
    const file = sourceLabel || 'cohort.vcf.gz';
    const parts = [
      `vcf-fig render ${file}`,
      canonicalGene ? `--gene ${canonicalGene.symbol}` : `--region ${contig}:${regionStart}-${regionEnd}`,
      `--assembly ${assembly}`,
      ...(passOnly ? ['--pass-only'] : []),
      ...(afMaxStr.trim() ? [`--af-max ${afMaxStr.trim()}`] : []),
      ...(consequencesStr.trim() ? [`--consequences ${consequencesStr.trim()}`] : []),
      ...(highlightStr.trim() ? [`--highlight ${highlightStr.trim()}`] : []),
      `--width ${widthMm}mm`,
      `--mode ${mode}`,
      `--intron-scale ${intronScale}`,
      `--max-labels ${maxLabels}`,
      `--out fig.svg --preview fig.png --report json`,
    ];
    return parts.join(' ');
  }, [sourceLabel, canonicalGene, contig, regionStart, regionEnd, assembly, passOnly, afMaxStr, consequencesStr, highlightStr, widthMm, mode, intronScale, maxLabels]);

  function handleDownloadSvg() {
    if (!rendered.ok) return;
    const blob = new Blob([rendered.data.svg], { type: 'image/svg+xml;charset=utf-8;' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    const namePart = canonicalGene?.symbol ?? `${contig}_${regionStart}-${regionEnd}`;
    a.download = `vcffig_${namePart}_${widthMm}mm_${mode}.svg`;
    a.click();
    URL.revokeObjectURL(url);
  }

  return (
    <div
      style={{
        marginBottom: 16,
        padding: 16,
        borderRadius: 10,
        background: '#ffffff',
        border: '2px solid #7c3aed',
        boxShadow: '0 8px 24px rgba(15, 23, 42, 0.08)',
      }}
    >
      <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'flex-start', gap: 10, marginBottom: 12 }}>
        <div>
          <div style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap' }}>
            <h3 style={{ margin: 0, fontSize: 15.5, fontWeight: 700, color: '#0f172a' }}>
              Download Publication SVG (Illustrator / Inkscape Clean)
            </h3>
            <span
              style={{
                fontSize: 11,
                fontWeight: 700,
                padding: '2px 8px',
                borderRadius: 99,
                background: '#f5f3ff',
                color: '#6d28d9',
                fontFamily: 'monospace',
              }}
            >
              @vcffig/svg-core · byte-identical to CLI
            </span>
          </div>
          <div style={{ fontSize: 12, color: '#475569', marginTop: 3 }}>
            Explicit physical <code>mm</code> dimensions, 5 flat semantic layers (<code>layer-axes</code>, <code>layer-exons</code>,{' '}
            <code>layer-variants</code>, <code>layer-labels</code>, <code>layer-legend</code>), zero <code>&lt;clipPath&gt;</code>, editable
            6–8pt Arial text, Okabe-Ito palette.
          </div>
        </div>
        {onClose && (
          <button
            onClick={onClose}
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

      {/* Controls Grid */}
      <div
        style={{
          display: 'grid',
          gridTemplateColumns: 'repeat(auto-fit, minmax(170px, 1fr))',
          gap: 10,
          marginBottom: 12,
          padding: 10,
          borderRadius: 8,
          background: '#f8fafc',
          border: '1px solid #e2e8f0',
          fontSize: 12,
        }}
      >
        <div>
          <div style={{ fontWeight: 600, color: '#334155', marginBottom: 4 }}>Journal Width</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {([89, 136, 180] as WidthMmPreset[]).map((w) => (
              <button
                key={w}
                onClick={() => setWidthMm(w)}
                style={{
                  flex: 1,
                  padding: '4px 6px',
                  borderRadius: 5,
                  border: widthMm === w ? '1.5px solid #7c3aed' : '1px solid #cbd5e1',
                  background: widthMm === w ? '#f5f3ff' : '#ffffff',
                  color: widthMm === w ? '#6d28d9' : '#334155',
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
          <div style={{ fontWeight: 600, color: '#334155', marginBottom: 4 }}>Plot Mode</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {(['lollipop', 'density'] as PlotMode[]).map((m) => (
              <button
                key={m}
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
          <div style={{ fontWeight: 600, color: '#334155', marginBottom: 4 }}>Intron Scale</div>
          <div style={{ display: 'flex', gap: 4 }}>
            {(['linear', 'compressed'] as IntronScaleMode[]).map((s) => (
              <button
                key={s}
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

        <label style={{ display: 'flex', flexDirection: 'column', gap: 3 }}>
          <span style={{ fontWeight: 600, color: '#334155' }}>Max AF (optional)</span>
          <input
            type="text"
            value={afMaxStr}
            onChange={(e) => setAfMaxStr(e.target.value)}
            placeholder="e.g. 0.005"
            style={{ padding: '4px 7px', borderRadius: 5, border: '1px solid #cbd5e1', fontSize: 12 }}
          />
        </label>

        <label style={{ display: 'flex', flexDirection: 'column', gap: 3 }}>
          <span style={{ fontWeight: 600, color: '#334155' }}>Consequences (CSV)</span>
          <input
            type="text"
            value={consequencesStr}
            onChange={(e) => setConsequencesStr(e.target.value)}
            placeholder="pathogenic,plof,missense"
            style={{ padding: '4px 7px', borderRadius: 5, border: '1px solid #cbd5e1', fontSize: 12 }}
          />
        </label>

        <label style={{ display: 'flex', flexDirection: 'column', gap: 3 }}>
          <span style={{ fontWeight: 600, color: '#334155' }}>Highlight IDs / POS</span>
          <input
            type="text"
            value={highlightStr}
            onChange={(e) => setHighlightStr(e.target.value)}
            placeholder="rs80357906, 41245466"
            style={{ padding: '4px 7px', borderRadius: 5, border: '1px solid #cbd5e1', fontSize: 12 }}
          />
        </label>

        <div style={{ display: 'flex', flexDirection: 'column', justifyContent: 'space-between', gap: 4 }}>
          <label style={{ display: 'inline-flex', alignItems: 'center', gap: 6, cursor: 'pointer', fontWeight: 600, color: '#334155' }}>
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

      {/* RenderReport Telemetry + Actionable Warnings */}
      {rendered.ok ? (
        <>
          <div
            style={{
              display: 'flex',
              flexWrap: 'wrap',
              alignItems: 'center',
              gap: 12,
              marginBottom: 10,
              fontSize: 12,
              color: '#334155',
            }}
          >
            <span>
              Plotted: <strong>{rendered.data.report.variantsPlotted.toLocaleString()}</strong> /{' '}
              {rendered.data.report.variantsInWindow.toLocaleString()} in window
            </span>
            <span>
              Labels: <strong>{rendered.data.report.labelsPlaced}</strong> / {rendered.data.report.labelsRequested} placed
              {rendered.data.report.labelsDropped > 0 && (
                <span style={{ color: '#b45309', fontWeight: 700 }}>
                  {' '}
                  ({rendered.data.report.labelsDropped} dropped)
                </span>
              )}
            </span>
            <div style={{ marginLeft: 'auto', display: 'flex', gap: 8, flexWrap: 'wrap' }}>
              <button
                onClick={() => {
                  void navigator.clipboard?.writeText(cliCommand);
                  setCopiedCli(true);
                  setTimeout(() => setCopiedCli(false), 1800);
                }}
                style={{
                  padding: '5px 10px',
                  borderRadius: 6,
                  border: '1px solid #cbd5e1',
                  background: '#f8fafc',
                  color: '#334155',
                  fontSize: 12,
                  fontWeight: 600,
                  cursor: 'pointer',
                }}
              >
                {copiedCli ? 'Copied vcf-fig CLI ✓' : 'Copy vcf-fig CLI'}
              </button>
              <button
                onClick={handleDownloadSvg}
                style={{
                  padding: '6px 14px',
                  borderRadius: 6,
                  border: 'none',
                  background: '#7c3aed',
                  color: '#ffffff',
                  fontSize: 12.5,
                  fontWeight: 700,
                  cursor: 'pointer',
                }}
              >
                Download Publication SVG ({widthMm}mm)
              </button>
            </div>
          </div>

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

          {/* Live Vector Preview */}
          <div
            style={{
              border: '1px solid #cbd5e1',
              borderRadius: 8,
              background: '#ffffff',
              padding: 10,
              overflowX: 'auto',
              display: 'flex',
              justifyContent: 'center',
            }}
            // Safe: svg-core escapes all XML entities deterministically and has zero scripts
            dangerouslySetInnerHTML={{
              __html: rendered.data.svg.replace(/<svg /, '<svg style="max-width:100%;height:auto;" '),
            }}
          />
        </>
      ) : (
        <div role="alert" style={{ padding: 10, borderRadius: 6, background: '#fef2f2', color: '#991b1b', fontSize: 12.5 }}>
          {rendered.error}
        </div>
      )}
    </div>
  );
}
