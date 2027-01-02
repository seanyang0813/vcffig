import { memo, useCallback, useDeferredValue, useEffect, useMemo, useRef, useState } from 'react';
import {
  contigsMatch,
  findGeneOverlappingRegion,
  listBuiltinGenes,
  lookupCanonicalGene,
  parseRegionString,
  renderFigureSvg,
  suggestSimilarGenes,
  type AssemblyId,
  type CanonicalGeneModel,
} from '@vcffig/svg-core';
import {
  CATEGORY_META,
  exportVariantsToCsv,
  exportVariantsToVcf,
  filterVisualVariants,
  getCategoryColor,
  parseGff3GeneModels,
  parseLocalVcfFile,
  type AfBucketId,
  type GeneModel,
  type ImpactCategory,
  type LocalVcfParseResult,
  type VisualVariant,
} from '@vcffig/vcf-core';
import {
  AlleleFrequencySpectrum,
  AncestryComparisonChart,
  ConsequenceBreakdownBar,
  GeneExonTrack,
  GenotypeHaplotypeStrip,
  VariantLollipopTrack,
} from '@vcffig/vcf-core/react';
import { LocalTabixVcfReader } from './lib/localTabix';
import {
  CorsBlockedError,
  RemoteTabixVcfReader,
  isTrustedHuggingFaceUrl,
  normalizeRemoteVcfUrl,
  resolveHuggingFaceCommitUrl,
} from './lib/remoteTabix';
import {
  LIVE_PUBLIC_PRESETS,
  normalizeAlleleKey,
  queryLiveClinVarRegion,
  type ClinVarOverlayMatch,
  type LivePublicPreset,
} from './lib/clinvarOverlay';
import { PublicationSvgPanel } from './components/PublicationSvgPanel';

const MemoDensitySvg = memo(function MemoDensitySvg({ html }: { html: string }) {
  return (
    <div
      className="vf-track-wrap"
      style={{ display: 'flex', justifyContent: 'center' }}
      dangerouslySetInnerHTML={{ __html: html }}
    />
  );
});
const MemoAfSpectrum = memo(AlleleFrequencySpectrum);
const MemoConsequenceBar = memo(ConsequenceBreakdownBar);

const MemoVariantRows = memo(function MemoVariantRows({
  rows,
  selectedPos,
  selectedAlt,
  pinnedSet,
  getVariantPinKey,
  getClinvarHit,
  onSelect,
  onTogglePin,
}: {
  rows: VisualVariant[];
  selectedPos: number | null;
  selectedAlt: string | null;
  pinnedSet: Set<string>;
  getVariantPinKey: (v: VisualVariant) => string;
  getClinvarHit: (v: VisualVariant) => ClinVarOverlayMatch | undefined;
  onSelect: (v: VisualVariant) => void;
  onTogglePin: (v: VisualVariant) => void;
}) {
  return (
    <tbody>
      {rows.map((v) => {
        const isSel = selectedPos === v.pos && selectedAlt === v.alt;
        const isPinned = pinnedSet.has(getVariantPinKey(v));
        const okabeCol = getCategoryColor(v.category, 'okabe-ito');
        const cvHit = getClinvarHit(v);
        return (
          <tr
            key={`${v.index}-${v.pos}-${v.alt}`}
            className={isSel ? 'selected' : undefined}
            onClick={() => onSelect(v)}
          >
            <td>
              <button
                type="button"
                className={`vf-pin-btn${isPinned ? ' pinned' : ''}`}
                aria-label={isPinned ? `Unpin ${v.pos}` : `Pin ${v.pos}`}
                title={isPinned ? 'Unpin from Publication SVG' : 'Pin for Publication SVG'}
                onClick={(e) => {
                  e.stopPropagation();
                  onTogglePin(v);
                }}
              >
                {isPinned ? '★' : '☆'}
              </button>
            </td>
            <td className="mono">
              {v.contig}:{v.pos.toLocaleString()}
            </td>
            <td className="mono">{v.id || '.'}</td>
            <td className="mono">
              {v.ref.length > 10 ? `${v.ref.slice(0, 8)}…` : v.ref}&gt;
              {v.alt.length > 10 ? `${v.alt.slice(0, 8)}…` : v.alt}
            </td>
            <td className="mono" style={{ color: '#0f766e', fontWeight: v.hgvsp ? 600 : 400 }}>
              {v.hgvsp || '—'}
            </td>
            <td className="mono">
              {v.ac !== undefined && v.an !== undefined
                ? `${v.ac.toLocaleString()} / ${v.an.toLocaleString()}`
                : '—'}
            </td>
            <td className="mono">
              {v.af === undefined
                ? '—'
                : v.af === 0
                ? '0'
                : v.af < 0.001
                ? v.af.toExponential(2)
                : v.af.toFixed(4)}
            </td>
            <td>
              <span className="vf-cat-dot" style={{ background: okabeCol }} />
              {CATEGORY_META[v.category].label}
            </td>
            <td>
              {cvHit && (
                <span className="vf-cv-badge" title="Matched in live NCBI ClinVar">
                  CV
                </span>
              )}
              {v.clnsig || v.vepSummary || v.consequence || '—'}
            </td>
          </tr>
        );
      })}
    </tbody>
  );
});

type TabixReaderLike = LocalTabixVcfReader | RemoteTabixVcfReader;
const HF_TOKEN_STORAGE_KEY = 'vcffig_hf_token';

interface ShowcaseSample {
  id: string;
  label: string;
  vcfUrl: string;
  tbiUrl: string;
  gff3Url?: string;
  assembly: AssemblyId;
  gene: string;
  contig: string;
  start: number;
  end: number;
}

const SHOWCASE_SAMPLES: ShowcaseSample[] = [
  {
    id: 'clinvar-brca1',
    label: 'ClinVar BRCA1 (GRCh37 · 884 KB)',
    vcfUrl: './samples/clinvar_brca1_grch37.vcf.bgz',
    tbiUrl: './samples/clinvar_brca1_grch37.vcf.bgz.tbi',
    assembly: 'GRCh37',
    gene: 'BRCA1',
    contig: '17',
    start: 41193653,
    end: 41281493,
  },
  {
    id: 'clinvar-tp53',
    label: 'ClinVar TP53 (GRCh37 · 266 KB)',
    vcfUrl: './samples/clinvar_tp53_grch37.vcf.bgz',
    tbiUrl: './samples/clinvar_tp53_grch37.vcf.bgz.tbi',
    assembly: 'GRCh37',
    gene: 'TP53',
    contig: '17',
    start: 7565096,
    end: 7590856,
  },
  {
    id: '1kgp3-chek2',
    label: '1000G CHEK2 · 100 Samples (GRCh37 · 48 KB)',
    vcfUrl: './samples/1kgp3_chek2_100s_grch37.vcf.bgz',
    tbiUrl: './samples/1kgp3_chek2_100s_grch37.vcf.bgz.tbi',
    assembly: 'GRCh37',
    gene: 'CHEK2',
    contig: '22',
    start: 29083731,
    end: 29137822,
  },
  {
    id: 'gnomad-sod1',
    label: 'gnomAD SOD1 (GRCh38 · 366 KB)',
    vcfUrl: './samples/gnomad_sod1_grch38.vcf.bgz',
    tbiUrl: './samples/gnomad_sod1_grch38.vcf.bgz.tbi',
    assembly: 'GRCh38',
    gene: 'SOD1',
    contig: 'chr21',
    start: 31659231,
    end: 31669393,
  },
  {
    id: 'gnomad-app',
    label: 'gnomAD APP (GRCh38 · 1.6 MB)',
    vcfUrl: './samples/gnomad_app_grch38.vcf.bgz',
    tbiUrl: './samples/gnomad_app_grch38.vcf.bgz.tbi',
    assembly: 'GRCh38',
    gene: 'APP',
    contig: 'chr21',
    start: 25866039,
    end: 26185281,
  },
  {
    id: 'yeast-gff3',
    label: 'Yeast chrXV (.gff3 Demo · 4 KB)',
    vcfUrl: './samples/yeast_s288c_chrXV.vcf.bgz',
    tbiUrl: './samples/yeast_s288c_chrXV.vcf.bgz.tbi',
    gff3Url: './samples/yeast_s288c_chrXV.gff3',
    assembly: 'custom',
    gene: 'IMD4',
    contig: 'chrXV',
    start: 712680,
    end: 715220,
  },
];

const UNINDEXED_WARN_BYTES = 150 * 1024 * 1024;

function toWidgetGeneModel(g: CanonicalGeneModel): GeneModel {
  return {
    symbol: g.symbol,
    transcript: g.transcript,
    assembly: g.assembly,
    contig: g.contig,
    strand: g.strand,
    cdsStart: g.cdsStart,
    cdsEnd: g.cdsEnd,
    exons: g.exons,
  };
}

async function fetchEnsemblGene(symbol: string, assembly: AssemblyId): Promise<GeneModel | null> {
  if (assembly === 'custom') return null;
  const host = assembly === 'GRCh37' ? 'https://grch37.rest.ensembl.org' : 'https://rest.ensembl.org';
  const species = assembly === 'mm39' ? 'mus_musculus' : 'homo_sapiens';
  try {
    const res = await fetch(`${host}/lookup/symbol/${species}/${encodeURIComponent(symbol)}?expand=1`, {
      headers: { Accept: 'application/json' },
    });
    if (!res.ok) return null;
    const data = await res.json();
    const transcripts = Array.isArray(data.Transcript) ? data.Transcript : [];
    const canonical =
      transcripts.find((t: { is_canonical?: number }) => t.is_canonical === 1) ?? transcripts[0];
    if (!canonical || !Array.isArray(canonical.Exon)) return null;
    const exons: Array<[number, number]> = canonical.Exon.map((e: { start: number; end: number }) => [
      e.start,
      e.end,
    ]).sort((a: [number, number], b: [number, number]) => a[0] - b[0]);
    const cdsStart = canonical.Translation?.start;
    const cdsEnd = canonical.Translation?.end;
    return {
      symbol: data.display_name || symbol.toUpperCase(),
      transcript: canonical.id || 'canonical',
      assembly,
      contig: String(data.seq_region_name || ''),
      strand: data.strand === -1 ? -1 : 1,
      cdsStart,
      cdsEnd,
      exons,
    };
  } catch {
    return null;
  }
}

type SortKey = 'pos' | 'af' | 'category';

export function App() {
  const fileInputRef = useRef<HTMLInputElement | null>(null);
  const gffInputRef = useRef<HTMLInputElement | null>(null);

  const [dragging, setDragging] = useState(false);
  const [loading, setLoading] = useState(false);
  const [statusMsg, setStatusMsg] = useState<string | null>(null);
  const [warnMsg, setWarnMsg] = useState<string | null>(null);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);

  // Active data source (indexed local/remote .vcf.gz+.tbi or unindexed local .vcf/.vcf.gz)
  const [sourceName, setSourceName] = useState<string>('');
  const [activeSampleId, setActiveSampleId] = useState<string | null>(null);
  const [activePresetId, setActivePresetId] = useState<string | null>(null);
  const [activeRemoteUrl, setActiveRemoteUrl] = useState<string | null>(null);
  const [tabixHandle, setTabixHandle] = useState<TabixReaderLike | null>(null);
  const [localParsed, setLocalParsed] = useState<LocalVcfParseResult | null>(null);

  // Live NCBI ClinVar overlay state (zero backend servers)
  const [clinvarOverlayOn, setClinvarOverlayOn] = useState<boolean>(false);
  const [clinvarOverlayLoading, setClinvarOverlayLoading] = useState<boolean>(false);
  const [clinvarOverlayErr, setClinvarOverlayErr] = useState<string | null>(null);
  const [clinvarOnlyFilter, setClinvarOnlyFilter] = useState<boolean>(false);
  const [clinvarOverlayInfo, setClinvarOverlayInfo] = useState<{
    matchesByKey: Map<string, ClinVarOverlayMatch>;
    matchedCount: number;
    pathogenicCount: number;
    clinvarCountInWindow: number;
    bytesRead: number;
    elapsedMs: number;
    assembly: 'GRCh38' | 'GRCh37';
  } | null>(null);

  // Remote URL controls & CORS/Share feedback
  const [remoteUrlInput, setRemoteUrlInput] = useState<string>('');
  const [remoteTbiInput, setRemoteTbiInput] = useState<string>('');
  const [hfTokenInput, setHfTokenInput] = useState<string>(() => {
    try {
      return sessionStorage.getItem(HF_TOKEN_STORAGE_KEY) || '';
    } catch {
      return '';
    }
  });
  const [corsSnippet, setCorsSnippet] = useState<string | null>(null);
  const [shareInfo, setShareInfo] = useState<{ url: string; commitSha?: string; copied: boolean } | null>(null);

  // Genomic window & gene state
  const [assembly, setAssembly] = useState<AssemblyId>('GRCh38');
  const [contig, setContig] = useState<string>('17');
  const [regionStart, setRegionStart] = useState<number>(41193653);
  const [regionEnd, setRegionEnd] = useState<number>(41281493);
  const [initialBounds, setInitialBounds] = useState<{ start: number; end: number }>({
    start: 41193653,
    end: 41281493,
  });
  const [geneQuery, setGeneQuery] = useState<string>('BRCA1');
  const [geneMenuOpen, setGeneMenuOpen] = useState<boolean>(false);
  const [isFilteringGene, setIsFilteringGene] = useState<boolean>(false);
  const geneComboRef = useRef<HTMLDivElement | null>(null);
  const [activeGene, setActiveGene] = useState<GeneModel | undefined>(undefined);
  const [customGenes, setCustomGenes] = useState<GeneModel[]>([]);

  useEffect(() => {
    const onDocClick = (e: MouseEvent) => {
      if (geneComboRef.current && !geneComboRef.current.contains(e.target as Node)) {
        setGeneMenuOpen(false);
        setIsFilteringGene(false);
      }
    };
    document.addEventListener('mousedown', onDocClick);
    return () => document.removeEventListener('mousedown', onDocClick);
  }, []);

  // Variants & genotypes in current window
  const [variants, setVariants] = useState<VisualVariant[]>([]);
  const [sampleNames, setSampleNames] = useState<string[]>([]);
  const [genotypesByIndex, setGenotypesByIndex] = useState<Map<number, string[]> | undefined>(undefined);
  const [selectedVariant, setSelectedVariant] = useState<VisualVariant | null>(null);

  // Filters & sorting for table + interactive tracks
  const [afBucket, setAfBucket] = useState<AfBucketId>('all');
  const [categoryFilter, setCategoryFilter] = useState<ImpactCategory | 'all'>('all');
  const [passOnly, setPassOnly] = useState<boolean>(false);
  const [tableSearch, setTableSearch] = useState<string>('');
  const [sortKey, setSortKey] = useState<SortKey>('pos');
  const [sortAsc, setSortAsc] = useState<boolean>(true);

  // Modals & studio UX toggles
  const [showSvgModal, setShowSvgModal] = useState<boolean>(false);
  const [showCliModal, setShowCliModal] = useState<boolean>(false);
  const modalRef = useRef<HTMLDivElement | null>(null);
  const prevFocusRef = useRef<HTMLElement | null>(null);
  useEffect(() => {
    if (!showSvgModal && !showCliModal) {
      if (prevFocusRef.current && document.contains(prevFocusRef.current)) {
        prevFocusRef.current.focus();
      }
      prevFocusRef.current = null;
      return;
    }
    prevFocusRef.current = document.activeElement instanceof HTMLElement ? document.activeElement : null;
    const focusTimer = window.setTimeout(() => {
      const container = modalRef.current;
      if (!container) return;
      const first = container.querySelector<HTMLElement>(
        'button:not([disabled]), [href], input:not([disabled]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])'
      );
      first?.focus();
    }, 0);
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') {
        setShowSvgModal(false);
        setShowCliModal(false);
        return;
      }
      if (e.key === 'Tab' && modalRef.current) {
        const focusables = Array.from(
          modalRef.current.querySelectorAll<HTMLElement>(
            'button:not([disabled]), [href], input:not([disabled]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])'
          )
        );
        if (focusables.length === 0) return;
        const first = focusables[0];
        const last = focusables[focusables.length - 1];
        if (e.shiftKey && document.activeElement === first) {
          e.preventDefault();
          last.focus();
        } else if (!e.shiftKey && document.activeElement === last) {
          e.preventDefault();
          first.focus();
        }
      }
    };
    window.addEventListener('keydown', onKey);
    return () => {
      window.clearTimeout(focusTimer);
      window.removeEventListener('keydown', onKey);
    };
  }, [showSvgModal, showCliModal]);
  const [sourceHeaderLines, setSourceHeaderLines] = useState<string[]>([]);
  const [truncationNotice, setTruncationNotice] = useState<string | null>(null);
  const [sourcePanelExpanded, setSourcePanelExpanded] = useState<boolean>(false);
  const [pinnedIds, setPinnedIds] = useState<string[]>([]);
  const [trackViewMode, setTrackViewMode] = useState<'lollipop' | 'density'>('lollipop');
  const [hasOpenedLollipop, setHasOpenedLollipop] = useState<boolean>(false);
  useEffect(() => {
    if (trackViewMode === 'lollipop') setHasOpenedLollipop(true);
  }, [trackViewMode]);

  const getVariantPinKey = useCallback((v: VisualVariant) => v.id || String(v.pos), []);
  const togglePinVariant = useCallback(
    (v: VisualVariant) => {
      const key = getVariantPinKey(v);
      setPinnedIds((prev) => (prev.includes(key) ? prev.filter((k) => k !== key) : [...prev, key]));
    },
    [getVariantPinKey]
  );

  const builtinGeneList = useMemo(() => listBuiltinGenes(assembly), [assembly]);

  const geneDropdownOptions = useMemo(() => {
    const all: Array<{ symbol: string; contig: string; exons: number; source: 'gff3' | 'builtin' }> = [
      ...customGenes.map((g) => ({
        symbol: g.symbol,
        contig: g.contig,
        exons: g.exons.length,
        source: 'gff3' as const,
      })),
      ...builtinGeneList.map((g) => ({
        symbol: g.symbol,
        contig: g.contig,
        exons: g.exons.length,
        source: 'builtin' as const,
      })),
    ];
    const dedup = new Map<string, (typeof all)[number]>();
    for (const item of all) {
      const k = item.symbol.toUpperCase();
      if (!dedup.has(k)) dedup.set(k, item);
    }
    const list = Array.from(dedup.values()).sort((a, b) => a.symbol.localeCompare(b.symbol));
    const q = geneQuery.trim().toLowerCase();
    // Key fix: only filter when the user is actively typing a new search string;
    // when opening the dropdown with a gene already selected, show ALL genes!
    if (!isFilteringGene || !q || q === activeGene?.symbol.toLowerCase()) {
      return list;
    }
    return list.filter(
      (g) => g.symbol.toLowerCase().includes(q) || g.contig.toLowerCase().includes(q)
    );
  }, [activeGene?.symbol, builtinGeneList, customGenes, geneQuery, isFilteringGene]);

  const loadWindowFromTabix = useCallback(
    async (handle: TabixReaderLike, targetContig: string, start: number, end: number) => {
      setLoading(true);
      setErrorMsg(null);
      setCorsSnippet(null);
      setTruncationNotice(null);
      try {
        const resolvedContig = handle.resolveContig(targetContig);
        const res = await handle.queryRegion(resolvedContig, start, end, { maxVariants: 50000 });
        setContig(resolvedContig);
        setRegionStart(start);
        setRegionEnd(end);
        setVariants(res.variants);
        setSourceHeaderLines(handle.headerLines);
        setSampleNames(handle.sampleNames);
        setGenotypesByIndex(res.genotypesByIndex);
        setSelectedVariant(res.variants[0] ?? null);
        setPinnedIds([]);
        setTrackViewMode(res.variants.length > 500 ? 'density' : 'lollipop');
        setSourcePanelExpanded(false);
        if (res.truncated) {
          setTruncationNotice(
            `Window truncated at ${res.variants.length.toLocaleString()} of ${res.totalInWindow.toLocaleString()} variants in ${resolvedContig}:${start.toLocaleString()}–${end.toLocaleString()}. Zoom into a narrower region for complete counts.`
          );
        }
        const isRemote = handle instanceof RemoteTabixVcfReader;
        const suffix = isRemote
          ? `${(res.bytesRead / 1024).toFixed(1)} KB streamed in ${res.sliceOps} Range reqs · 0 backend servers`
          : '0 bytes uploaded';
        setStatusMsg(
          `Loaded ${res.variants.length.toLocaleString()}${res.truncated ? ` (truncated from ${res.totalInWindow.toLocaleString()})` : ''} variants in ${resolvedContig}:${start.toLocaleString()}–${end.toLocaleString()} (${res.elapsedMs.toFixed(0)} ms · ${suffix})`
        );
      } catch (err) {
        if (err instanceof CorsBlockedError) {
          setErrorMsg(err.message);
          setCorsSnippet(err.corsSnippet);
        } else {
          setErrorMsg(err instanceof Error ? err.message : String(err));
        }
      } finally {
        setLoading(false);
      }
    },
    []
  );

  const applyWindowToLocalParsed = useCallback(
    (parsed: LocalVcfParseResult, targetContig: string, start: number, end: number) => {
      const inWin = parsed.variants.filter(
        (v) => contigsMatch(v.contig, targetContig) && v.pos >= start && v.pos <= end
      );
      setContig(targetContig);
      setRegionStart(start);
      setRegionEnd(end);
      setVariants(inWin);
      setSourceHeaderLines(parsed.headerLines);
      setSampleNames(parsed.sampleNames);
      setGenotypesByIndex(parsed.genotypesByIndex);
      setSelectedVariant(inWin[0] ?? null);
      if (parsed.truncated) {
        setTruncationNotice(
          `Unindexed local file truncated at ${parsed.totalVariantsParsed.toLocaleString()} records (file contains at least ${parsed.totalRecordsSeen.toLocaleString()} records). Select both ${parsed.fileName} and its .tbi index for complete random-access loading.`
        );
      } else {
        setTruncationNotice(null);
      }
      setStatusMsg(
        `Showing ${inWin.length.toLocaleString()} / ${parsed.variants.length.toLocaleString()}${parsed.truncated ? '+' : ''} local variants in ${targetContig}:${start.toLocaleString()}–${end.toLocaleString()} (0 bytes uploaded)`
      );
    },
    []
  );

  const handleLoadShowcase = useCallback(
    async (sample: ShowcaseSample) => {
      setLoading(true);
      setErrorMsg(null);
      setWarnMsg(null);
      setCorsSnippet(null);
      setShareInfo(null);
      setActiveSampleId(sample.id);
      setActivePresetId(null);
      setActiveRemoteUrl(null);
      setClinvarOverlayOn(false);
      setClinvarOverlayInfo(null);
      setClinvarOnlyFilter(false);
      setClinvarOverlayErr(null);
      setCategoryFilter('all');
      setAfBucket('all');
      setPassOnly(false);
      setTableSearch('');
      setPinnedIds([]);
      try {
        const [vcfRes, tbiRes, gff3Res] = await Promise.all([
          fetch(sample.vcfUrl),
          fetch(sample.tbiUrl),
          sample.gff3Url ? fetch(sample.gff3Url) : Promise.resolve(null),
        ]);
        if (!vcfRes.ok || !tbiRes.ok) {
          throw new Error(`Could not fetch sample ${sample.label} (${vcfRes.status}/${tbiRes.status})`);
        }
        const [vcfBlob, tbiBlob, gff3Text] = await Promise.all([
          vcfRes.blob(),
          tbiRes.blob(),
          gff3Res && gff3Res.ok ? gff3Res.text() : Promise.resolve(null),
        ]);
        const vcfFile = new File([vcfBlob], sample.vcfUrl.split('/').pop() || 'sample.vcf.gz');
        const tbiFile = new File([tbiBlob], sample.tbiUrl.split('/').pop() || 'sample.vcf.gz.tbi');

        const handle = await LocalTabixVcfReader.open(vcfFile, tbiFile);
        setTabixHandle(handle);
        setLocalParsed(null);
        setSourceName(vcfFile.name);
        setAssembly(sample.assembly);
        setGeneQuery(sample.gene);
        let resolvedGene: GeneModel | undefined;
        if (gff3Text) {
          const parsedGenes = parseGff3GeneModels(gff3Text, { assembly: sample.assembly });
          setCustomGenes(parsedGenes);
          resolvedGene =
            parsedGenes.find((g) => g.symbol.toUpperCase() === sample.gene.toUpperCase()) ??
            parsedGenes[0];
        } else {
          setCustomGenes([]);
          const found = lookupCanonicalGene(sample.gene, sample.assembly);
          resolvedGene = found ? toWidgetGeneModel(found) : undefined;
        }
        setActiveGene(resolvedGene);
        setInitialBounds({ start: sample.start, end: sample.end });
        await loadWindowFromTabix(handle, sample.contig, sample.start, sample.end);
      } catch (err) {
        setErrorMsg(err instanceof Error ? err.message : String(err));
        setLoading(false);
      }
    },
    [loadWindowFromTabix]
  );

  const handleOpenRemoteUrl = useCallback(
    async (
      rawUrl: string,
      opts: {
        tbiUrl?: string;
        bearerToken?: string;
        gene?: string;
        region?: string;
        assembly?: AssemblyId;
        presetId?: string | null;
      } = {}
    ) => {
      const normalized = normalizeRemoteVcfUrl(rawUrl);
      if (!normalized) return;
      setLoading(true);
      setErrorMsg(null);
      setWarnMsg(null);
      setCorsSnippet(null);
      setShareInfo(null);
      setActiveSampleId(null);
      setActivePresetId(opts.presetId ?? null);
      setClinvarOverlayOn(false);
      setClinvarOverlayInfo(null);
      setClinvarOnlyFilter(false);
      setClinvarOverlayErr(null);
      setCategoryFilter('all');
      setAfBucket('all');
      setPassOnly(false);
      setTableSearch('');
      setPinnedIds([]);
      setCustomGenes([]);

      const isHfHost = isTrustedHuggingFaceUrl(normalized);
      const token = isHfHost && !opts.presetId ? (opts.bearerToken ?? hfTokenInput).trim() : '';
      if (token && isHfHost) {
        try {
          sessionStorage.setItem(HF_TOKEN_STORAGE_KEY, token);
        } catch {
          // ignore storage errors
        }
      }

      try {
        const handle = await RemoteTabixVcfReader.open(normalized, {
          tbiUrl: opts.tbiUrl ?? (remoteTbiInput.trim() || undefined),
          bearerToken: isHfHost && token ? token : undefined,
        });
        setTabixHandle(handle);
        setLocalParsed(null);
        setActiveRemoteUrl(handle.vcfUrl);
        setRemoteUrlInput(handle.vcfUrl);
        setSourceName(handle.fileName);

        const targetAsm: AssemblyId =
          opts.assembly ??
          (handle.assembly === 'GRCh37' || handle.assembly === 'GRCh38' ? handle.assembly : 'GRCh38');
        setAssembly(targetAsm);

        // Priority 1: explicit region
        if (opts.region) {
          const parsed = parseRegionString(opts.region);
          if (parsed) {
            const overlap = findGeneOverlappingRegion(
              parsed.contig,
              parsed.start,
              parsed.end,
              targetAsm
            );
            setActiveGene(overlap ? toWidgetGeneModel(overlap) : undefined);
            setGeneQuery(opts.gene || overlap?.symbol || opts.region);
            setInitialBounds({ start: parsed.start, end: parsed.end });
            await loadWindowFromTabix(handle, parsed.contig, parsed.start, parsed.end);
            return;
          }
        }

        // Priority 2: explicit gene
        if (opts.gene) {
          let resolved: GeneModel | undefined;
          const builtin = lookupCanonicalGene(opts.gene, targetAsm);
          if (builtin) resolved = toWidgetGeneModel(builtin);
          if (!resolved && targetAsm !== 'custom') {
            const ensembl = await fetchEnsemblGene(opts.gene, targetAsm);
            if (ensembl) resolved = ensembl;
          }
          if (resolved && resolved.exons.length > 0) {
            const gStart = Math.min(...resolved.exons.map((e) => e[0]));
            const gEnd = Math.max(...resolved.exons.map((e) => e[1]));
            const pad = Math.round((gEnd - gStart) * 0.05);
            const s = Math.max(1, gStart - pad);
            const e = gEnd + pad;
            setGeneQuery(resolved.symbol);
            setActiveGene(resolved);
            setInitialBounds({ start: s, end: e });
            await loadWindowFromTabix(handle, resolved.contig, s, e);
            return;
          }
        }

        // Priority 3: first canonical gene matching first contig in remote index
        const firstContig = handle.contigs[0] ?? '17';
        const matchingGene = listBuiltinGenes(targetAsm).find((g) => contigsMatch(g.contig, firstContig));
        if (matchingGene) {
          const pad = Math.round((matchingGene.end - matchingGene.start) * 0.05);
          const s = Math.max(1, matchingGene.start - pad);
          const e = matchingGene.end + pad;
          setGeneQuery(matchingGene.symbol);
          setActiveGene(toWidgetGeneModel(matchingGene));
          setInitialBounds({ start: s, end: e });
          await loadWindowFromTabix(handle, firstContig, s, e);
        } else {
          setActiveGene(undefined);
          setGeneQuery(`${firstContig}:1-250000`);
          setInitialBounds({ start: 1, end: 250000 });
          await loadWindowFromTabix(handle, firstContig, 1, 250000);
        }
      } catch (err) {
        if (err instanceof CorsBlockedError) {
          setErrorMsg(err.message);
          setCorsSnippet(err.corsSnippet);
        } else {
          setErrorMsg(err instanceof Error ? err.message : String(err));
        }
        setLoading(false);
      }
    },
    [hfTokenInput, loadWindowFromTabix, remoteTbiInput]
  );

  const handleLoadLivePreset = useCallback(
    (preset: LivePublicPreset) => {
      void handleOpenRemoteUrl(preset.url, {
        gene: preset.gene,
        assembly: preset.assembly,
        presetId: preset.id,
      });
    },
    [handleOpenRemoteUrl]
  );

  const handleSharePaperLink = useCallback(async () => {
    if (!activeRemoteUrl) return;
    const token = hfTokenInput.trim() || undefined;
    const resolved = await resolveHuggingFaceCommitUrl(activeRemoteUrl, token);
    const params = new URLSearchParams();
    params.set('url', resolved.pinnedUrl);
    if (remoteTbiInput.trim()) params.set('tbi', remoteTbiInput.trim());
    if (activeGene?.symbol) params.set('gene', activeGene.symbol);
    else params.set('region', `${contig}:${regionStart}-${regionEnd}`);
    params.set('assembly', assembly);

    const shareUrl = `${window.location.origin}${window.location.pathname}?${params.toString()}`;
    let copied = false;
    try {
      await navigator.clipboard.writeText(shareUrl);
      copied = true;
    } catch {
      copied = false;
    }
    setShareInfo({ url: shareUrl, commitSha: resolved.commitSha, copied });
  }, [activeGene, activeRemoteUrl, assembly, contig, hfTokenInput, regionEnd, regionStart, remoteTbiInput]);

  // On mount: scrub #hf_token= into sessionStorage, then load ?url=/?hf= or default BRCA1 sample
  useEffect(() => {
    let tokenFromHash = '';
    if (window.location.hash) {
      const hashParams = new URLSearchParams(window.location.hash.replace(/^#/, ''));
      const tok = hashParams.get('hf_token') || hashParams.get('token');
      if (tok) {
        tokenFromHash = tok.trim();
        try {
          sessionStorage.setItem(HF_TOKEN_STORAGE_KEY, tokenFromHash);
        } catch {
          // ignore
        }
        setHfTokenInput(tokenFromHash);
        window.history.replaceState(null, '', window.location.pathname + window.location.search);
      }
    }

    const qs = new URLSearchParams(window.location.search);
    const urlParam = qs.get('url');
    const hfParam = qs.get('hf');
    const initialRemote = urlParam || (hfParam ? (hfParam.startsWith('hf:') ? hfParam : `hf:${hfParam}`) : '');

    if (initialRemote) {
      const asmRaw = qs.get('assembly');
      const asmParam: AssemblyId | undefined =
        asmRaw === 'GRCh38' || asmRaw === 'GRCh37' || asmRaw === 'mm39' || asmRaw === 'custom'
          ? asmRaw
          : undefined;
      const storedToken =
        tokenFromHash ||
        (() => {
          try {
            return sessionStorage.getItem(HF_TOKEN_STORAGE_KEY) || '';
          } catch {
            return '';
          }
        })();
      void handleOpenRemoteUrl(initialRemote, {
        tbiUrl: qs.get('tbi') || undefined,
        bearerToken: storedToken || undefined,
        gene: qs.get('gene') || undefined,
        region: qs.get('region') || undefined,
        assembly: asmParam,
      });
      return;
    }

    void handleLoadShowcase(SHOWCASE_SAMPLES[0]);
    // Run once on initial mount
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const handleFiles = useCallback(
    async (fileList: FileList | File[]) => {
      const files = Array.from(fileList);
      if (files.length === 0) return;
      setErrorMsg(null);
      setWarnMsg(null);
      setCorsSnippet(null);
      setShareInfo(null);
      if (files.some((f) => /\.(vcf|vcf\.gz|vcf\.bgz)$/i.test(f.name))) {
        setActiveRemoteUrl(null);
      }

      // Handle optional .gff3 files
      const gffFile = files.find((f) => /\.(gff3?|gff\.txt)$/i.test(f.name));
      let newlyParsedGenes: GeneModel[] = [];
      if (gffFile) {
        const text = await gffFile.text();
        newlyParsedGenes = parseGff3GeneModels(text, { assembly: 'custom' });
        if (newlyParsedGenes.length > 0) {
          setCustomGenes(newlyParsedGenes);
          setStatusMsg(`Loaded ${newlyParsedGenes.length.toLocaleString()} custom gene models from ${gffFile.name}`);
        } else {
          setWarnMsg(`No gene/exon features found in ${gffFile.name}.`);
        }
      }

      const vcfFile = files.find((f) => /\.(vcf|vcf\.gz|vcf\.bgz)$/i.test(f.name));
      const tbiFile = files.find((f) => /\.tbi$/i.test(f.name));
      if (!vcfFile) return;

      setActiveSampleId(null);
      setActivePresetId(null);
      setClinvarOverlayOn(false);
      setClinvarOverlayInfo(null);
      setClinvarOnlyFilter(false);
      setClinvarOverlayErr(null);
      setCategoryFilter('all');
      setAfBucket('all');
      setPassOnly(false);
      setTableSearch('');
      setPinnedIds([]);
      setLoading(true);
      try {
        if (tbiFile) {
          const handle = await LocalTabixVcfReader.open(vcfFile, tbiFile);
          setTabixHandle(handle);
          setLocalParsed(null);
          setSourceName(vcfFile.name);
          const detectedAsm: AssemblyId =
            handle.assembly === 'GRCh37' || handle.assembly === 'GRCh38'
              ? handle.assembly
              : newlyParsedGenes.length > 0
              ? 'custom'
              : assembly;
          setAssembly(detectedAsm);

          const firstContig = handle.contigs[0] ?? '17';
          const matchingCustom = newlyParsedGenes.find(
            (g) => contigsMatch(g.contig, firstContig) && g.exons.length > 0
          );
          if (matchingCustom) {
            const gStart = Math.min(...matchingCustom.exons.map((e) => e[0]));
            const gEnd = Math.max(...matchingCustom.exons.map((e) => e[1]));
            const pad = Math.round((gEnd - gStart) * 0.05);
            const s = Math.max(1, gStart - pad);
            const e = gEnd + pad;
            setGeneQuery(matchingCustom.symbol);
            setActiveGene(matchingCustom);
            setInitialBounds({ start: s, end: e });
            await loadWindowFromTabix(handle, firstContig, s, e);
            return;
          }
          const matchingGene = listBuiltinGenes(detectedAsm).find((g) => contigsMatch(g.contig, firstContig));
          if (matchingGene) {
            const pad = Math.round((matchingGene.end - matchingGene.start) * 0.05);
            const s = Math.max(1, matchingGene.start - pad);
            const e = matchingGene.end + pad;
            setGeneQuery(matchingGene.symbol);
            setActiveGene(toWidgetGeneModel(matchingGene));
            setInitialBounds({ start: s, end: e });
            await loadWindowFromTabix(handle, firstContig, s, e);
          } else {
            setInitialBounds({ start: 1, end: 250000 });
            await loadWindowFromTabix(handle, firstContig, 1, 250000);
          }
          return;
        }

        // Unindexed local .vcf / .vcf.gz
        if (vcfFile.size > UNINDEXED_WARN_BYTES) {
          setWarnMsg(
            `${vcfFile.name} is ${(vcfFile.size / (1024 * 1024)).toFixed(0)} MB without a .tbi index. Select both the .vcf.gz and its .tbi file together for instant multi-GB random-access seeking.`
          );
        }
        const parsed = await parseLocalVcfFile(vcfFile, { maxVariants: 50000 });
        setLocalParsed(parsed);
        setTabixHandle(null);
        setSourceName(vcfFile.name);
        const detectedAsm: AssemblyId =
          parsed.assembly === 'GRCh37' || parsed.assembly === 'GRCh38'
            ? parsed.assembly
            : newlyParsedGenes.length > 0
            ? 'custom'
            : assembly;
        setAssembly(detectedAsm);

        const customOverlap = newlyParsedGenes.find(
          (g) =>
            contigsMatch(g.contig, parsed.contig) &&
            g.exons.length > 0 &&
            Math.max(...g.exons.map((e) => e[1])) >= parsed.minPos &&
            Math.min(...g.exons.map((e) => e[0])) <= parsed.maxPos
        );
        if (customOverlap) {
          setActiveGene(customOverlap);
          setGeneQuery(customOverlap.symbol);
        } else {
          const overlap = findGeneOverlappingRegion(parsed.contig, parsed.minPos, parsed.maxPos, detectedAsm);
          setActiveGene(overlap ? toWidgetGeneModel(overlap) : undefined);
          if (overlap) setGeneQuery(overlap.symbol);
        }
        setInitialBounds({ start: parsed.minPos, end: parsed.maxPos });
        applyWindowToLocalParsed(parsed, parsed.contig, parsed.minPos, parsed.maxPos);
      } catch (err) {
        setErrorMsg(err instanceof Error ? err.message : String(err));
      } finally {
        setLoading(false);
      }
    },
    [applyWindowToLocalParsed, assembly, loadWindowFromTabix]
  );

  const handleNavigate = useCallback(
    async (rawQuery: string, targetAssembly: AssemblyId = assembly) => {
      const q = rawQuery.trim();
      if (!q) return;
      setErrorMsg(null);
      setWarnMsg(null);

      // If viewing a single-gene showcase sample and the user picks another showcase gene,
      // seamlessly switch to that showcase sample so they immediately see real variants.
      if (activeSampleId) {
        const matchingSample = SHOWCASE_SAMPLES.find(
          (s) => s.gene.toUpperCase() === q.toUpperCase()
        );
        if (matchingSample && matchingSample.id !== activeSampleId) {
          await handleLoadShowcase(matchingSample);
          return;
        }
      }

      // 1. Check direct region chr:start-end
      const parsedReg = parseRegionString(q);
      if (parsedReg) {
        const overlap =
          customGenes.find(
            (g) =>
              contigsMatch(g.contig, parsedReg.contig) &&
              g.exons.length > 0 &&
              Math.max(...g.exons.map((e) => e[1])) >= parsedReg.start &&
              Math.min(...g.exons.map((e) => e[0])) <= parsedReg.end
          ) ??
          (() => {
            const b = findGeneOverlappingRegion(
              parsedReg.contig,
              parsedReg.start,
              parsedReg.end,
              targetAssembly
            );
            return b ? toWidgetGeneModel(b) : undefined;
          })();
        setActiveGene(overlap);
        setInitialBounds({ start: parsedReg.start, end: parsedReg.end });
        if (tabixHandle) {
          await loadWindowFromTabix(tabixHandle, parsedReg.contig, parsedReg.start, parsedReg.end);
        } else if (localParsed) {
          applyWindowToLocalParsed(localParsed, parsedReg.contig, parsedReg.start, parsedReg.end);
        }
        return;
      }

      // 2. Check custom GFF3 genes, then built-in canonical gene index, then live Ensembl REST
      let resolved: GeneModel | undefined = customGenes.find(
        (g) => g.symbol.toUpperCase() === q.toUpperCase()
      );
      if (!resolved) {
        const builtin = lookupCanonicalGene(q, targetAssembly);
        if (builtin) resolved = toWidgetGeneModel(builtin);
      }
      if (!resolved && targetAssembly !== 'custom') {
        setLoading(true);
        const ensembl = await fetchEnsemblGene(q, targetAssembly);
        setLoading(false);
        if (ensembl) resolved = ensembl;
      }
      if (!resolved) {
        const suggestions = suggestSimilarGenes(q, targetAssembly, 5);
        setErrorMsg(
          `Gene "${q}" not found in ${targetAssembly}.${
            suggestions.length > 0 ? ` Did you mean: ${suggestions.join(', ')}?` : ''
          } You can also enter a chr:start-end region or drop a .gff3 file.`
        );
        return;
      }

      const gStart = Math.min(...resolved.exons.map((e) => e[0]));
      const gEnd = Math.max(...resolved.exons.map((e) => e[1]));
      const pad = Math.round((gEnd - gStart) * 0.05);
      const s = Math.max(1, gStart - pad);
      const e = gEnd + pad;
      setActiveGene(resolved);
      setInitialBounds({ start: s, end: e });

      if (tabixHandle) {
        await loadWindowFromTabix(tabixHandle, resolved.contig, s, e);
      } else if (localParsed) {
        applyWindowToLocalParsed(localParsed, resolved.contig, s, e);
      }
    },
    [activeSampleId, applyWindowToLocalParsed, assembly, customGenes, handleLoadShowcase, loadWindowFromTabix, localParsed, tabixHandle]
  );

  const handleZoom = useCallback(
    async (factor: number) => {
      const span = Math.max(100, regionEnd - regionStart);
      const center = Math.round((regionStart + regionEnd) / 2);
      const half = Math.max(50, Math.round((span * factor) / 2));
      const nextStart = Math.max(1, center - half);
      const nextEnd = center + half;
      if (tabixHandle) {
        await loadWindowFromTabix(tabixHandle, contig, nextStart, nextEnd);
      } else if (localParsed) {
        applyWindowToLocalParsed(localParsed, contig, nextStart, nextEnd);
      } else {
        setRegionStart(nextStart);
        setRegionEnd(nextEnd);
      }
    },
    [applyWindowToLocalParsed, contig, loadWindowFromTabix, localParsed, regionEnd, regionStart, tabixHandle]
  );

  const handleBrushRange = useCallback(
    async (start: number, end: number) => {
      if (end - start < 20) return;
      if (tabixHandle) {
        await loadWindowFromTabix(tabixHandle, contig, Math.round(start), Math.round(end));
      } else if (localParsed) {
        applyWindowToLocalParsed(localParsed, contig, Math.round(start), Math.round(end));
      }
    },
    [applyWindowToLocalParsed, contig, loadWindowFromTabix, localParsed, tabixHandle]
  );

  const isSourceAlreadyClinvar = Boolean(
    activeSampleId?.startsWith('clinvar-') ||
      activeRemoteUrl?.includes('ftp.ncbi.nlm.nih.gov/pub/clinvar')
  );
  const canOverlayClinvar =
    variants.length > 0 &&
    !isSourceAlreadyClinvar &&
    (assembly === 'GRCh38' || assembly === 'GRCh37');

  useEffect(() => {
    if (!clinvarOverlayOn) return;
    if (!canOverlayClinvar || (assembly !== 'GRCh38' && assembly !== 'GRCh37')) {
      setClinvarOverlayOn(false);
      setClinvarOverlayInfo(null);
      setClinvarOnlyFilter(false);
      return;
    }
    let cancelled = false;
    setClinvarOverlayLoading(true);
    setClinvarOverlayErr(null);

    queryLiveClinVarRegion(assembly, contig, regionStart, regionEnd)
      .then((res) => {
        if (cancelled) return;
        let matchedCount = 0;
        let pathogenicCount = 0;
        for (const v of variants) {
          const hit =
            res.matchesByKey.get(normalizeAlleleKey(v.pos, v.ref, v.alt)) ??
            res.matchesByKey.get(`${v.pos}:${v.ref.toUpperCase()}:${v.alt.toUpperCase()}`);
          if (hit) {
            matchedCount += 1;
            if (hit.category === 'pathogenic' || hit.category === 'likely_pathogenic') {
              pathogenicCount += 1;
            }
          }
        }
        setClinvarOverlayInfo({
          matchesByKey: res.matchesByKey,
          matchedCount,
          pathogenicCount,
          clinvarCountInWindow: res.clinvarCountInWindow,
          bytesRead: res.bytesRead,
          elapsedMs: res.elapsedMs,
          assembly,
        });
      })
      .catch((err) => {
        if (cancelled) return;
        setClinvarOverlayErr(err instanceof Error ? err.message : String(err));
        setClinvarOverlayInfo(null);
      })
      .finally(() => {
        if (!cancelled) setClinvarOverlayLoading(false);
      });

    return () => {
      cancelled = true;
    };
  }, [clinvarOverlayOn, canOverlayClinvar, assembly, contig, regionStart, regionEnd, variants]);

  const getClinvarHit = useCallback(
    (v: VisualVariant): ClinVarOverlayMatch | undefined => {
      if (!clinvarOverlayOn || !clinvarOverlayInfo) return undefined;
      return (
        clinvarOverlayInfo.matchesByKey.get(normalizeAlleleKey(v.pos, v.ref, v.alt)) ??
        clinvarOverlayInfo.matchesByKey.get(`${v.pos}:${v.ref.toUpperCase()}:${v.alt.toUpperCase()}`)
      );
    },
    [clinvarOverlayOn, clinvarOverlayInfo]
  );

  const displayVariants = useMemo(() => {
    if (!clinvarOverlayOn || !clinvarOverlayInfo) return variants;
    return variants.map((v) => {
      const hit =
        clinvarOverlayInfo.matchesByKey.get(normalizeAlleleKey(v.pos, v.ref, v.alt)) ??
        clinvarOverlayInfo.matchesByKey.get(`${v.pos}:${v.ref.toUpperCase()}:${v.alt.toUpperCase()}`);
      if (!hit) return v;
      return {
        ...v,
        id: v.id || hit.variationId,
        clnsig: v.clnsig || hit.clnsig,
        clndn: v.clndn || hit.clndn,
        category: hit.category !== 'other' ? hit.category : v.category,
        color: hit.category !== 'other' ? hit.color : v.color,
      };
    });
  }, [variants, clinvarOverlayOn, clinvarOverlayInfo]);

  const deferredTableSearch = useDeferredValue(tableSearch);

  const filteredVariants = useMemo(() => {
    let base = filterVisualVariants(displayVariants, {
      afBucket,
      category: categoryFilter,
      passOnly,
      query: deferredTableSearch,
    });
    if (clinvarOverlayOn && clinvarOnlyFilter) {
      base = base.filter((v) => Boolean(getClinvarHit(v)));
    }
    const sorted = [...base].sort((a, b) => {
      let cmp = 0;
      if (sortKey === 'pos') cmp = a.pos - b.pos;
      else if (sortKey === 'af') {
        const aMissing = a.af === undefined || !Number.isFinite(a.af);
        const bMissing = b.af === undefined || !Number.isFinite(b.af);
        if (aMissing && bMissing) cmp = a.pos - b.pos;
        else if (aMissing) return 1;
        else if (bMissing) return -1;
        else cmp = (a.af as number) - (b.af as number);
      } else cmp = CATEGORY_META[a.category].order - CATEGORY_META[b.category].order;
      return sortAsc ? cmp : -cmp;
    });
    return sorted;
  }, [
    displayVariants,
    afBucket,
    categoryFilter,
    passOnly,
    deferredTableSearch,
    clinvarOverlayOn,
    clinvarOnlyFilter,
    getClinvarHit,
    sortKey,
    sortAsc,
  ]);

  // Keep selectedVariant synced ONLY when filteredVariants changes (O(1) on row click)
  useEffect(() => {
    if (filteredVariants.length === 0) {
      setSelectedVariant(null);
      return;
    }
    setSelectedVariant((prev) => {
      if (!prev) return filteredVariants[0];
      const match = filteredVariants.find(
        (v) => v.index === prev.index && v.pos === prev.pos && v.alt === prev.alt
      );
      if (!match) return filteredVariants[0];
      return match === prev ? prev : match;
    });
  }, [filteredVariants]);

  const genotypeSlice = useMemo(() => {
    if (!genotypesByIndex || sampleNames.length === 0 || filteredVariants.length === 0) return null;
    const rows: string[][] = [];
    const sliceVars = filteredVariants.slice(0, 120);
    for (const v of sliceVars) {
      const gt = genotypesByIndex.get(v.index);
      if (gt) rows.push(gt);
    }
    if (rows.length === 0) return null;
    return { variants: sliceVars, genotypes: rows };
  }, [filteredVariants, genotypesByIndex, sampleNames]);

  const kpiStats = useMemo(() => {
    let highImpact = 0;
    let missense = 0;
    let synonymous = 0;
    let singletons = 0;
    let missingAfCount = 0;
    let homozygotes = 0;
    let hasHomField = false;
    for (const v of filteredVariants) {
      if (v.category === 'pathogenic' || v.category === 'likely_pathogenic' || v.category === 'plof') {
        highImpact++;
      } else if (v.category === 'missense') {
        missense++;
      } else if (v.category === 'synonymous') {
        synonymous++;
      }
      if (v.af === undefined && v.ac === undefined) {
        missingAfCount++;
      } else if (v.ac !== undefined ? v.ac <= 1 : v.af === 0) {
        singletons++;
      }
      if (v.nhomalt !== undefined) {
        hasHomField = true;
        homozygotes += v.nhomalt;
      }
    }
    return {
      total: filteredVariants.length,
      highImpact,
      missense,
      synonymous,
      singletons,
      missingAfCount,
      homozygotes,
      hasHomField,
    };
  }, [filteredVariants]);

  const [tableLimit, setTableLimit] = useState<number>(100);
  useEffect(() => {
    setTableLimit(100);
  }, [filteredVariants]);

  const visibleTableRows = useMemo(
    () => filteredVariants.slice(0, tableLimit),
    [filteredVariants, tableLimit]
  );
  const pinnedSet = useMemo(() => new Set(pinnedIds), [pinnedIds]);

  const densityPreviewSvg = useMemo(() => {
    if (filteredVariants.length === 0) return null;
    try {
      const canonical: CanonicalGeneModel | undefined =
        activeGene && activeGene.exons.length > 0
          ? {
              symbol: activeGene.symbol,
              transcript: activeGene.transcript,
              assembly:
                activeGene.assembly === 'GRCh38' || activeGene.assembly === 'GRCh37' || activeGene.assembly === 'mm39'
                  ? activeGene.assembly
                  : assembly,
              contig: activeGene.contig,
              start: Math.min(...activeGene.exons.map((e) => e[0])),
              end: Math.max(...activeGene.exons.map((e) => e[1])),
              strand: activeGene.strand,
              cdsStart: activeGene.cdsStart,
              cdsEnd: activeGene.cdsEnd,
              exons: activeGene.exons,
            }
          : undefined;
      const res = renderFigureSvg(
        {
          region: { contig, start: regionStart, end: regionEnd },
          ...(canonical ? { gene: canonical.symbol } : {}),
          assembly,
          filters: { ...(pinnedIds.length > 0 ? { highlightIds: pinnedIds } : {}) },
          layout: {
            widthMm: 180,
            mode: 'density',
            intronScale: canonical && canonical.exons.length >= 2 ? 'compressed' : 'linear',
          },
          title: activeGene
            ? `${activeGene.symbol} (${activeGene.transcript} · ${assembly})`
            : `${contig}:${regionStart.toLocaleString('en-US')}–${regionEnd.toLocaleString('en-US')}`,
        },
        filteredVariants.map((v) => ({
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
        { gene: canonical }
      );
      return res.svg.replace(/<svg /, '<svg style="width:100%;height:auto;max-height:360px;" ');
    } catch {
      return null;
    }
  }, [filteredVariants, activeGene, assembly, contig, regionStart, regionEnd, pinnedIds]);

  const downloadBlob = (content: string, filename: string, mime: string) => {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  };

  const toggleSort = (key: SortKey) => {
    if (sortKey === key) setSortAsc((v) => !v);
    else {
      setSortKey(key);
      setSortAsc(true);
    }
  };

  const showFullDropzone = !sourceName || sourcePanelExpanded;

  return (
    <div
      className="vf-shell"
      onDragOver={(e) => {
        e.preventDefault();
        if (!dragging) setDragging(true);
      }}
      onDragLeave={(e) => {
        if (e.currentTarget === e.target) setDragging(false);
      }}
      onDrop={(e) => {
        e.preventDefault();
        setDragging(false);
        if (e.dataTransfer.files?.length) void handleFiles(e.dataTransfer.files);
      }}
    >
      {dragging && (
        <div className="vf-drop-overlay">
          <div className="vf-drop-overlay-card">
            Drop <code>.vcf</code> / <code>.vcf.gz</code> (+ <code>.tbi</code>) or <code>.gff3</code> anywhere
          </div>
        </div>
      )}

      {/* Hidden file inputs always mounted for 1-click access from compact bar or dropzone */}
      <input
        ref={fileInputRef}
        type="file"
        multiple
        accept=".vcf,.gz,.bgz,.tbi,.gff,.gff3"
        style={{ display: 'none' }}
        onChange={(e) => {
          if (e.target.files?.length) void handleFiles(e.target.files);
          e.target.value = '';
        }}
      />
      <input
        ref={gffInputRef}
        type="file"
        accept=".gff,.gff3"
        style={{ display: 'none' }}
        onChange={(e) => {
          if (e.target.files?.length) void handleFiles(e.target.files);
          e.target.value = '';
        }}
      />

      <header className="vf-header">
        <div className="vf-brand">
          <h1>vcffig</h1>
          <span className="vf-local-badge">
            {activeRemoteUrl
              ? '● Direct remote stream — 0 backend servers'
              : '● 100% local in browser — 0 bytes uploaded'}
          </span>
        </div>
        <div className="vf-nav-links">
          <button type="button" className="vf-link-btn" onClick={() => setShowCliModal(true)}>
            CLI &amp; Agent Skill
          </button>
          <a
            className="vf-link-btn"
            href="https://github.com/seanyang0813/vcffig"
            target="_blank"
            rel="noreferrer"
          >
            GitHub ↗
          </a>
        </div>
      </header>

      {/* Compact Source Bar when loaded (keeps track & table above the fold!) */}
      {!showFullDropzone ? (
        <section className="vf-source-bar">
          <div style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap', width: '100%' }}>
            <button
              type="button"
              className="vf-btn vf-btn-primary"
              style={{ padding: '5px 11px', fontSize: 12.5 }}
              onClick={() => fileInputRef.current?.click()}
            >
              Open .vcf.gz (+ .tbi)
            </button>
            <button
              type="button"
              className="vf-btn"
              style={{ padding: '5px 10px', fontSize: 12.5 }}
              onClick={() => gffInputRef.current?.click()}
            >
              + .gff3
            </button>
            <button
              type="button"
              className="vf-btn"
              style={{ padding: '5px 10px', fontSize: 12.5 }}
              onClick={() => setSourcePanelExpanded(true)}
            >
              HF / Remote URL ▾
            </button>
            <div className="vf-source-pills" style={{ flex: '1 1 320px' }}>
              <span className="vf-demo-label">Samples:</span>
              {SHOWCASE_SAMPLES.map((s) => (
                <button
                  key={s.id}
                  type="button"
                  className={`vf-pill${activeSampleId === s.id ? ' active' : ''}`}
                  onClick={() => void handleLoadShowcase(s)}
                >
                  {s.label}
                </button>
              ))}
            </div>
          </div>
          <div className="vf-source-pills" style={{ width: '100%', paddingTop: 4, borderTop: '1px solid #f1f5f9' }}>
            <span className="vf-demo-label">Live Public (0-server):</span>
            {LIVE_PUBLIC_PRESETS.map((p) => (
              <button
                key={p.id}
                type="button"
                className={`vf-pill${activePresetId === p.id ? ' active' : ''}`}
                onClick={() => handleLoadLivePreset(p)}
              >
                <span className="vf-live-dot" aria-hidden="true" />
                {p.label}
              </button>
            ))}
          </div>
        </section>
      ) : (
        <section className={`vf-dropzone${dragging ? ' dragging' : ''}`}>
          <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', marginBottom: 4 }}>
            <div style={{ flex: 1 }} />
            <h2 style={{ margin: 0 }}>Drop a local VCF or stream directly from NCBI / AWS / Hugging Face / S3</h2>
            <div style={{ flex: 1, textAlign: 'right' }}>
              {sourceName && (
                <button
                  type="button"
                  className="vf-btn"
                  style={{ padding: '4px 9px', fontSize: 12 }}
                  onClick={() => setSourcePanelExpanded(false)}
                >
                  Collapse ▲
                </button>
              )}
            </div>
          </div>
          <p>
            Supports unindexed <code>.vcf</code> / <code>.vcf.gz</code> (up to ~150 MB), paired{' '}
            <code>.vcf.gz</code> + <code>.tbi</code> (instant multi-GB seeking via{' '}
            <code>Blob.slice()</code> or HTTP <code>Range</code>), and optional <code>.gff3</code>{' '}
            gene tracks. Zero custom formats, zero WASM, zero backend servers.
          </p>
          <p style={{ fontSize: 12.5, marginTop: -6 }}>
            <strong>Publishing a paper?</strong> Host your standard <code>.vcf.gz</code> + <code>.tbi</code> on{' '}
            <strong>Hugging Face Datasets</strong> for free multi-GB storage, a mintable{' '}
            <strong>DataCite DOI</strong>, and immutable 40-char commit SHA links — a permanent $0 interactive
            paper viewer that never dies like a lab server (unlike Zenodo, which has no VCF preview and blocks
            browser CORS+Range streaming).
          </p>
          <div className="vf-drop-actions">
            <button
              type="button"
              className="vf-btn vf-btn-primary"
              onClick={() => fileInputRef.current?.click()}
            >
              Select .vcf.gz (+ .tbi)
            </button>
            <button
              type="button"
              className="vf-btn"
              onClick={() => gffInputRef.current?.click()}
            >
              + Add .gff3 Gene Track
            </button>
          </div>

          {/* Direct Remote URL (Hugging Face / NCBI / AWS / R2 / S3) */}
          <form
            style={{
              display: 'flex',
              flexWrap: 'wrap',
              justifyContent: 'center',
              gap: 8,
              maxWidth: 820,
              margin: '0 auto 10px',
            }}
            onSubmit={(e) => {
              e.preventDefault();
              if (remoteUrlInput.trim()) void handleOpenRemoteUrl(remoteUrlInput);
            }}
          >
            <input
              className="vf-input"
              style={{ flex: '1 1 360px' }}
              aria-label="Remote VCF URL"
              value={remoteUrlInput}
              onChange={(e) => setRemoteUrlInput(e.target.value)}
              placeholder="https://huggingface.co/datasets/<org>/<repo>/resolve/main/file.vcf.gz (or hf:org/repo/file.vcf.gz)"
            />
            <button
              type="submit"
              className="vf-btn"
              disabled={loading || !remoteUrlInput.trim()}
            >
              Open URL
            </button>
          </form>
          <details style={{ maxWidth: 820, margin: '0 auto 12px', textAlign: 'left', fontSize: 12.5 }}>
            <summary style={{ cursor: 'pointer', color: 'var(--muted)', fontWeight: 600 }}>
              Advanced remote options (explicit <code>.tbi</code> URL for presigned S3, or private HF token)
            </summary>
            <div style={{ display: 'flex', flexWrap: 'wrap', gap: 8, marginTop: 8 }}>
              <input
                className="vf-input"
                style={{ flex: '1 1 300px' }}
                aria-label="Optional explicit .tbi URL"
                value={remoteTbiInput}
                onChange={(e) => setRemoteTbiInput(e.target.value)}
                placeholder="Optional explicit .tbi URL (default: <vcf-url>.tbi)"
              />
              <input
                className="vf-input"
                type="password"
                style={{ flex: '1 1 220px' }}
                aria-label="Private Hugging Face read-only token"
                value={hfTokenInput}
                onChange={(e) => {
                  setHfTokenInput(e.target.value);
                  try {
                    if (e.target.value.trim()) {
                      sessionStorage.setItem(HF_TOKEN_STORAGE_KEY, e.target.value.trim());
                    } else {
                      sessionStorage.removeItem(HF_TOKEN_STORAGE_KEY);
                    }
                  } catch {
                    // ignore
                  }
                }}
                placeholder="Private HF read-only token (sessionStorage only)"
              />
            </div>
          </details>

          <div className="vf-demo-row">
            <span className="vf-demo-label">Bundled samples:</span>
            {SHOWCASE_SAMPLES.map((s) => (
              <button
                key={s.id}
                type="button"
                className={`vf-pill${activeSampleId === s.id ? ' active' : ''}`}
                onClick={() => void handleLoadShowcase(s)}
              >
                {s.label}
              </button>
            ))}
          </div>
          <div className="vf-demo-row" style={{ marginTop: 8 }}>
            <span className="vf-demo-label">Live Public (0-server):</span>
            {LIVE_PUBLIC_PRESETS.map((p) => (
              <button
                key={p.id}
                type="button"
                className={`vf-pill${activePresetId === p.id ? ' active' : ''}`}
                onClick={() => handleLoadLivePreset(p)}
              >
                <span className="vf-live-dot" aria-hidden="true" />
                {p.label}
              </button>
            ))}
          </div>
        </section>
      )}

      {warnMsg && <div className="vf-banner vf-banner-warn">{warnMsg}</div>}
      {errorMsg && (
        <div className="vf-banner vf-banner-error">
          <div>{errorMsg}</div>
          {corsSnippet && (
            <div style={{ marginTop: 8 }}>
              <div style={{ fontWeight: 600, marginBottom: 4 }}>
                Copy-paste Bucket CORS Policy (R2 / S3 / GCS):
              </div>
              <pre
                style={{
                  margin: 0,
                  padding: 10,
                  background: '#1e293b',
                  color: '#e2e8f0',
                  borderRadius: 8,
                  overflowX: 'auto',
                  fontSize: 12,
                }}
              >
                {corsSnippet}
              </pre>
            </div>
          )}
        </div>
      )}
      {shareInfo && (
        <div className="vf-banner vf-banner-info">
          <div style={{ fontWeight: 700, marginBottom: 4 }}>
            {shareInfo.copied ? 'Pinned paper link copied to clipboard!' : 'Pinned paper link ready:'}{' '}
            {shareInfo.commitSha && (
              <span className="mono" style={{ fontWeight: 500 }}>
                (HF commit {shareInfo.commitSha.slice(0, 10)}…)
              </span>
            )}
          </div>
          <div className="mono" style={{ wordBreak: 'break-all', fontSize: 12 }}>
            {shareInfo.url}
          </div>
          <div style={{ fontSize: 12, marginTop: 4 }}>
            Tip: Hugging Face Datasets can mint a permanent <strong>DataCite DOI</strong> per revision in
            Dataset Settings for your paper&apos;s Data Availability statement.
          </div>
        </div>
      )}

      {/* Gene, Region, Zoom, and Publication SVG toolbar */}
      <section className="vf-card">
        <div className="vf-toolbar">
          <select
            className="vf-select"
            aria-label="Genome assembly"
            value={assembly}
            onChange={(e) => {
              const nextAsm = e.target.value as AssemblyId;
              setAssembly(nextAsm);
              if (geneQuery.trim()) void handleNavigate(geneQuery, nextAsm);
            }}
          >
            <option value="GRCh38">GRCh38</option>
            <option value="GRCh37">GRCh37</option>
            <option value="mm39">mm39</option>
            <option value="custom">custom (.gff3)</option>
          </select>

          <form
            style={{ display: 'flex', gap: 6, flex: '1 1 240px' }}
            onSubmit={(e) => {
              e.preventDefault();
              setGeneMenuOpen(false);
              setIsFilteringGene(false);
              void handleNavigate(geneQuery);
            }}
          >
            <div className="vf-combo" ref={geneComboRef}>
              <input
                className="vf-input"
                aria-label="Gene or genomic region"
                aria-expanded={geneMenuOpen}
                aria-haspopup="listbox"
                value={geneQuery}
                onFocus={() => {
                  setGeneMenuOpen(true);
                  setIsFilteringGene(false);
                }}
                onChange={(e) => {
                  setGeneQuery(e.target.value);
                  setGeneMenuOpen(true);
                  setIsFilteringGene(true);
                }}
                onKeyDown={(e) => {
                  if (e.key === 'Escape') {
                    setGeneMenuOpen(false);
                    setIsFilteringGene(false);
                  } else if (e.key === 'ArrowDown') {
                    setGeneMenuOpen(true);
                  }
                }}
                placeholder="Gene (BRCA1, TP53, SOD1) or chr:start-end"
              />
              <div className="vf-combo-actions">
                {geneQuery && (
                  <button
                    type="button"
                    className="vf-combo-icon-btn"
                    aria-label="Clear gene input"
                    title="Clear"
                    onClick={() => {
                      setGeneQuery('');
                      setGeneMenuOpen(true);
                      setIsFilteringGene(false);
                    }}
                  >
                    ✕
                  </button>
                )}
                <button
                  type="button"
                  className="vf-combo-icon-btn"
                  aria-label="Show gene list"
                  title="Show gene list"
                  onClick={() => {
                    setGeneMenuOpen((open) => !open);
                    setIsFilteringGene(false);
                  }}
                >
                  ▾
                </button>
              </div>
              {geneMenuOpen && (
                <div className="vf-combo-menu" role="listbox" aria-label="Gene options">
                  {geneDropdownOptions.length === 0 ? (
                    <div className="vf-meta" style={{ padding: '6px 9px' }}>
                      No built-in match — press <strong>Go</strong> to look up via Ensembl REST or enter{' '}
                      <code>chr:start-end</code>.
                    </div>
                  ) : (
                    geneDropdownOptions.map((g) => {
                      const isActive = activeGene?.symbol.toUpperCase() === g.symbol.toUpperCase();
                      return (
                        <button
                          key={`${g.source}-${g.symbol}`}
                          type="button"
                          role="option"
                          aria-selected={isActive}
                          className={`vf-combo-item${isActive ? ' active' : ''}`}
                          onClick={() => {
                            setGeneQuery(g.symbol);
                            setGeneMenuOpen(false);
                            setIsFilteringGene(false);
                            void handleNavigate(g.symbol);
                          }}
                        >
                          <span>{g.symbol}</span>
                          <span className="vf-meta mono">
                            {g.contig} · {g.exons} ex
                          </span>
                        </button>
                      );
                    })
                  )}
                </div>
              )}
            </div>
            <button type="submit" className="vf-btn" disabled={loading}>
              Go
            </button>
          </form>

          <div style={{ display: 'flex', gap: 4 }}>
            <button
              type="button"
              className="vf-btn"
              title="Zoom in 2x"
              aria-label="Zoom in"
              onClick={() => void handleZoom(0.5)}
            >
              +
            </button>
            <button
              type="button"
              className="vf-btn"
              title="Zoom out 2x"
              aria-label="Zoom out"
              onClick={() => void handleZoom(2)}
            >
              −
            </button>
            <button
              type="button"
              className="vf-btn"
              title="Reset zoom"
              onClick={() => {
                if (tabixHandle) {
                  void loadWindowFromTabix(tabixHandle, contig, initialBounds.start, initialBounds.end);
                } else if (localParsed) {
                  applyWindowToLocalParsed(localParsed, contig, initialBounds.start, initialBounds.end);
                }
              }}
            >
              Reset
            </button>
          </div>

          {activeRemoteUrl && (
            <button
              type="button"
              className="vf-btn"
              title="Resolve Hugging Face main branch to immutable 40-char commit SHA and copy shareable paper URL"
              onClick={() => void handleSharePaperLink()}
            >
              Share Paper Link (Pin SHA)
            </button>
          )}

          {canOverlayClinvar && (
            <button
              type="button"
              className={`vf-btn${clinvarOverlayOn ? ' vf-btn-accent' : ''}`}
              disabled={clinvarOverlayLoading}
              title={`Stream live official NCBI ClinVar (${assembly}) for this window and flag known Pathogenic/LP/VUS matches in your VCF`}
              onClick={() => {
                if (clinvarOverlayOn) {
                  setClinvarOverlayOn(false);
                  setClinvarOverlayInfo(null);
                  setClinvarOnlyFilter(false);
                  setClinvarOverlayErr(null);
                } else {
                  setClinvarOverlayOn(true);
                }
              }}
            >
              {clinvarOverlayLoading
                ? 'Fetching ClinVar…'
                : clinvarOverlayOn
                ? '✓ Live ClinVar Overlay'
                : '+ Overlay Live ClinVar'}
            </button>
          )}

          <button
            type="button"
            className="vf-btn vf-btn-primary"
            disabled={displayVariants.length === 0}
            title="Open Illustrator/Inkscape-clean Publication Figure Studio (89mm / 136mm / 180mm, 300-DPI PNG, caption)"
            onClick={() => setShowSvgModal(true)}
          >
            Design Figure{pinnedIds.length > 0 ? ` · ${pinnedIds.length} pinned` : ''}
          </button>
        </div>

        <div className="vf-meta" style={{ marginTop: 8, display: 'flex', flexWrap: 'wrap', gap: 12 }}>
          <span>
            <strong>File:</strong> {sourceName || 'None'}
          </span>
          <span>
            <strong>Window:</strong> {contig}:{regionStart.toLocaleString()}–{regionEnd.toLocaleString()} (
            {assembly})
          </span>
          {statusMsg && <span>{loading ? 'Loading…' : statusMsg}</span>}
        </div>
      </section>

      {truncationNotice && (
        <div className="vf-banner vf-banner-warn" role="alert">
          <strong>Data truncated:</strong> {truncationNotice}
        </div>
      )}

      {localParsed && localParsed.contigSummaries.length > 1 && (
        <div className="vf-banner vf-banner-info" style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap' }}>
          <span>
            <strong>Multi-contig local VCF:</strong> Loaded {localParsed.totalVariantsParsed.toLocaleString()} variants across{' '}
            {localParsed.contigSummaries.length} contigs — viewing <strong>{contig}</strong>:
          </span>
          {localParsed.contigSummaries.map((cs) => (
            <button
              key={cs.contig}
              type="button"
              className={`vf-pill${contigsMatch(cs.contig, contig) ? ' active' : ''}`}
              onClick={() => {
                const overlap = findGeneOverlappingRegion(cs.contig, cs.minPos, cs.maxPos, assembly);
                setActiveGene(overlap ? toWidgetGeneModel(overlap) : undefined);
                if (overlap) setGeneQuery(overlap.symbol);
                setInitialBounds({ start: cs.minPos, end: cs.maxPos });
                applyWindowToLocalParsed(localParsed, cs.contig, cs.minPos, cs.maxPos);
              }}
            >
              {cs.contig} ({cs.count.toLocaleString()})
            </button>
          ))}
        </div>
      )}

      {clinvarOverlayErr && (
        <div className="vf-banner vf-banner-warn">
          <strong>Live ClinVar overlay unavailable:</strong> {clinvarOverlayErr}
        </div>
      )}

      {/* gnomAD-Parity Gene Summary KPI Strip */}
      {variants.length > 0 && (
        <section className="vf-kpi-strip" aria-label="Gene variant summary">
          <div className="vf-kpi">
            <div className="vf-kpi-label">Variants</div>
            <div className="vf-kpi-val">{kpiStats.total.toLocaleString()}</div>
          </div>
          <div className="vf-kpi">
            <div className="vf-kpi-label">Pathogenic / pLoF</div>
            <div className="vf-kpi-val" style={{ color: '#D55E00' }}>
              {kpiStats.highImpact.toLocaleString()}
            </div>
          </div>
          <div className="vf-kpi">
            <div className="vf-kpi-label">Missense</div>
            <div className="vf-kpi-val" style={{ color: '#0072B2' }}>
              {kpiStats.missense.toLocaleString()}
            </div>
          </div>
          <div className="vf-kpi">
            <div className="vf-kpi-label">Synonymous</div>
            <div className="vf-kpi-val" style={{ color: '#009E73' }}>
              {kpiStats.synonymous.toLocaleString()}
            </div>
          </div>
          <div className="vf-kpi">
            <div className="vf-kpi-label">Singletons (AC≤1)</div>
            <div className="vf-kpi-val">
              {kpiStats.singletons.toLocaleString()}
              {kpiStats.missingAfCount > 0 && (
                <span style={{ fontSize: 11, fontWeight: 600, marginLeft: 6, color: '#64748b' }}>
                  ({kpiStats.missingAfCount.toLocaleString()} no AF)
                </span>
              )}
            </div>
          </div>
          {kpiStats.hasHomField && (
            <div className="vf-kpi">
              <div className="vf-kpi-label">Homozygotes</div>
              <div className="vf-kpi-val">{kpiStats.homozygotes.toLocaleString()}</div>
            </div>
          )}
          {clinvarOverlayOn && clinvarOverlayInfo && (
            <div className="vf-kpi" style={{ borderColor: '#6ee7b7', background: '#f0fdf4' }}>
              <div className="vf-kpi-label" style={{ color: '#065f46' }}>
                ClinVar Hits
              </div>
              <div className="vf-kpi-val" style={{ color: '#065f46' }}>
                {clinvarOverlayInfo.matchedCount.toLocaleString()}
                <span style={{ fontSize: 11.5, fontWeight: 600, marginLeft: 5, color: '#D55E00' }}>
                  ({clinvarOverlayInfo.pathogenicCount} P/LP)
                </span>
              </div>
            </div>
          )}
        </section>
      )}

      {/* Interactive Genomic Tracks */}
      <section className="vf-card">
        {clinvarOverlayOn && clinvarOverlayInfo && (
          <div className="vf-clinvar-bar">
            <div>
              <strong>Live NCBI ClinVar ({clinvarOverlayInfo.assembly}) overlay:</strong>{' '}
              {clinvarOverlayInfo.matchedCount.toLocaleString()} matched in your VCF (
              <strong>{clinvarOverlayInfo.pathogenicCount.toLocaleString()} Pathogenic/LP</strong>) ·{' '}
              {clinvarOverlayInfo.clinvarCountInWindow.toLocaleString()} ClinVar sites in window (
              {(clinvarOverlayInfo.bytesRead / 1024).toFixed(0)} KB streamed ·{' '}
              {clinvarOverlayInfo.elapsedMs.toFixed(0)} ms)
            </div>
            <span style={{ fontSize: 11, opacity: 0.85 }}>
              Exact normalized (pos, REF, ALT) match on {clinvarOverlayInfo.assembly}; run{' '}
              <code>bcftools norm</code> on multi-allelic indels for full recall.
            </span>
          </div>
        )}
        <div className="vf-section-head">
          <h3>
            {activeGene
              ? `${activeGene.symbol} (${activeGene.transcript}) · Exon & Variant Track`
              : `Variant Track · ${contig}:${regionStart.toLocaleString()}–${regionEnd.toLocaleString()}`}
          </h3>
          <div style={{ display: 'flex', alignItems: 'center', gap: 10, flexWrap: 'wrap' }}>
            <div className="vf-seg" role="group" aria-label="Track view mode">
              <button
                type="button"
                className={trackViewMode === 'density' ? 'active' : undefined}
                onClick={() => setTrackViewMode('density')}
              >
                Density
              </button>
              <button
                type="button"
                className={trackViewMode === 'lollipop' ? 'active' : undefined}
                onClick={() => setTrackViewMode('lollipop')}
              >
                Lollipop
              </button>
            </div>
            <span className="vf-meta">
              {trackViewMode === 'lollipop'
                ? 'Drag to zoom · Click any dot to inspect'
                : 'Compressed-intron overview · Switch to Lollipop to drag-zoom'}
            </span>
          </div>
        </div>

        {densityPreviewSvg && (
          <div style={{ display: trackViewMode === 'density' ? 'block' : 'none' }}>
            <MemoDensitySvg html={densityPreviewSvg} />
          </div>
        )}
        {(hasOpenedLollipop || trackViewMode === 'lollipop' || !densityPreviewSvg) && (
          <div style={{ display: trackViewMode === 'lollipop' || !densityPreviewSvg ? 'block' : 'none' }}>
            {activeGene && (
              <div className="vf-track-wrap" style={{ marginBottom: 8 }}>
                <GeneExonTrack
                  gene={activeGene}
                  regionStart={regionStart}
                  regionEnd={regionEnd}
                  height={74}
                  onSelectExon={(s, e) => void handleBrushRange(Math.max(1, s - 200), e + 200)}
                />
              </div>
            )}

            <div className="vf-track-wrap">
              <VariantLollipopTrack
                variants={filteredVariants}
                regionStart={regionStart}
                regionEnd={regionEnd}
                selectedPos={trackViewMode === 'lollipop' ? (selectedVariant?.pos ?? null) : null}
                height={220}
                palette="okabe-ito"
                onSelectVariant={setSelectedVariant}
                onBrushRange={(s, e) => void handleBrushRange(s, e)}
              />
            </div>
          </div>
        )}

        {/* Selected Variant Inspector Card (gnomAD Parity + Pin for Figure + Live ClinVar + External Links) */}
        {selectedVariant && (() => {
          const v = selectedVariant;
          const bareChr = v.contig.replace(/^chr/i, '');
          const pinKey = getVariantPinKey(v);
          const isPinned = pinnedIds.includes(pinKey);
          const cvHit = getClinvarHit(v);
          const cvVarId = cvHit?.variationId && /^\d+$/.test(cvHit.variationId)
            ? cvHit.variationId
            : v.id && /^\d+$/.test(v.id)
            ? v.id
            : undefined;
          const gnomadDataset = assembly === 'GRCh37' ? 'gnomad_r2_1' : 'gnomad_r4';
          const gnomadUrl = `https://gnomad.broadinstitute.org/variant/${bareChr}-${v.pos}-${v.ref}-${v.alt}?dataset=${gnomadDataset}`;
          const clinvarUrl = cvVarId
            ? `https://www.ncbi.nlm.nih.gov/clinvar/variation/${cvVarId}/`
            : `https://www.ncbi.nlm.nih.gov/clinvar/?term=${bareChr}[chr]+AND+${v.pos}[${assembly === 'GRCh37' ? 'chrpos37' : 'chrpos38'}]`;
          const ucscDb = assembly === 'GRCh37' ? 'hg19' : assembly === 'mm39' ? 'mm39' : 'hg38';
          const ucscUrl = `https://genome.ucsc.edu/cgi-bin/hgTracks?db=${ucscDb}&position=chr${bareChr}:${Math.max(1, v.pos - 25)}-${v.pos + 25}`;
          const catColor = getCategoryColor(v.category, 'okabe-ito');

          return (
            <div className="vf-inspector" aria-label="Selected variant inspector">
              <div className="vf-inspector-main">
                <div style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap', marginBottom: 4 }}>
                  <strong className="mono" style={{ fontSize: 13.5 }}>
                    {v.contig}:{v.pos.toLocaleString()} {v.ref.length > 12 ? `${v.ref.slice(0, 10)}…` : v.ref}&gt;
                    {v.alt.length > 12 ? `${v.alt.slice(0, 10)}…` : v.alt}
                  </strong>
                  {v.hgvsp && (
                    <span className="mono" style={{ fontWeight: 700, color: '#0f766e', fontSize: 13 }}>
                      {v.hgvsp}
                    </span>
                  )}
                  <span
                    style={{
                      display: 'inline-flex',
                      alignItems: 'center',
                      gap: 5,
                      padding: '1px 8px',
                      borderRadius: 999,
                      background: '#ffffff',
                      border: `1px solid ${catColor}`,
                      fontSize: 11.5,
                      fontWeight: 700,
                      color: '#0f172a',
                    }}
                  >
                    <span style={{ width: 7, height: 7, borderRadius: '50%', background: catColor }} />
                    {CATEGORY_META[v.category].label}
                  </span>
                  {cvHit && (
                    <span className="vf-cv-badge" title="Matched in live official NCBI ClinVar">
                      Live ClinVar{cvHit.clnsig ? ` · ${cvHit.clnsig.replace(/_/g, ' ')}` : ''}
                    </span>
                  )}
                  <button
                    type="button"
                    className={`vf-pin-btn${isPinned ? ' pinned' : ''}`}
                    onClick={() => togglePinVariant(v)}
                  >
                    {isPinned ? '★ Pinned for Figure' : '☆ Pin for Figure'}
                  </button>
                </div>

                <div className="vf-meta" style={{ display: 'flex', flexWrap: 'wrap', gap: 12, marginBottom: 6 }}>
                  {v.id && (
                    <span>
                      <strong>ID:</strong> <span className="mono">{v.id}</span>
                    </span>
                  )}
                  <span>
                    <strong>AF:</strong>{' '}
                    <span className="mono">
                      {v.af === undefined
                        ? '—'
                        : v.af === 0
                        ? '0'
                        : v.af < 0.001
                        ? v.af.toExponential(2)
                        : v.af.toFixed(4)}
                    </span>
                  </span>
                  {v.ac !== undefined && v.an !== undefined && (
                    <span>
                      <strong>AC / AN:</strong>{' '}
                      <span className="mono">
                        {v.ac.toLocaleString()} / {v.an.toLocaleString()}
                      </span>
                    </span>
                  )}
                  {v.nhomalt !== undefined && (
                    <span>
                      <strong>Hom:</strong> <span className="mono">{v.nhomalt.toLocaleString()}</span>
                    </span>
                  )}
                  {v.clnsig && (
                    <span>
                      <strong>ClinSig:</strong> {v.clnsig.replace(/_/g, ' ')}
                    </span>
                  )}
                  {v.clndn && (
                    <span>
                      <strong>Condition:</strong> {v.clndn.replace(/_/g, ' ').slice(0, 72)}
                    </span>
                  )}
                </div>

                <div style={{ display: 'flex', gap: 6, flexWrap: 'wrap' }}>
                  {assembly !== 'mm39' && assembly !== 'custom' && (
                    <>
                      <a className="vf-pill" style={{ textDecoration: 'none' }} href={gnomadUrl} target="_blank" rel="noreferrer">
                        gnomAD ↗
                      </a>
                      <a className="vf-pill" style={{ textDecoration: 'none' }} href={clinvarUrl} target="_blank" rel="noreferrer">
                        {cvVarId ? `ClinVar #${cvVarId} ↗` : 'ClinVar ↗'}
                      </a>
                    </>
                  )}
                  {assembly !== 'custom' && (
                    <a className="vf-pill" style={{ textDecoration: 'none' }} href={ucscUrl} target="_blank" rel="noreferrer">
                      UCSC Browser ↗
                    </a>
                  )}
                </div>
              </div>

              {v.ancestryAf && (
                <div className="vf-inspector-ancestry">
                  <div style={{ fontSize: 11.5, fontWeight: 700, color: '#334155', marginBottom: 4 }}>
                    Population Ancestry AF (gnomAD parity)
                  </div>
                  <AncestryComparisonChart variant={v} />
                </div>
              )}
            </div>
          );
        })()}
      </section>

      {/* Facets: AF Spectrum & Consequence Distribution */}
      <div className="vf-grid-2">
        <section className="vf-card">
          <div className="vf-section-head">
            <h3>Allele Frequency Spectrum</h3>
            {afBucket !== 'all' && (
              <button type="button" className="vf-pill" onClick={() => setAfBucket('all')}>
                Clear AF filter
              </button>
            )}
          </div>
          <MemoAfSpectrum
            variants={displayVariants}
            activeBucket={afBucket}
            onSelectBucket={setAfBucket}
          />
        </section>

        <section className="vf-card">
          <div className="vf-section-head">
            <h3>Consequence / ClinSig Breakdown</h3>
            {categoryFilter !== 'all' && (
              <button type="button" className="vf-pill" onClick={() => setCategoryFilter('all')}>
                Clear category
              </button>
            )}
          </div>
          <MemoConsequenceBar
            variants={displayVariants}
            activeCategory={categoryFilter}
            onSelectCategory={setCategoryFilter}
            palette="okabe-ito"
          />
        </section>
      </div>

      {/* Optional Genotype Strip when VCF has sample columns */}
      {genotypeSlice && selectedVariant && genotypesByIndex?.get(selectedVariant.index) && (
        <section className="vf-card">
          <div className="vf-section-head">
            <h3>
              Sample Genotypes ({sampleNames.length.toLocaleString()} samples) ·{' '}
              {selectedVariant.contig}:{selectedVariant.pos.toLocaleString()} {selectedVariant.ref}&gt;
              {selectedVariant.alt}
            </h3>
            <span className="vf-meta">Click any row below to inspect sample genotypes</span>
          </div>
          <div className="vf-track-wrap">
            <GenotypeHaplotypeStrip
              contig={selectedVariant.contig}
              pos={selectedVariant.pos}
              gtStrings={genotypesByIndex.get(selectedVariant.index)!}
              sampleNames={sampleNames}
              sortByGenotype
            />
          </div>
        </section>
      )}

      {/* Filterable & Sortable Variant Table + CSV / VCF Export */}
      <section className="vf-card">
        <div className="vf-section-head">
          <h3>
            Variant Table ({filteredVariants.length.toLocaleString()} / {displayVariants.length.toLocaleString()})
          </h3>
          <div className="vf-toolbar">
            <input
              className="vf-input"
              style={{ width: 210 }}
              value={tableSearch}
              onChange={(e) => setTableSearch(e.target.value)}
              placeholder="Filter pos, rsID, HGVS, ClinSig…"
            />
            <label style={{ display: 'inline-flex', alignItems: 'center', gap: 5, fontSize: 13 }}>
              <input
                type="checkbox"
                checked={passOnly}
                onChange={(e) => setPassOnly(e.target.checked)}
              />
              PASS only
            </label>
            {clinvarOverlayOn && clinvarOverlayInfo && (
              <label style={{ display: 'inline-flex', alignItems: 'center', gap: 5, fontSize: 13, fontWeight: 600, color: '#065f46' }}>
                <input
                  type="checkbox"
                  checked={clinvarOnlyFilter}
                  onChange={(e) => setClinvarOnlyFilter(e.target.checked)}
                />
                ClinVar hits only
              </label>
            )}
            <button
              type="button"
              className="vf-btn"
              disabled={filteredVariants.length === 0}
              onClick={() =>
                downloadBlob(
                  exportVariantsToCsv(filteredVariants),
                  `${activeGene?.symbol || contig}_variants.csv`,
                  'text/csv;charset=utf-8'
                )
              }
            >
              Export CSV
            </button>
            <button
              type="button"
              className="vf-btn"
              disabled={filteredVariants.length === 0}
              onClick={() =>
                downloadBlob(
                  exportVariantsToVcf(filteredVariants, {
                    contig,
                    assembly,
                    sourceUrl: sourceName || 'local.vcf.gz',
                    headerLines: sourceHeaderLines,
                  }),
                  `${activeGene?.symbol || contig}_filtered.vcf`,
                  'text/plain;charset=utf-8'
                )
              }
            >
              Export Filtered .vcf
            </button>
          </div>
        </div>

        <div className="vf-table-wrap">
          <table className="vf-table">
            <thead>
              <tr>
                <th style={{ width: 34 }} title="Pin variant for Publication SVG">
                  ★
                </th>
                <th onClick={() => toggleSort('pos')}>
                  Position {sortKey === 'pos' ? (sortAsc ? '▲' : '▼') : ''}
                </th>
                <th>ID</th>
                <th>Ref &gt; Alt</th>
                <th>HGVS</th>
                <th>AC / AN</th>
                <th onClick={() => toggleSort('af')}>
                  AF {sortKey === 'af' ? (sortAsc ? '▲' : '▼') : ''}
                </th>
                <th onClick={() => toggleSort('category')}>
                  Category {sortKey === 'category' ? (sortAsc ? '▲' : '▼') : ''}
                </th>
                <th>ClinSig / Consequence</th>
              </tr>
            </thead>
            <MemoVariantRows
              rows={visibleTableRows}
              selectedPos={selectedVariant?.pos ?? null}
              selectedAlt={selectedVariant?.alt ?? null}
              pinnedSet={pinnedSet}
              getVariantPinKey={getVariantPinKey}
              getClinvarHit={getClinvarHit}
              onSelect={setSelectedVariant}
              onTogglePin={togglePinVariant}
            />
          </table>
          {filteredVariants.length === 0 && displayVariants.length > 0 && (
            <div className="vf-meta" style={{ padding: '14px 12px', textAlign: 'center' }}>
              {passOnly && displayVariants.every((v) => !v.filter || v.filter === '.') ? (
                <>
                  <strong>0 variants passed FILTER=PASS:</strong> all {displayVariants.length.toLocaleString()} variants in this window have{' '}
                  <code>FILTER=.</code> (unassessed in VCF 4.3). Uncheck <strong>PASS only</strong> to include unassessed records.
                </>
              ) : (
                <>0 of {displayVariants.length.toLocaleString()} variants match the active filters.</>
              )}
            </div>
          )}
        </div>
        {filteredVariants.length > tableLimit && (
          <div className="vf-meta" style={{ marginTop: 8, display: 'flex', alignItems: 'center', gap: 10, flexWrap: 'wrap' }}>
            <span>
              Showing {visibleTableRows.length.toLocaleString()} of {filteredVariants.length.toLocaleString()}{' '}
              rows; CSV, VCF, and Publication SVG exports include all filtered variants.
            </span>
            <button
              type="button"
              className="vf-pill"
              onClick={() => setTableLimit((n) => Math.min(filteredVariants.length, n + 100))}
            >
              Show 100 more
            </button>
          </div>
        )}
      </section>

      {/* Publication SVG Modal */}
      {showSvgModal && (() => {
        const mappedAfMax =
          afBucket === 'ultra' ? '0.0001' : afBucket === 'rare' ? '0.001' : afBucket === 'low' ? '0.01' : '';
        const unrep: string[] = [];
        if (tableSearch.trim()) unrep.push(`search "${tableSearch.trim()}"`);
        if (clinvarOverlayOn && clinvarOnlyFilter) unrep.push('ClinVar hits only');
        if (afBucket === 'missing' || afBucket === 'singleton' || afBucket === 'common') {
          unrep.push(`AF bucket "${afBucket}"`);
        }
        return (
          <div className="vf-modal-backdrop" onClick={() => setShowSvgModal(false)}>
            <div
              ref={modalRef}
              className="vf-modal"
              role="dialog"
              aria-modal="true"
              aria-label="Publication Figure Studio"
              onClick={(e) => e.stopPropagation()}
            >
              <PublicationSvgPanel
                contig={contig}
                regionStart={regionStart}
                regionEnd={regionEnd}
                assembly={assembly}
                variants={displayVariants}
                gene={activeGene}
                defaultPassOnly={passOnly}
                defaultCategories={categoryFilter !== 'all' ? [categoryFilter] : []}
                defaultAfMax={mappedAfMax}
                unrepresentedExplorerFilters={unrep}
                truncationWarning={truncationNotice}
                pinnedHighlightIds={pinnedIds}
                sourceLabel={sourceName || 'local.vcf.gz'}
                onClose={() => setShowSvgModal(false)}
              />
            </div>
          </div>
        );
      })()}

      {/* CLI & Coding Agent Skill Modal */}
      {showCliModal && (
        <div className="vf-modal-backdrop" onClick={() => setShowCliModal(false)}>
          <div
            ref={modalRef}
            className="vf-modal"
            role="dialog"
            aria-modal="true"
            aria-label="Headless CLI and Coding-Agent Skill"
            style={{ maxWidth: 680 }}
            onClick={(e) => e.stopPropagation()}
          >
            <div className="vf-section-head">
              <h3>Headless CLI (vcf-fig) &amp; Coding-Agent Skill</h3>
              <button type="button" className="vf-btn" onClick={() => setShowCliModal(false)}>
                Close
              </button>
            </div>
            <p className="vf-meta" style={{ marginBottom: 10 }}>
              Calls the exact same DOM-free <code>@vcffig/svg-core</code> engine as this browser app
              (byte-identical SVG output) and rasterizes crisp 300-DPI PNG previews via{' '}
              <code>@resvg/resvg-js</code>.
            </p>
            <pre
              style={{
                background: '#0f172a',
                color: '#e2e8f0',
                padding: 14,
                borderRadius: 10,
                overflowX: 'auto',
                fontSize: 12.5,
              }}
            >{`npx vcf-fig render cohort.vcf.gz \\
  --gene BRCA1 \\
  --assembly GRCh38 \\
  --pass-only \\
  --af-max 0.005 \\
  --width 89mm \\
  --out fig.svg \\
  --preview fig.png \\
  --report json`}</pre>
            <p className="vf-meta" style={{ marginTop: 10 }}>
              See <code>SKILL.md</code> in the repository root for the closed-loop agent workflow
              (render → inspect <code>RenderReport.warnings</code> + <code>fig.png</code> → refine →
              deliver editable <code>.svg</code>).
            </p>
          </div>
        </div>
      )}
    </div>
  );
}
