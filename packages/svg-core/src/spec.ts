/**
 * Strict, validated FigureSpec and RenderReport contracts for @vcfdrop/svg-core.
 * Pure TypeScript — zero DOM, window, document, or Canvas dependencies.
 */

export type AssemblyId = 'GRCh38' | 'GRCh37' | 'mm39' | 'custom';
export type WidthMmPreset = 89 | 136 | 180;
export type PlotMode = 'lollipop' | 'density';
export type IntronScaleMode = 'linear' | 'compressed';

export type VariantConsequenceCategory =
  | 'pathogenic'
  | 'likely_pathogenic'
  | 'plof'
  | 'missense'
  | 'vus'
  | 'synonymous'
  | 'benign'
  | 'other';

export interface GenomicRegionSpec {
  contig: string;
  start: number;
  end: number;
}

export interface FigureFiltersSpec {
  passOnly?: boolean;
  afMax?: number;
  consequences?: string[];
  highlightIds?: string[];
}

export interface FigureLayoutSpec {
  widthMm: WidthMmPreset;
  mode: PlotMode;
  intronScale: IntronScaleMode;
  maxLabels?: number;
}

export interface FigureSpec {
  region?: string | GenomicRegionSpec;
  gene?: string;
  assembly: AssemblyId;
  filters?: FigureFiltersSpec;
  layout: FigureLayoutSpec;
  title?: string;
  subtitle?: string;
  provenance?: string;
}

export interface CanonicalGeneModel {
  symbol: string;
  transcript: string;
  assembly: AssemblyId;
  contig: string;
  start: number;
  end: number;
  strand: 1 | -1;
  cdsStart?: number;
  cdsEnd?: number;
  exons: Array<[number, number]>;
}

export interface CoreVariant {
  contig: string;
  pos: number;
  id?: string;
  ref: string;
  alt: string;
  filter?: string;
  af?: number;
  ac?: number;
  an?: number;
  clnsig?: string;
  vepSummary?: string;
  consequence?: string;
  hgvsp?: string;
  category?: VariantConsequenceCategory;
  label?: string;
}

export interface RenderReport {
  variantsInWindow: number;
  variantsPlotted: number;
  labelsRequested: number;
  labelsPlaced: number;
  labelsDropped: number;
  warnings: string[];
}

export interface RenderFigureResult {
  svg: string;
  report: RenderReport;
  resolvedRegion: GenomicRegionSpec;
  resolvedGene?: CanonicalGeneModel;
}

export interface ValidationResult {
  ok: boolean;
  spec?: FigureSpec;
  errors: string[];
  suggestions?: string[];
}

const VALID_ASSEMBLIES = new Set<AssemblyId>(['GRCh38', 'GRCh37', 'mm39', 'custom']);
const VALID_WIDTHS = new Set<WidthMmPreset>([89, 136, 180]);
const VALID_MODES = new Set<PlotMode>(['lollipop', 'density']);
const VALID_INTRON_SCALES = new Set<IntronScaleMode>(['linear', 'compressed']);

/**
 * Parses a region string such as "17:41196312-41277500" or "chr17:41,196,312-41,277,500".
 */
export function parseRegionString(raw: string): GenomicRegionSpec | null {
  const m = raw.trim().match(/^([^:\s]+):([\d,]+)-([\d,]+)$/);
  if (!m) return null;
  const contig = m[1];
  const start = parseInt(m[2].replace(/,/g, ''), 10);
  const end = parseInt(m[3].replace(/,/g, ''), 10);
  if (!Number.isFinite(start) || !Number.isFinite(end) || start < 1 || end < start) return null;
  return { contig, start, end };
}

/**
 * Auto-normalizes contig identifiers between "17" and "chr17" styles.
 */
export function normalizeContigName(contig: string, style: 'chr' | 'bare' = 'chr'): string {
  const bare = contig.trim().replace(/^chr/i, '');
  if (!bare) return contig.trim();
  return style === 'chr' ? `chr${bare}` : bare;
}

/**
 * Checks if two contig names refer to the same chromosome ("17" === "chr17", "MT" === "chrM").
 */
export function contigsMatch(a: string, b: string): boolean {
  const na = a.trim().toLowerCase().replace(/^chr/, '').replace(/^mt$/, 'm');
  const nb = b.trim().toLowerCase().replace(/^chr/, '').replace(/^mt$/, 'm');
  return na === nb;
}

/**
 * Strictly validates a FigureSpec before rendering.
 */
export function validateFigureSpec(input: unknown): ValidationResult {
  const errors: string[] = [];
  if (!input || typeof input !== 'object') {
    return { ok: false, errors: ['FigureSpec must be a non-null object.'] };
  }
  const raw = input as Record<string, unknown>;

  if (!raw.region && !raw.gene) {
    errors.push('Either `region` or `gene` must be specified.');
  }

  let parsedRegion: GenomicRegionSpec | undefined;
  if (raw.region !== undefined) {
    if (typeof raw.region === 'string') {
      const r = parseRegionString(raw.region);
      if (!r) {
        errors.push(`Invalid region string "${raw.region}". Expected format "chr17:41196312-41277500" or "17:41196312-41277500".`);
      } else {
        parsedRegion = r;
      }
    } else if (typeof raw.region === 'object' && raw.region !== null) {
      const ro = raw.region as Record<string, unknown>;
      if (
        typeof ro.contig !== 'string' ||
        !ro.contig.trim() ||
        typeof ro.start !== 'number' ||
        typeof ro.end !== 'number' ||
        !Number.isFinite(ro.start) ||
        !Number.isFinite(ro.end) ||
        ro.start < 1 ||
        ro.end < ro.start
      ) {
        errors.push('`region` object must have non-empty `contig`, finite `start >= 1`, and `end >= start`.');
      } else {
        parsedRegion = { contig: ro.contig.trim(), start: Math.floor(ro.start), end: Math.floor(ro.end) };
      }
    } else {
      errors.push('`region` must be a string or { contig, start, end } object.');
    }
  }

  if (raw.gene !== undefined && (typeof raw.gene !== 'string' || !raw.gene.trim())) {
    errors.push('`gene` must be a non-empty string when provided.');
  }

  const assembly = raw.assembly as AssemblyId;
  if (!VALID_ASSEMBLIES.has(assembly)) {
    errors.push(`Invalid assembly "${String(raw.assembly)}". Must be one of: GRCh38, GRCh37, mm39, custom.`);
  }

  if (!raw.layout || typeof raw.layout !== 'object') {
    errors.push('`layout` object is required.');
  }
  const lo = (raw.layout ?? {}) as Record<string, unknown>;
  const widthMm = lo.widthMm as WidthMmPreset;
  const mode = lo.mode as PlotMode;
  const intronScale = lo.intronScale as IntronScaleMode;

  if (!VALID_WIDTHS.has(widthMm)) {
    errors.push(`Invalid layout.widthMm "${String(lo.widthMm)}". Must be 89, 136, or 180.`);
  }
  if (!VALID_MODES.has(mode)) {
    errors.push(`Invalid layout.mode "${String(lo.mode)}". Must be "lollipop" or "density".`);
  }
  if (!VALID_INTRON_SCALES.has(intronScale)) {
    errors.push(`Invalid layout.intronScale "${String(lo.intronScale)}". Must be "linear" or "compressed".`);
  }
  let maxLabels: number | undefined;
  if (lo.maxLabels !== undefined) {
    if (typeof lo.maxLabels !== 'number' || !Number.isFinite(lo.maxLabels) || lo.maxLabels < 0 || lo.maxLabels > 200) {
      errors.push('`layout.maxLabels` must be a finite number between 0 and 200.');
    } else {
      maxLabels = Math.floor(lo.maxLabels);
    }
  }

  let filters: FigureFiltersSpec | undefined;
  if (raw.filters !== undefined) {
    if (typeof raw.filters !== 'object' || raw.filters === null) {
      errors.push('`filters` must be an object when provided.');
    } else {
      const fo = raw.filters as Record<string, unknown>;
      filters = {};
      if (fo.passOnly !== undefined) {
        if (typeof fo.passOnly !== 'boolean') errors.push('`filters.passOnly` must be a boolean.');
        else filters.passOnly = fo.passOnly;
      }
      if (fo.afMax !== undefined) {
        if (typeof fo.afMax !== 'number' || !Number.isFinite(fo.afMax) || fo.afMax < 0 || fo.afMax > 1) {
          errors.push('`filters.afMax` must be a number in [0, 1].');
        } else {
          filters.afMax = fo.afMax;
        }
      }
      if (fo.consequences !== undefined) {
        if (!Array.isArray(fo.consequences) || fo.consequences.some((c) => typeof c !== 'string')) {
          errors.push('`filters.consequences` must be an array of strings.');
        } else {
          filters.consequences = fo.consequences.map((c) => c.trim().toLowerCase()).filter(Boolean);
        }
      }
      if (fo.highlightIds !== undefined) {
        if (!Array.isArray(fo.highlightIds) || fo.highlightIds.some((c) => typeof c !== 'string')) {
          errors.push('`filters.highlightIds` must be an array of strings.');
        } else {
          filters.highlightIds = fo.highlightIds.map((c) => c.trim()).filter(Boolean);
        }
      }
    }
  }

  if (errors.length > 0) {
    return { ok: false, errors };
  }

  return {
    ok: true,
    errors: [],
    spec: {
      ...(parsedRegion ? { region: parsedRegion } : {}),
      ...(typeof raw.gene === 'string' && raw.gene.trim() ? { gene: raw.gene.trim() } : {}),
      assembly,
      ...(filters ? { filters } : {}),
      layout: {
        widthMm,
        mode,
        intronScale,
        ...(maxLabels !== undefined ? { maxLabels } : {}),
      },
      ...(typeof raw.title === 'string' && raw.title.trim() ? { title: raw.title.trim() } : {}),
      ...(typeof raw.subtitle === 'string' && raw.subtitle.trim() ? { subtitle: raw.subtitle.trim() } : {}),
      ...(typeof raw.provenance === 'string' && raw.provenance.trim() ? { provenance: raw.provenance.trim() } : {}),
    },
  };
}
