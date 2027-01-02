export type ImpactCategory =
  | 'plof'
  | 'missense'
  | 'synonymous'
  | 'pathogenic'
  | 'likely_pathogenic'
  | 'vus'
  | 'benign'
  | 'other';

export interface VisualVariant {
  index: number;
  contig: string;
  pos: number;
  id?: string;
  ref: string;
  alt: string;
  filter: string;
  af?: number;
  ac?: number;
  an?: number;
  nhomalt?: number;
  grpmax?: string;
  vepSummary?: string;
  hgvsp?: string;
  consequence?: string;
  clnsig?: string;
  geneInfo?: string;
  clndn?: string;
  ancestryAf?: {
    AFR?: number;
    AMR?: number;
    EAS?: number;
    NFE?: number;
    SAS?: number;
  };
  /** Original raw VCF line preserved for lossless filtered .vcf export. */
  rawLine?: string;
  category: ImpactCategory;
  color: string;
  label: string;
}

export type AfBucketId = 'all' | 'missing' | 'singleton' | 'ultra' | 'rare' | 'low' | 'common';

export const CATEGORY_META: Record<ImpactCategory, { label: string; color: string; order: number }> = {
  pathogenic: { label: 'Pathogenic', color: '#dc2626', order: 0 },
  likely_pathogenic: { label: 'Likely Pathogenic', color: '#ea580c', order: 1 },
  plof: { label: 'pLoF / High', color: '#dc2626', order: 2 },
  missense: { label: 'Missense / Mod', color: '#d97706', order: 3 },
  vus: { label: 'VUS / Conflicting', color: '#6366f1', order: 4 },
  synonymous: { label: 'Synonymous / Low', color: '#16a34a', order: 5 },
  benign: { label: 'Benign', color: '#16a34a', order: 6 },
  other: { label: 'Other / Non-coding', color: '#64748b', order: 7 },
};

export const AF_BUCKETS: Array<{ id: Exclude<AfBucketId, 'all'>; label: string; shortLabel: string; test: (v: VisualVariant) => boolean }> = [
  { id: 'missing', label: 'No AF / AC', shortLabel: 'No AF', test: (v) => v.af === undefined && v.ac === undefined },
  { id: 'singleton', label: 'Singleton (AC≤1)', shortLabel: 'AC≤1', test: (v) => (v.ac !== undefined ? v.ac <= 1 : v.af === 0) },
  { id: 'ultra', label: '< 0.01% (<1e-4)', shortLabel: '<1e-4', test: (v) => v.af !== undefined && v.af > 0 && v.af < 1e-4 && (v.ac === undefined || v.ac > 1) },
  { id: 'rare', label: '0.01%–0.1%', shortLabel: '1e-4–1e-3', test: (v) => v.af !== undefined && v.af >= 1e-4 && v.af < 1e-3 && (v.ac === undefined || v.ac > 1) },
  { id: 'low', label: '0.1%–1%', shortLabel: '1e-3–1%', test: (v) => v.af !== undefined && v.af >= 1e-3 && v.af < 0.01 && (v.ac === undefined || v.ac > 1) },
  { id: 'common', label: '≥ 1% (Common)', shortLabel: '≥1%', test: (v) => v.af !== undefined && v.af >= 0.01 && (v.ac === undefined || v.ac > 1) },
];

export function classifyVariant(clnsig?: string, vep?: string): ImpactCategory {
  if (clnsig) {
    const s = clnsig.toLowerCase();
    if (s.includes('likely_pathogenic')) return 'likely_pathogenic';
    if (s.includes('pathogenic') && !s.includes('conflicting')) return 'pathogenic';
    if (s.includes('benign') && !s.includes('conflicting')) return 'benign';
    if (s.includes('uncertain') || s.includes('conflicting')) return 'vus';
  }
  if (vep) {
    const s = vep.toLowerCase();
    if (
      s.includes('|high|') ||
      s.includes('stop_gained') ||
      s.includes('frameshift') ||
      s.includes('splice_acceptor') ||
      s.includes('splice_donor')
    ) {
      return 'plof';
    }
    if (s.includes('|moderate|') || s.includes('missense') || s.includes('inframe')) {
      return 'missense';
    }
    if (s.includes('|low|') || s.includes('synonymous')) {
      return 'synonymous';
    }
  }
  return 'other';
}

export interface VariantSourceResult {
  contig: string;
  start: number;
  end: number;
  variants: VisualVariant[];
  sampleNames?: string[];
  genotypesByIndex?: Map<number, string[]>;
  elapsedMs: number;
}

/**
 * Format-agnostic interface for querying normalized variants in a genomic window.
 * Implemented by LocalVcfSource (unindexed .vcf/.vcf.gz) and LocalTabixSource (.vcf.gz + .tbi).
 */
export interface VariantSource {
  readonly name: string;
  readonly contigs: string[];
  readonly sampleNames: string[];
  queryRegion(contig: string, start: number, end: number): Promise<VariantSourceResult>;
}

export function filterVisualVariants(
  variants: VisualVariant[],
  opts: { afBucket?: AfBucketId; category?: ImpactCategory | 'all'; passOnly?: boolean; query?: string }
): VisualVariant[] {
  const { afBucket = 'all', category = 'all', passOnly = false, query = '' } = opts;
  const bucketDef = afBucket !== 'all' ? AF_BUCKETS.find((b) => b.id === afBucket) : undefined;
  const q = query.trim().toLowerCase();

  if (!bucketDef && category === 'all' && !passOnly && !q) return variants;

  const out: VisualVariant[] = [];
  for (let i = 0; i < variants.length; i++) {
    const v = variants[i];
    if (passOnly && v.filter !== 'PASS') continue;
    if (category !== 'all' && v.category !== category) continue;
    if (bucketDef && !bucketDef.test(v)) continue;
    if (q) {
      const hay = `${v.pos} ${v.id ?? ''} ${v.ref}>${v.alt} ${v.hgvsp ?? ''} ${v.consequence ?? ''} ${v.filter} ${v.vepSummary ?? ''} ${v.clnsig ?? ''} ${v.geneInfo ?? ''} ${v.clndn ?? ''}`.toLowerCase();
      if (!hay.includes(q)) continue;
    }
    out.push(v);
  }
  return out;
}

export interface GeneModel {
  symbol: string;
  transcript: string;
  assembly: 'GRCh37' | 'GRCh38' | 'mm39' | string;
  contig: string;
  strand: 1 | -1;
  /** Optional coding sequence genomic boundaries [cdsStart, cdsEnd] for UTR (50%) vs CDS (100%) rendering & 55bp NMD calculation. */
  cdsStart?: number;
  cdsEnd?: number;
  /** Exon intervals [start, end] ordered 5' -> 3' along the transcript (last item = terminal exon). */
  exons: Array<[number, number]>;
}

/**
 * Exact canonical Ensembl exon + CDS coordinates for built-in clinical loci.
 */
export const CANONICAL_GENES: Record<'APP_GRCh38' | 'BRCA1_GRCh37', GeneModel> = {
  APP_GRCh38: {
    symbol: 'APP',
    transcript: 'ENST00000346798',
    assembly: 'GRCh38',
    contig: 'chr21',
    strand: -1,
    cdsStart: 25881670,
    cdsEnd: 26170620,
    exons: [
      [26170564, 26170770],
      [26111979, 26112146],
      [26089943, 26090072],
      [26053236, 26053348],
      [26051000, 26051193],
      [26021840, 26022042],
      [26000015, 26000182],
      [25997360, 25997416],
      [25982344, 25982477],
      [25975954, 25976028],
      [25975070, 25975228],
      [25955627, 25955755],
      [25954590, 25954689],
      [25911741, 25911962],
      [25905024, 25905077],
      [25897573, 25897673],
      [25891722, 25891868],
      [25880550, 25881771],
    ],
  },
  BRCA1_GRCh37: {
    symbol: 'BRCA1',
    transcript: 'ENST00000357654',
    assembly: 'GRCh37',
    contig: '17',
    strand: -1,
    cdsStart: 41197695,
    cdsEnd: 41276113,
    exons: [
      [41277288, 41277387],
      [41276034, 41276132],
      [41267743, 41267796],
      [41258473, 41258550],
      [41256885, 41256973],
      [41256139, 41256278],
      [41251792, 41251897],
      [41249261, 41249306],
      [41247863, 41247939],
      [41243452, 41246877],
      [41242961, 41243049],
      [41234421, 41234592],
      [41228505, 41228631],
      [41226348, 41226538],
      [41222945, 41223255],
      [41219625, 41219712],
      [41215891, 41215968],
      [41215350, 41215390],
      [41209069, 41209152],
      [41203080, 41203134],
      [41201138, 41201211],
      [41199660, 41199720],
      [41196312, 41197819],
    ],
  },
};

function csvCell(v: string | number | undefined | null): string {
  if (v === undefined || v === null) return '';
  const s = String(v);
  if (s.includes(',') || s.includes('"') || s.includes('\n')) {
    return `"${s.replace(/"/g, '""')}"`;
  }
  return s;
}

/**
 * Exports filtered VisualVariant records to an RFC-4180 CSV string (matching gnomAD's Export CSV workflow).
 */
export function exportVariantsToCsv(variants: VisualVariant[]): string {
  const header = [
    'contig',
    'pos',
    'ref',
    'alt',
    'filter',
    'category',
    'af',
    'ac',
    'an',
    'nhomalt',
    'grpmax',
    'hgvsp',
    'vep_summary',
    'clnsig',
    'geneinfo',
    'clndn',
    'af_afr',
    'af_amr',
    'af_eas',
    'af_nfe',
    'af_sas',
  ].join(',');

  const lines = new Array<string>(variants.length + 1);
  lines[0] = header;
  for (let i = 0; i < variants.length; i++) {
    const v = variants[i];
    lines[i + 1] = [
      v.contig,
      v.pos,
      v.ref,
      v.alt,
      v.filter,
      v.category,
      v.af !== undefined ? v.af : '',
      v.ac,
      v.an,
      v.nhomalt,
      v.grpmax,
      v.hgvsp,
      v.vepSummary,
      v.clnsig,
      v.geneInfo,
      v.clndn,
      v.ancestryAf?.AFR,
      v.ancestryAf?.AMR,
      v.ancestryAf?.EAS,
      v.ancestryAf?.NFE,
      v.ancestryAf?.SAS,
    ]
      .map(csvCell)
      .join(',');
  }
  return lines.join('\n');
}

export interface ParsedInfoGroups {
  clinical: Array<[string, string]>;
  predictions: Array<[string, string]>;
  qc: Array<[string, string]>;
  other: Array<[string, string]>;
}

const CLINICAL_KEYS = new Set([
  'CLNSIG', 'CLNREVSTAT', 'CLNDN', 'CLNVC', 'CLNHGVS', 'GENEINFO', 'MC', 'RS', 'ORIGIN', 'AF_ESP', 'AF_EXAC', 'AF_TGP',
  'AC', 'AN', 'AF', 'nhomalt', 'grpmax', 'AF_grpmax', 'faf95', 'faf99', 'fafmax_faf95_max', 'fafmax_faf99_max',
  'EAS_AF', 'AMR_AF', 'AFR_AF', 'EUR_AF', 'SAS_AF',
]);

const PREDICTION_KEYS = new Set([
  'vep', 'CSQ', 'cadd_phred', 'cadd_raw_score', 'revel_max', 'spliceai_ds_max',
  'pangolin_largest_ds', 'phylop', 'sift_max', 'polyphen_max', 'loftee', 'in_silico_predictors',
]);

const QC_KEYS = new Set([
  'QD', 'FS', 'MQ', 'MQRankSum', 'ReadPosRankSum', 'SOR', 'VQSLOD', 'InbreedingCoeff', 'DP',
  'AS_VQSLOD', 'AS_FS', 'AS_MQ', 'AS_QD', 'AS_SOR', 'lcr', 'segdup', 'non_par', 'monoallelic',
  'RF', 'AC0', 'AS_FilterStatus', 'VarDP', 'QUALapprox',
]);

/**
 * Splits a raw VCF semicolon-delimited INFO string into structured Clinical, In-Silico Prediction, and QC groups.
 */
export function parseVcfInfo(rawInfo: string): ParsedInfoGroups {
  const out: ParsedInfoGroups = { clinical: [], predictions: [], qc: [], other: [] };
  if (!rawInfo || rawInfo === '.') return out;

  const parts = rawInfo.split(';');
  for (const raw of parts) {
    if (!raw) continue;
    const eq = raw.indexOf('=');
    const key = eq === -1 ? raw : raw.slice(0, eq);
    const val = eq === -1 ? 'FLAG (true)' : raw.slice(eq + 1);
    if (CLINICAL_KEYS.has(key) || key.startsWith('AF_') || key.startsWith('faf')) {
      out.clinical.push([key, val]);
    } else if (PREDICTION_KEYS.has(key)) {
      out.predictions.push([key, val]);
    } else if (QC_KEYS.has(key) || key.endsWith('_hist') || key.startsWith('AS_')) {
      out.qc.push([key, val]);
    } else {
      out.other.push([key, val]);
    }
  }
  return out;
}

