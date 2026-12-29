import type { ImpactCategory } from '@vcffig/vcf-core';
import { RemoteTabixVcfReader } from './remoteTabix';

export interface LivePublicPreset {
  id: string;
  label: string;
  sourceTag: 'NCBI' | 'AWS' | 'HF';
  url: string;
  assembly: 'GRCh38' | 'GRCh37';
  gene: string;
  isClinVar?: boolean;
}

/**
 * Verified zero-backend public .vcf.gz + .tbi hosts that return
 * HTTP 206 Partial Content + Access-Control-Allow-Origin: * + exposed Content-Range.
 */
export const LIVE_PUBLIC_PRESETS: LivePublicPreset[] = [
  {
    id: 'ncbi-clinvar-38',
    label: 'NCBI ClinVar GRCh38 (Live · 202 MB)',
    sourceTag: 'NCBI',
    url: 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz',
    assembly: 'GRCh38',
    gene: 'BRCA1',
    isClinVar: true,
  },
  {
    id: 'ncbi-clinvar-37',
    label: 'NCBI ClinVar GRCh37 (Live · 202 MB)',
    sourceTag: 'NCBI',
    url: 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz',
    assembly: 'GRCh37',
    gene: 'TP53',
    isClinVar: true,
  },
  {
    id: 'aws-1kg-chr21',
    label: 'AWS 1000G chr21 (Live · 218 MB)',
    sourceTag: 'AWS',
    url: 'https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr21.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz',
    assembly: 'GRCh37',
    gene: 'SOD1',
  },
  {
    id: 'hf-gnomad-chr17',
    label: 'HF gnomAD v3.1 chr17 (Live · 649 MB)',
    sourceTag: 'HF',
    url: 'https://huggingface.co/datasets/powellgenomicslab/scancestry-reference-data/resolve/869130934dcf5e65f6e8165994b5e4f65537c98f/ref_vcfs_glimpse/gnomad.genomes.v3.1.2.hgdp_tgp.phased_rare_snps.chr17.non_duplicated.updated_ids.vcf.gz',
    assembly: 'GRCh38',
    gene: 'TP53',
  },
  {
    id: 'hf-1kg-eur-38',
    label: 'HF 1000G EUR hg38 (Live · 3.35 GB)',
    sourceTag: 'HF',
    url: 'https://huggingface.co/datasets/Cloufield/GWASLab-Reference/resolve/204c2dff8dc6d011cd4100a0ec6c85c562d6ee9f/1kg/hg38/EUR.ALL.split_norm_af.1kg_30x.hg38.vcf.gz',
    assembly: 'GRCh38',
    gene: 'SOD1',
  },
];

export const CLINVAR_LIVE_URLS: Record<'GRCh38' | 'GRCh37', string> = {
  GRCh38: 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz',
  GRCh37: 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz',
};

export interface ClinVarOverlayMatch {
  variationId?: string;
  clnsig?: string;
  clndn?: string;
  category: ImpactCategory;
  color: string;
  pos: number;
  ref: string;
  alt: string;
}

export interface ClinVarOverlayResult {
  matchesByKey: Map<string, ClinVarOverlayMatch>;
  clinvarCountInWindow: number;
  elapsedMs: number;
  bytesRead: number;
}

/**
 * Normalizes a (pos, ref, alt) allele key by upper-casing and applying standard
 * minimal right-trim then left-trim (preserving >=1 base) for padded indels.
 */
export function normalizeAlleleKey(pos: number, ref: string, alt: string): string {
  let p = pos;
  let r = ref.toUpperCase();
  let a = alt.toUpperCase();

  if (r.length > 1 && a.length > 1) {
    while (r.length > 1 && a.length > 1 && r[r.length - 1] === a[a.length - 1]) {
      r = r.slice(0, -1);
      a = a.slice(0, -1);
    }
    while (r.length > 1 && a.length > 1 && r[0] === a[0]) {
      r = r.slice(1);
      a = a.slice(1);
      p += 1;
    }
  }

  return `${p}:${r}:${a}`;
}

const readerCache: Partial<Record<'GRCh38' | 'GRCh37', Promise<RemoteTabixVcfReader>>> = {};

function getClinVarReader(assembly: 'GRCh38' | 'GRCh37'): Promise<RemoteTabixVcfReader> {
  const existing = readerCache[assembly];
  if (existing) return existing;
  const promise = RemoteTabixVcfReader.open(CLINVAR_LIVE_URLS[assembly]).catch((err) => {
    delete readerCache[assembly];
    throw err;
  });
  readerCache[assembly] = promise;
  return promise;
}

/**
 * Streams only the requested genomic window from live official NCBI ClinVar
 * (.vcf.gz + .tbi, zero backend servers, zero HEAD requests) and indexes
 * alleles by normalized (pos, ref, alt) key.
 */
export async function queryLiveClinVarRegion(
  assembly: 'GRCh38' | 'GRCh37',
  contig: string,
  start: number,
  end: number
): Promise<ClinVarOverlayResult> {
  const reader = await getClinVarReader(assembly);
  const resolvedContig = reader.resolveContig(contig);
  const res = await reader.queryRegion(resolvedContig, start, end, { maxVariants: 50000 });

  const matchesByKey = new Map<string, ClinVarOverlayMatch>();
  for (const v of res.variants) {
    const match: ClinVarOverlayMatch = {
      variationId: v.id,
      clnsig: v.clnsig,
      clndn: v.clndn,
      category: v.category,
      color: v.color,
      pos: v.pos,
      ref: v.ref,
      alt: v.alt,
    };
    const normKey = normalizeAlleleKey(v.pos, v.ref, v.alt);
    if (!matchesByKey.has(normKey)) {
      matchesByKey.set(normKey, match);
    }
    const rawKey = `${v.pos}:${v.ref.toUpperCase()}:${v.alt.toUpperCase()}`;
    if (rawKey !== normKey && !matchesByKey.has(rawKey)) {
      matchesByKey.set(rawKey, match);
    }
  }

  return {
    matchesByKey,
    clinvarCountInWindow: res.variants.length,
    elapsedMs: res.elapsedMs,
    bytesRead: res.bytesRead,
  };
}
