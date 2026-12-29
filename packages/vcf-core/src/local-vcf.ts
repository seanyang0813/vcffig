import { openVcfByteStream } from './bgzf.js';
import { CATEGORY_META, classifyVariant, type VisualVariant } from './types.js';

export type DetectedAssembly = 'GRCh38' | 'GRCh37' | 'unknown';

export interface LocalVcfParseResult {
  fileName: string;
  fileSizeBytes: number;
  contig: string;
  contigsSeen: string[];
  assembly: DetectedAssembly;
  assemblyReason: string;
  sampleNames: string[];
  totalVariantsParsed: number;
  truncated: boolean;
  indelCount: number;
  multiallelicCount: number;
  minPos: number;
  maxPos: number;
  variants: VisualVariant[];
  /** Optional per-variant genotype strings keyed by variant index (populated when file has samples & <= 20k rows). */
  genotypesByIndex?: Map<number, string[]>;
}

const KNOWN_CONTIG_LENGTHS: Array<{ len: number; assembly: DetectedAssembly; label: string }> = [
  { len: 248956422, assembly: 'GRCh38', label: 'chr1 GRCh38' },
  { len: 249250621, assembly: 'GRCh37', label: 'chr1 GRCh37' },
  { len: 83257441, assembly: 'GRCh38', label: 'chr17 GRCh38' },
  { len: 81195210, assembly: 'GRCh37', label: 'chr17 GRCh37' },
  { len: 58617616, assembly: 'GRCh38', label: 'chr19 GRCh38' },
  { len: 59128983, assembly: 'GRCh37', label: 'chr19 GRCh37' },
  { len: 46709983, assembly: 'GRCh38', label: 'chr21 GRCh38' },
  { len: 48129895, assembly: 'GRCh37', label: 'chr21 GRCh37' },
  { len: 50818468, assembly: 'GRCh38', label: 'chr22 GRCh38' },
  { len: 51304566, assembly: 'GRCh37', label: 'chr22 GRCh37' },
];

export function detectAssemblyFromHeader(headerLines: string[]): { assembly: DetectedAssembly; reason: string } {
  for (const line of headerLines) {
    if (line.startsWith('##contig=')) {
      const m = /length=(\d+)/.exec(line);
      if (m) {
        const len = parseInt(m[1], 10);
        const hit = KNOWN_CONTIG_LENGTHS.find((k) => k.len === len);
        if (hit) return { assembly: hit.assembly, reason: `Matched ##contig length (${hit.label})` };
      }
      if (/assembly=(GRCh38|hg38)/i.test(line)) return { assembly: 'GRCh38', reason: 'Matched ##contig assembly=GRCh38' };
      if (/assembly=(GRCh37|hg19|b37)/i.test(line)) return { assembly: 'GRCh37', reason: 'Matched ##contig assembly=GRCh37' };
    }
    if (line.startsWith('##reference=')) {
      if (/GRCh38|hg38|GCA_000001405\.15/i.test(line)) return { assembly: 'GRCh38', reason: 'Matched ##reference GRCh38/hg38' };
      if (/GRCh37|hg19|hs37d5|b37/i.test(line)) return { assembly: 'GRCh37', reason: 'Matched ##reference GRCh37/hg19' };
    }
  }
  return { assembly: 'unknown', reason: 'No GRCh37/GRCh38 signature found in VCF header' };
}

function parseInfoMap(infoStr: string): Record<string, string> {
  const map: Record<string, string> = {};
  if (!infoStr || infoStr === '.') return map;
  for (const token of infoStr.split(';')) {
    if (!token) continue;
    const eq = token.indexOf('=');
    if (eq === -1) map[token] = '1';
    else map[token.slice(0, eq)] = token.slice(eq + 1);
  }
  return map;
}

function parseFirstNum(raw?: string): number | undefined {
  if (!raw || raw === '.') return undefined;
  const first = raw.split(',')[0];
  const n = Number(first);
  return Number.isFinite(n) ? n : undefined;
}

function cleanHgvsField(raw?: string): string | undefined {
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

function extractVepFields(info: Record<string, string>): { vepSummary?: string; hgvsp?: string } {
  const isVep = Boolean(info.vep || info.CSQ);
  const raw = info.vep ?? info.CSQ ?? info.ANN;
  if (!raw) return {};
  const firstTranscript = raw.split(',')[0];
  const parts = firstTranscript.split('|');
  // Ensembl VEP CSQ: Allele|Consequence|IMPACT|SYMBOL|...|HGVSc(10)|HGVSp(11)
  // SnpEff ANN:      Allele|Annotation|Impact|Gene|...|HGVS.c(9)|HGVS.p(10)
  if (parts.length >= 4) {
    const hgvsc = cleanHgvsField(isVep ? parts[10] : parts[9]);
    const hgvsp = cleanHgvsField(isVep ? parts[11] : parts[10]);
    const summary = `${parts[1] || ''}|${parts[2] || ''}|${parts[3] || ''}${hgvsc ? `|${hgvsc}` : ''}${hgvsp ? `|${hgvsp}` : ''}`;
    return { vepSummary: summary, hgvsp };
  }
  return { vepSummary: firstTranscript.slice(0, 80) };
}

/**
 * Parses a single VCF data line into a VisualVariant (plus optional per-sample GT array).
 * Shared by both unindexed local `.vcf.gz` streaming and indexed `.vcf.gz` + `.tbi` local seeking.
 */
export function parseVcfLineToVisualVariant(
  line: string,
  index: number,
  sampleNames: string[],
  captureGenotypes = false
): { variant: VisualVariant; gtRow?: string[]; isIndel: boolean; isMultiallelic: boolean } | null {
  const cols = line.split('\t');
  if (cols.length < 8) return null;
  const contig = cols[0];
  const pos = parseInt(cols[1], 10);
  if (!Number.isFinite(pos)) return null;

  const ref = cols[3];
  const alt = cols[4];
  const filter = cols[6] || '.';
  const info = parseInfoMap(cols[7]);

  const isMultiallelic = alt.includes(',');
  const firstAlt = alt.split(',')[0];
  const isIndel = ref.length !== firstAlt.length || ref.length > 1 || firstAlt.length > 1;

  let af = parseFirstNum(info.AF) ?? parseFirstNum(info.AF_grpmax) ?? parseFirstNum(info.AF_TGP) ?? parseFirstNum(info.AF_EXAC);
  const ac = parseFirstNum(info.AC);
  const an = parseFirstNum(info.AN);

  let gtRow: string[] | undefined;
  if (sampleNames.length > 0 && cols.length > 9) {
    const formatParts = (cols[8] || 'GT').split(':');
    const gtIdx = Math.max(0, formatParts.indexOf('GT'));
    let altAlleles = 0;
    let totalAlleles = 0;
    if (captureGenotypes && sampleNames.length <= 4000) {
      gtRow = new Array<string>(sampleNames.length);
    }
    for (let s = 0; s < sampleNames.length; s++) {
      const cell = cols[9 + s] ?? './.';
      const gt = gtIdx === 0 ? cell.split(':')[0] : cell.split(':')[gtIdx] ?? './.';
      if (gtRow) gtRow[s] = gt;
      if (af === undefined) {
        for (const a of gt.split(/[|/]/)) {
          if (a === '.' || a === '') continue;
          totalAlleles++;
          if (a !== '0') altAlleles++;
        }
      }
    }
    if (af === undefined && totalAlleles > 0) {
      af = altAlleles / totalAlleles;
    }
  }

  if (af === undefined && ac !== undefined && an !== undefined && an > 0) {
    af = ac / an;
  }

  const clnsig = info.CLNSIG;
  const { vepSummary, hgvsp } = extractVepFields(info);
  const consequence = info.MC;
  const category = classifyVariant(clnsig, vepSummary ?? consequence);
  const meta = CATEGORY_META[category];

  const afAfr = parseFirstNum(info.AF_afr ?? info.AFR_AF);
  const afAmr = parseFirstNum(info.AF_amr ?? info.AMR_AF);
  const afEas = parseFirstNum(info.AF_eas ?? info.EAS_AF);
  const afNfe = parseFirstNum(info.AF_nfe ?? info.EUR_AF);
  const afSas = parseFirstNum(info.AF_sas ?? info.SAS_AF);
  const hasAnc = afAfr !== undefined || afAmr !== undefined || afEas !== undefined || afNfe !== undefined || afSas !== undefined;

  const variant: VisualVariant = {
    index,
    contig,
    pos,
    id: cols[2] && cols[2] !== '.' ? cols[2] : undefined,
    ref,
    alt,
    filter,
    af: af ?? 0,
    ac,
    an,
    nhomalt: parseFirstNum(info.nhomalt),
    grpmax: info.grpmax,
    vepSummary,
    hgvsp,
    consequence,
    clnsig,
    geneInfo: info.GENEINFO,
    clndn: info.CLNDN,
    category,
    color: meta.color,
    label: `${contig}:${pos.toLocaleString()} ${ref}>${alt}`,
  };
  if (hasAnc) {
    variant.ancestryAf = { AFR: afAfr, AMR: afAmr, EAS: afEas, NFE: afNfe, SAS: afSas };
  }
  return { variant, gtRow, isIndel, isMultiallelic };
}

/**
 * Parses a local unindexed .vcf or .vcf.gz File/Blob directly inside the browser (or Node 24)
 * using BGZF-aware DecompressionStream('gzip') with zero upload and zero CLI required.
 */
export async function parseLocalVcfFile(
  file: Blob,
  options: { maxVariants?: number; maxFileBytes?: number } = {}
): Promise<LocalVcfParseResult> {
  const maxVariants = options.maxVariants ?? 60000;
  const maxFileBytes = options.maxFileBytes ?? 150 * 1024 * 1024;
  const fileName = 'name' in file && typeof (file as File).name === 'string' ? (file as File).name : 'local.vcf';

  if (file.size > maxFileBytes) {
    throw new Error(
      `${fileName} is ${(file.size / (1024 * 1024)).toFixed(1)} MB (unindexed in-browser limit: ${(
        maxFileBytes /
        (1024 * 1024)
      ).toFixed(0)} MB). Select BOTH ${fileName} + ${fileName}.tbi together for instant 50 GB+ local gene seeking, or pack with 'ozl-vcf pack'.`
    );
  }

  const stream = await openVcfByteStream(file);

  const reader = stream.getReader();
  const decoder = new TextDecoder('utf-8');

  const headerLines: string[] = [];
  let sampleNames: string[] = [];
  const contigsSet = new Set<string>();
  const variants: VisualVariant[] = [];
  const genotypesByIndex = new Map<number, string[]>();

  let leftover = '';
  let truncated = false;
  let indelCount = 0;
  let multiallelicCount = 0;
  let minPos = Number.POSITIVE_INFINITY;
  let maxPos = 0;
  let primaryContig = '';

  const processLine = (line: string): boolean => {
    if (!line) return true;
    if (line.startsWith('##')) {
      headerLines.push(line);
      return true;
    }
    if (line.startsWith('#CHROM')) {
      const cols = line.split('\t');
      if (cols.length > 9) sampleNames = cols.slice(9);
      return true;
    }
    if (variants.length >= maxVariants) {
      truncated = true;
      return false;
    }

    const cols = line.split('\t');
    if (cols.length < 8) return true;
    const contig = cols[0];
    const pos = parseInt(cols[1], 10);
    if (!Number.isFinite(pos)) return true;

    if (!primaryContig) primaryContig = contig;
    contigsSet.add(contig);
    // Keep the first contig focused so coordinate scales stay clean on multi-contig local VCFs
    if (contig !== primaryContig) return true;

    const ref = cols[3];
    const alt = cols[4];
    const filter = cols[6] || '.';
    const info = parseInfoMap(cols[7]);

    if (alt.includes(',')) multiallelicCount++;
    const firstAlt = alt.split(',')[0];
    if (ref.length !== firstAlt.length || ref.length > 1 || firstAlt.length > 1) indelCount++;

    let af = parseFirstNum(info.AF) ?? parseFirstNum(info.AF_grpmax) ?? parseFirstNum(info.AF_TGP);
    const ac = parseFirstNum(info.AC);
    const an = parseFirstNum(info.AN);

    // Derive AF from sample GTs if INFO/AF is absent in a local cohort VCF
    let gtRow: string[] | undefined;
    if (sampleNames.length > 0 && cols.length > 9) {
      const formatParts = (cols[8] || 'GT').split(':');
      const gtIdx = Math.max(0, formatParts.indexOf('GT'));
      let altAlleles = 0;
      let totalAlleles = 0;
      const shouldKeepGt = variants.length < 10000 && sampleNames.length <= 2600;
      if (shouldKeepGt) gtRow = new Array<string>(sampleNames.length);
      for (let s = 0; s < sampleNames.length; s++) {
        const cell = cols[9 + s] ?? './.';
        const gt = gtIdx === 0 ? cell.split(':')[0] : cell.split(':')[gtIdx] ?? './.';
        if (gtRow) gtRow[s] = gt;
        if (af === undefined) {
          for (const a of gt.split(/[|/]/)) {
            if (a === '.' || a === '') continue;
            totalAlleles++;
            if (a !== '0') altAlleles++;
          }
        }
      }
      if (af === undefined && totalAlleles > 0) {
        af = altAlleles / totalAlleles;
      }
    }

    if (af === undefined && ac !== undefined && an !== undefined && an > 0) {
      af = ac / an;
    }

    const clnsig = info.CLNSIG;
    const { vepSummary, hgvsp } = extractVepFields(info);
    const consequence = info.MC;
    const category = classifyVariant(clnsig, vepSummary ?? consequence);
    const meta = CATEGORY_META[category];

    const afAfr = parseFirstNum(info.AF_afr ?? info.AFR_AF);
    const afAmr = parseFirstNum(info.AF_amr ?? info.AMR_AF);
    const afEas = parseFirstNum(info.AF_eas ?? info.EAS_AF);
    const afNfe = parseFirstNum(info.AF_nfe ?? info.EUR_AF);
    const afSas = parseFirstNum(info.AF_sas ?? info.SAS_AF);
    const hasAnc = afAfr !== undefined || afAmr !== undefined || afEas !== undefined || afNfe !== undefined || afSas !== undefined;

    const idx = variants.length;
    if (gtRow) genotypesByIndex.set(idx, gtRow);

    if (pos < minPos) minPos = pos;
    if (pos > maxPos) maxPos = pos;

    const v: VisualVariant = {
      index: idx,
      contig,
      pos,
      id: cols[2] && cols[2] !== '.' ? cols[2] : undefined,
      ref,
      alt,
      filter,
      af: af ?? 0,
      ac,
      an,
      nhomalt: parseFirstNum(info.nhomalt),
      grpmax: info.grpmax,
      vepSummary,
      hgvsp,
      consequence,
      clnsig,
      geneInfo: info.GENEINFO,
      clndn: info.CLNDN,
      category,
      color: meta.color,
      label: `${contig}:${pos.toLocaleString()} ${ref}>${alt}`,
    };
    if (hasAnc) {
      v.ancestryAf = { AFR: afAfr, AMR: afAmr, EAS: afEas, NFE: afNfe, SAS: afSas };
    }
    variants.push(v);
    return true;
  };

  let stop = false;
  while (!stop) {
    const { value, done } = await reader.read();
    if (done) break;
    const chunkText = leftover + decoder.decode(value, { stream: true });
    const lines = chunkText.split(/\r?\n/);
    leftover = lines.pop() ?? '';
    for (const ln of lines) {
      if (!processLine(ln)) {
        stop = true;
        break;
      }
    }
  }
  if (!stop && leftover) processLine(leftover);
  try {
    await reader.cancel();
  } catch {
    // ignore cancel errors on completed stream
  }

  const { assembly, reason } = detectAssemblyFromHeader(headerLines);

  return {
    fileName,
    fileSizeBytes: file.size,
    contig: primaryContig || '1',
    contigsSeen: Array.from(contigsSet),
    assembly,
    assemblyReason: reason,
    sampleNames,
    totalVariantsParsed: variants.length,
    truncated,
    indelCount,
    multiallelicCount,
    minPos: Number.isFinite(minPos) ? minPos : 1,
    maxPos: maxPos > 0 ? maxPos : 100000,
    variants,
    genotypesByIndex: genotypesByIndex.size > 0 ? genotypesByIndex : undefined,
  };
}
