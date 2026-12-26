import { BUILTIN_GENE_INDEX } from './gene-data.js';
import { contigsMatch, type AssemblyId, type CanonicalGeneModel } from './spec.js';

function levenshtein(a: string, b: string): number {
  const m = a.length;
  const n = b.length;
  if (m === 0) return n;
  if (n === 0) return m;
  const prev = new Array<number>(n + 1);
  const curr = new Array<number>(n + 1);
  for (let j = 0; j <= n; j++) prev[j] = j;
  for (let i = 1; i <= m; i++) {
    curr[0] = i;
    for (let j = 1; j <= n; j++) {
      const cost = a[i - 1] === b[j - 1] ? 0 : 1;
      curr[j] = Math.min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost);
    }
    for (let j = 0; j <= n; j++) prev[j] = curr[j];
  }
  return prev[n];
}

/**
 * Lists all prebuilt canonical genes for a given assembly.
 */
export function listBuiltinGenes(assembly: AssemblyId): CanonicalGeneModel[] {
  if (assembly === 'custom') return [];
  const table = BUILTIN_GENE_INDEX[assembly];
  return table ? Object.values(table) : [];
}

/**
 * Case-insensitive canonical gene lookup in the prebuilt GRCh38 / GRCh37 / mm39 indices
 * (or an optional custom gene array parsed from GFF3).
 */
export function lookupCanonicalGene(
  symbol: string,
  assembly: AssemblyId,
  customGenes?: CanonicalGeneModel[]
): CanonicalGeneModel | undefined {
  const q = symbol.trim().toLowerCase();
  if (!q) return undefined;

  if (customGenes && customGenes.length > 0) {
    const hit = customGenes.find((g) => g.symbol.toLowerCase() === q || g.transcript.toLowerCase() === q);
    if (hit) return hit;
  }

  if (assembly === 'custom') return undefined;
  const table = BUILTIN_GENE_INDEX[assembly];
  if (!table) return undefined;
  for (const [key, model] of Object.entries(table)) {
    if (key.toLowerCase() === q || model.symbol.toLowerCase() === q) {
      return model;
    }
  }
  return undefined;
}

/**
 * Fuzzy-suggests closest gene symbols on typos (e.g. "BRAC1" -> ["BRCA1", "BRCA2"]).
 */
export function suggestSimilarGenes(
  query: string,
  assembly: AssemblyId,
  limit = 5,
  customGenes?: CanonicalGeneModel[]
): string[] {
  const q = query.trim().toLowerCase();
  if (!q) return [];
  const candidates = new Set<string>();
  if (customGenes) {
    for (const g of customGenes) candidates.add(g.symbol);
  }
  if (assembly !== 'custom' && BUILTIN_GENE_INDEX[assembly]) {
    for (const sym of Object.keys(BUILTIN_GENE_INDEX[assembly])) candidates.add(sym);
  } else {
    for (const sym of Object.keys(BUILTIN_GENE_INDEX.GRCh38)) candidates.add(sym);
  }

  return Array.from(candidates)
    .map((sym) => {
      const low = sym.toLowerCase();
      const dist = levenshtein(q, low);
      const prefixBonus = low.startsWith(q.slice(0, 2)) ? -0.5 : 0;
      const containsBonus = low.includes(q) || q.includes(low) ? -1 : 0;
      return { sym, score: dist + prefixBonus + containsBonus, dist };
    })
    .filter((x) => x.dist <= Math.max(2, Math.floor(q.length * 0.5)) || x.sym.toLowerCase().includes(q))
    .sort((a, b) => a.score - b.score || a.sym.localeCompare(b.sym))
    .slice(0, limit)
    .map((x) => x.sym);
}

/**
 * Finds the first prebuilt gene overlapping a genomic window (if any).
 */
export function findGeneOverlappingRegion(
  contig: string,
  start: number,
  end: number,
  assembly: AssemblyId,
  customGenes?: CanonicalGeneModel[]
): CanonicalGeneModel | undefined {
  const pool = [...(customGenes ?? []), ...listBuiltinGenes(assembly)];
  return pool.find((g) => contigsMatch(g.contig, contig) && g.start <= end && g.end >= start);
}

/**
 * DOM-free GFF3 parser for non-human organisms or custom transcript annotations.
 * Groups exons and CDS intervals by Parent transcript ID and returns CanonicalGeneModel[].
 */
export function parseGff3Genes(
  gff3Text: string,
  options?: { contig?: string; assembly?: AssemblyId }
): CanonicalGeneModel[] {
  const targetContig = options?.contig;
  const assembly = options?.assembly ?? 'custom';

  const geneNames = new Map<string, string>();
  const txToGene = new Map<string, string>();
  const txMeta = new Map<string, { contig: string; strand: 1 | -1; name?: string }>();
  const txExons = new Map<string, Array<[number, number]>>();
  const txCds = new Map<string, Array<[number, number]>>();

  const parseAttrs = (raw: string): Record<string, string> => {
    const out: Record<string, string> = {};
    for (const part of raw.split(';')) {
      if (!part) continue;
      const eq = part.indexOf('=');
      if (eq === -1) continue;
      const k = part.slice(0, eq).trim();
      const v = decodeURIComponent(part.slice(eq + 1).trim());
      out[k] = v;
    }
    return out;
  };

  for (const rawLine of gff3Text.split(/\r?\n/)) {
    if (!rawLine || rawLine.startsWith('#')) continue;
    const cols = rawLine.split('\t');
    if (cols.length < 9) continue;
    const contig = cols[0];
    if (targetContig && !contigsMatch(contig, targetContig)) continue;
    const type = cols[2].toLowerCase();
    const start = parseInt(cols[3], 10);
    const end = parseInt(cols[4], 10);
    if (!Number.isFinite(start) || !Number.isFinite(end)) continue;
    const strand: 1 | -1 = cols[6] === '-' ? -1 : 1;
    const attrs = parseAttrs(cols[8]);
    const id = attrs.ID;
    const parent = attrs.Parent?.split(',')[0];
    const name = attrs.Name || attrs.gene_name || attrs.gene || attrs.symbol;

    if (type === 'gene' && id) {
      if (name) geneNames.set(id, name);
    } else if ((type === 'mrna' || type === 'transcript') && id) {
      txMeta.set(id, { contig, strand, name });
      if (parent) txToGene.set(id, parent);
    } else if (type === 'exon' && parent) {
      if (!txMeta.has(parent)) txMeta.set(parent, { contig, strand, name });
      const arr = txExons.get(parent) ?? [];
      arr.push([Math.min(start, end), Math.max(start, end)]);
      txExons.set(parent, arr);
    } else if (type === 'cds' && parent) {
      if (!txMeta.has(parent)) txMeta.set(parent, { contig, strand, name });
      const arr = txCds.get(parent) ?? [];
      arr.push([Math.min(start, end), Math.max(start, end)]);
      txCds.set(parent, arr);
    }
  }

  const models: CanonicalGeneModel[] = [];
  for (const [txId, meta] of txMeta.entries()) {
    const exons = txExons.get(txId) ?? txCds.get(txId);
    if (!exons || exons.length === 0) continue;
    exons.sort((a, b) => (meta.strand === 1 ? a[0] - b[0] : b[0] - a[0]));
    const cds = txCds.get(txId);
    let cdsStart: number | undefined;
    let cdsEnd: number | undefined;
    if (cds && cds.length > 0) {
      cdsStart = Math.min(...cds.map((c) => c[0]));
      cdsEnd = Math.max(...cds.map((c) => c[1]));
    }
    const minStart = Math.min(...exons.map((e) => e[0]));
    const maxEnd = Math.max(...exons.map((e) => e[1]));
    const gParent = txToGene.get(txId);
    const symbol = (gParent ? geneNames.get(gParent) : undefined) ?? meta.name ?? txId;

    models.push({
      symbol,
      transcript: txId,
      assembly,
      contig: meta.contig,
      start: minStart,
      end: maxEnd,
      strand: meta.strand,
      cdsStart,
      cdsEnd,
      exons,
    });
  }

  return models.sort((a, b) => b.exons.length - a.exons.length || a.symbol.localeCompare(b.symbol));
}
