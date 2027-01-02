import { TabixIndexedFile } from '@gmod/tabix';
import {
  detectAssemblyFromHeader,
  parseVcfLineToVisualVariant,
  type DetectedAssembly,
  type VisualVariant,
} from '@vcffig/vcf-core';

/**
 * Zero-upload Blob.slice() filehandle for @gmod/tabix.
 * Allows seeking directly into a 10 GB–50 GB+ local `.vcf.gz` + `.vcf.gz.tbi` pair
 * in <100 ms per gene with zero upload and zero CLI conversion.
 */
class LocalBlobFilehandle {
  bytesRead = 0;
  sliceOps = 0;

  constructor(private blob: Blob) {}

  resetMetrics(): void {
    this.bytesRead = 0;
    this.sliceOps = 0;
  }

  async stat(): Promise<{ size: number }> {
    return { size: this.blob.size };
  }

  async read(length: number, position = 0): Promise<Uint8Array> {
    if (length <= 0 || position >= this.blob.size) return new Uint8Array(0);
    const end = Math.min(this.blob.size, position + length);
    const ab = await this.blob.slice(position, end).arrayBuffer();
    this.bytesRead += ab.byteLength;
    this.sliceOps += 1;
    return new Uint8Array(ab);
  }

  async readFile(): Promise<Uint8Array> {
    const ab = await this.blob.arrayBuffer();
    this.bytesRead += ab.byteLength;
    this.sliceOps += 1;
    return new Uint8Array(ab);
  }
}

export interface LocalTabixQueryResult {
  variants: VisualVariant[];
  genotypesByIndex: Map<number, string[]>;
  indelCount: number;
  multiallelicCount: number;
  truncated: boolean;
  totalInWindow: number;
  bytesRead: number;
  sliceOps: number;
  elapsedMs: number;
}

export class LocalTabixVcfReader {
  readonly fileName: string;
  readonly tbiName: string;
  readonly fileSizeBytes: number;
  readonly vcfFile: File;
  private vcfHandle: LocalBlobFilehandle;
  private tbiHandle: LocalBlobFilehandle;
  private tabix: TabixIndexedFile;

  contigs: string[] = [];
  contig = '1';
  sampleNames: string[] = [];
  assembly: DetectedAssembly = 'unknown';
  assemblyReason = '';
  headerLines: string[] = [];

  private constructor(vcfFile: File, tbiFile: File) {
    this.vcfFile = vcfFile;
    this.fileName = vcfFile.name;
    this.tbiName = tbiFile.name;
    this.fileSizeBytes = vcfFile.size;
    this.vcfHandle = new LocalBlobFilehandle(vcfFile);
    this.tbiHandle = new LocalBlobFilehandle(tbiFile);
    this.tabix = new TabixIndexedFile({
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      filehandle: this.vcfHandle as any,
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      tbiFilehandle: this.tbiHandle as any,
      chunkCacheSize: 2 * 1024 * 1024,
    });
  }

  static async open(vcfFile: File, tbiFile: File): Promise<LocalTabixVcfReader> {
    const inst = new LocalTabixVcfReader(vcfFile, tbiFile);
    const headerText = await inst.tabix.getHeader();
    const lines = headerText.split(/\r?\n/);
    for (const ln of lines) {
      if (ln.startsWith('##')) {
        inst.headerLines.push(ln);
      } else if (ln.startsWith('#CHROM')) {
        inst.headerLines.push(ln);
        const cols = ln.split('\t');
        if (cols.length > 9) inst.sampleNames = cols.slice(9);
      }
    }
    const det = detectAssemblyFromHeader(inst.headerLines);
    inst.assembly = det.assembly;
    inst.assemblyReason = det.reason;

    const names = await inst.tabix.getReferenceSequenceNames();
    inst.contigs = names;
    inst.contig = names[0] || '1';
    inst.vcfHandle.resetMetrics();
    inst.tbiHandle.resetMetrics();
    return inst;
  }

  resolveContig(requested: string): string {
    if (this.contigs.includes(requested)) return requested;
    const bare = requested.replace(/^chr/i, '');
    if (this.contigs.includes(bare)) return bare;
    const prefixed = `chr${bare}`;
    if (this.contigs.includes(prefixed)) return prefixed;
    return this.contigs[0] || requested;
  }

  async queryRegion(
    contig: string,
    start: number,
    end: number,
    options: { maxVariants?: number } = {}
  ): Promise<LocalTabixQueryResult> {
    const maxVariants = options.maxVariants ?? 40000;
    const targetContig = this.resolveContig(contig);
    this.vcfHandle.resetMetrics();
    this.tbiHandle.resetMetrics();
    const t0 = performance.now();

    const variants: VisualVariant[] = [];
    const genotypesByIndex = new Map<number, string[]>();
    let indelCount = 0;
    let multiallelicCount = 0;
    let truncated = false;
    let totalInWindow = 0;

    await this.tabix.getLines(targetContig, Math.max(0, start - 1), end, (line: string) => {
      if (!line || line.charCodeAt(0) === 35) return;
      // Fast pos check before full parse when already truncated
      if (variants.length >= maxVariants) {
        const t1 = line.indexOf('\t');
        const t2 = t1 !== -1 ? line.indexOf('\t', t1 + 1) : -1;
        if (t1 !== -1 && t2 !== -1) {
          const p = parseInt(line.slice(t1 + 1, t2), 10);
          if (Number.isFinite(p) && p >= start && p <= end) {
            totalInWindow++;
            truncated = true;
          }
        }
        return;
      }
      const idx = variants.length;
      const captureGt = this.sampleNames.length > 0 && variants.length < 8000;
      const parsed = parseVcfLineToVisualVariant(line, idx, this.sampleNames, captureGt);
      if (!parsed) return;
      if (parsed.variant.pos < start || parsed.variant.pos > end) return;
      totalInWindow++;
      if (parsed.isIndel) indelCount++;
      if (parsed.isMultiallelic) multiallelicCount++;
      if (parsed.gtRow) genotypesByIndex.set(idx, parsed.gtRow);
      variants.push(parsed.variant);
    });

    return {
      variants,
      genotypesByIndex,
      indelCount,
      multiallelicCount,
      truncated,
      totalInWindow,
      bytesRead: this.vcfHandle.bytesRead + this.tbiHandle.bytesRead,
      sliceOps: this.vcfHandle.sliceOps + this.tbiHandle.sliceOps,
      elapsedMs: performance.now() - t0,
    };
  }
}
