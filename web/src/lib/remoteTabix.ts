import { TabixIndexedFile } from '@gmod/tabix';
import {
  detectAssemblyFromHeader,
  isTrustedHuggingFaceUrl,
  parseVcfLineToVisualVariant,
  type DetectedAssembly,
  type VisualVariant,
} from '@vcffig/vcf-core';
import type { LocalTabixQueryResult } from './localTabix';

export { isTrustedHuggingFaceUrl };

export const BUCKET_CORS_SNIPPET = `[
  {
    "AllowedOrigins": ["*"],
    "AllowedMethods": ["GET"],
    "AllowedHeaders": ["Range"],
    "ExposeHeaders": ["Content-Range", "Content-Length", "Accept-Ranges"]
  }
]`;

export class CorsBlockedError extends Error {
  readonly url: string;
  readonly corsSnippet: string;

  constructor(url: string, cause?: unknown) {
    super(
      `Browser blocked cross-origin Range request to ${url} (CORS). Configure bucket CORS to allow GET + Range requests, or download the file locally.`
    );
    this.name = 'CorsBlockedError';
    this.url = url;
    this.corsSnippet = BUCKET_CORS_SNIPPET;
    if (cause !== undefined) {
      (this as { cause?: unknown }).cause = cause;
    }
  }
}

/**
 * Normalizes Hugging Face shorthand (`hf:org/repo/path/file.vcf.gz`) and `/blob/<rev>/` URLs
 * into direct downloadable `/resolve/<rev>/` URLs while preserving query strings.
 */
export function normalizeRemoteVcfUrl(rawUrl: string): string {
  const trimmed = rawUrl.trim();
  if (!trimmed) return '';
  if (trimmed.startsWith('hf:')) {
    const rest = trimmed.slice(3).replace(/^\/+/, '');
    const parts = rest.split('/');
    if (parts.length >= 3) {
      const repo = `${parts[0]}/${parts[1]}`;
      const filePath = parts.slice(2).join('/');
      return `https://huggingface.co/datasets/${repo}/resolve/main/${filePath}`;
    }
  }
  const blobMatch =
    /^(https:\/\/huggingface\.co\/datasets\/[^/]+\/[^/]+)\/blob\/([^/]+\/.+)$/.exec(trimmed);
  if (blobMatch) {
    return `${blobMatch[1]}/resolve/${blobMatch[2]}`;
  }
  return trimmed;
}

/**
 * Appends `.tbi` to the URL pathname before any `?query` string so presigned URLs
 * preserve their pathname structure cleanly.
 */
export function deriveTbiUrl(vcfUrl: string): string {
  try {
    const u = new URL(vcfUrl, typeof window !== 'undefined' ? window.location.href : 'http://localhost/');
    if (!u.pathname.endsWith('.tbi')) {
      u.pathname = `${u.pathname}.tbi`;
    }
    return u.toString();
  } catch {
    const qIdx = vcfUrl.indexOf('?');
    if (qIdx === -1) return vcfUrl.endsWith('.tbi') ? vcfUrl : `${vcfUrl}.tbi`;
    const base = vcfUrl.slice(0, qIdx);
    const qs = vcfUrl.slice(qIdx);
    return base.endsWith('.tbi') ? vcfUrl : `${base}.tbi${qs}`;
  }
}

/**
 * Resolves a mutable Hugging Face dataset URL (`/resolve/main/...`) to an immutable
 * 40-character commit SHA URL (`/resolve/<sha>/...`) for permanent paper links.
 */
export async function resolveHuggingFaceCommitUrl(
  url: string,
  bearerToken?: string
): Promise<{ pinnedUrl: string; commitSha?: string; datasetRepo?: string; alreadyPinned: boolean }> {
  const normalized = normalizeRemoteVcfUrl(url);
  const m =
    /^https:\/\/huggingface\.co\/datasets\/([^/]+\/[^/]+)\/resolve\/([^/]+)\/(.+)$/.exec(
      normalized
    );
  if (!m) return { pinnedUrl: normalized, alreadyPinned: false };
  const [, repo, rev, filePath] = m;
  if (/^[0-9a-f]{40}$/i.test(rev)) {
    return { pinnedUrl: normalized, commitSha: rev, datasetRepo: repo, alreadyPinned: true };
  }
  try {
    const headers: Record<string, string> = {};
    if (bearerToken) headers.Authorization = `Bearer ${bearerToken}`;
    const res = await fetch(
      `https://huggingface.co/api/datasets/${repo}/revision/${encodeURIComponent(rev)}`,
      { headers }
    );
    if (!res.ok) return { pinnedUrl: normalized, datasetRepo: repo, alreadyPinned: false };
    const data = (await res.json()) as { sha?: string };
    if (data.sha && /^[0-9a-f]{40}$/i.test(data.sha)) {
      return {
        pinnedUrl: `https://huggingface.co/datasets/${repo}/resolve/${data.sha}/${filePath}`,
        commitSha: data.sha,
        datasetRepo: repo,
        alreadyPinned: false,
      };
    }
  } catch {
    // Fallback to original URL if offline or API blocked
  }
  return { pinnedUrl: normalized, datasetRepo: repo, alreadyPinned: false };
}

function buildHeaders(url: string, rangeValue?: string, bearerToken?: string): Record<string, string> {
  // Single CORS-safelisted Range GET header only (no Cache-Control, no Pragma, no HEAD)
  // for Hugging Face Xet bridge & Safari compatibility.
  // Security: NEVER send Bearer credentials to non-Hugging-Face origins (e.g. NCBI, AWS, custom URLs).
  const headers: Record<string, string> = {};
  if (rangeValue) headers.Range = rangeValue;
  if (bearerToken && isTrustedHuggingFaceUrl(url)) {
    headers.Authorization = `Bearer ${bearerToken}`;
  }
  return headers;
}

/**
 * HF Xet & Safari-safe HTTP Range filehandle for @gmod/tabix v3.
 * - Zero HEAD requests (size discovered via single Range: bytes=0-0 GET).
 * - Never sends full-file Range: bytes=0-(size-1) (avoids Safari Xet 403).
 * - Preserves query strings untouched on every fetch.
 */
class RemoteRangeFilehandle {
  bytesRead = 0;
  rangeRequests = 0;
  private knownSize: number | null = null;
  private readonly scopedBearerToken?: string;

  constructor(
    private readonly url: string,
    bearerToken?: string
  ) {
    this.scopedBearerToken = bearerToken && isTrustedHuggingFaceUrl(url) ? bearerToken : undefined;
  }

  resetMetrics(): void {
    this.bytesRead = 0;
    this.rangeRequests = 0;
  }

  private async safeFetch(rangeValue?: string): Promise<Response> {
    let res: Response;
    try {
      res = await fetch(this.url, {
        method: 'GET',
        headers: buildHeaders(this.url, rangeValue, this.scopedBearerToken),
      });
    } catch (err) {
      if (err instanceof TypeError) {
        throw new CorsBlockedError(this.url, err);
      }
      throw err;
    }
    this.rangeRequests += 1;
    if (!res.ok && res.status !== 206) {
      if (res.status === 401 || res.status === 403) {
        throw new Error(
          `HTTP ${res.status} accessing ${this.url}. If this is a private Hugging Face dataset, provide a read-only HF token.`
        );
      }
      throw new Error(`HTTP ${res.status} fetching ${this.url}`);
    }
    return res;
  }

  private captureSizeFromResponse(res: Response, fallbackByteLength?: number): number {
    const cr = res.headers.get('content-range');
    if (cr) {
      const m = /\/(\d+)$/.exec(cr);
      if (m) {
        this.knownSize = parseInt(m[1], 10);
        return this.knownSize;
      }
    }
    if (res.status === 200) {
      const cl = res.headers.get('content-length');
      if (cl && /^\d+$/.test(cl)) {
        this.knownSize = parseInt(cl, 10);
        return this.knownSize;
      }
      if (fallbackByteLength !== undefined) {
        this.knownSize = fallbackByteLength;
        return this.knownSize;
      }
    }
    return this.knownSize ?? fallbackByteLength ?? 0;
  }

  async stat(): Promise<{ size: number }> {
    if (this.knownSize !== null) return { size: this.knownSize };
    const res = await this.safeFetch('bytes=0-0');
    const ab = await res.arrayBuffer();
    this.bytesRead += ab.byteLength;
    const size = this.captureSizeFromResponse(res, ab.byteLength);
    return { size };
  }

  async read(length: number, position = 0): Promise<Uint8Array> {
    if (length <= 0) return new Uint8Array(0);
    if (this.knownSize !== null && position >= this.knownSize) return new Uint8Array(0);

    const end =
      this.knownSize !== null
        ? Math.min(this.knownSize - 1, position + length - 1)
        : position + length - 1;

    // Safari Xet 403 guard: avoid full-file Range: bytes=0-(size-1); use plain GET instead
    const isFullFile = position === 0 && this.knownSize !== null && end >= this.knownSize - 1;
    const res = await this.safeFetch(isFullFile ? undefined : `bytes=${position}-${end}`);
    const ab = await res.arrayBuffer();
    this.bytesRead += ab.byteLength;
    this.captureSizeFromResponse(res, ab.byteLength);

    const bytes = new Uint8Array(ab);
    // If server ignored Range and returned 200 full body, slice the requested window
    if (res.status === 200 && (position > 0 || bytes.byteLength > length)) {
      return bytes.subarray(position, Math.min(bytes.byteLength, position + length));
    }
    return bytes;
  }

  async readFile(): Promise<Uint8Array> {
    // Plain GET with no Range header (Safari Xet 403 guard for .tbi index reads)
    const res = await this.safeFetch(undefined);
    const ab = await res.arrayBuffer();
    this.bytesRead += ab.byteLength;
    this.captureSizeFromResponse(res, ab.byteLength);
    return new Uint8Array(ab);
  }
}

export class RemoteTabixVcfReader {
  readonly vcfUrl: string;
  readonly tbiUrl: string;
  readonly fileName: string;
  readonly tbiName: string;
  readonly fileSizeBytes: number;
  private vcfHandle: RemoteRangeFilehandle;
  private tbiHandle: RemoteRangeFilehandle;
  private tabix: TabixIndexedFile;

  contigs: string[] = [];
  contig = '1';
  sampleNames: string[] = [];
  assembly: DetectedAssembly = 'unknown';
  assemblyReason = '';
  headerLines: string[] = [];

  private constructor(vcfUrl: string, tbiUrl: string, bearerToken?: string) {
    this.vcfUrl = vcfUrl;
    this.tbiUrl = tbiUrl;
    this.fileName = vcfUrl.split('?')[0].split('/').pop() || 'remote.vcf.gz';
    this.tbiName = tbiUrl.split('?')[0].split('/').pop() || `${this.fileName}.tbi`;
    this.fileSizeBytes = 0;
    this.vcfHandle = new RemoteRangeFilehandle(vcfUrl, bearerToken);
    this.tbiHandle = new RemoteRangeFilehandle(tbiUrl, bearerToken);
    this.tabix = new TabixIndexedFile({
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      filehandle: this.vcfHandle as any,
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      tbiFilehandle: this.tbiHandle as any,
      chunkCacheSize: 2 * 1024 * 1024,
    });
  }

  static async open(
    rawVcfUrl: string,
    options: { tbiUrl?: string; bearerToken?: string } = {}
  ): Promise<RemoteTabixVcfReader> {
    const vcfUrl = normalizeRemoteVcfUrl(rawVcfUrl);
    const tbiUrl = options.tbiUrl?.trim()
      ? normalizeRemoteVcfUrl(options.tbiUrl.trim())
      : deriveTbiUrl(vcfUrl);

    const inst = new RemoteTabixVcfReader(vcfUrl, tbiUrl, options.bearerToken?.trim() || undefined);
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
      sliceOps: this.vcfHandle.rangeRequests + this.tbiHandle.rangeRequests,
      elapsedMs: performance.now() - t0,
    };
  }
}
