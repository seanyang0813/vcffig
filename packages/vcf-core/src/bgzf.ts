/**
 * Universal VCF / GZIP / BGZF streaming reader for browsers (Chrome, Safari, Firefox) and Node 24+.
 *
 * Why this exists:
 * Virtually all bioinformatics `.vcf.gz` files are BGZF (Blocked GNU Zip Format — concatenated
 * <= 64 KB RFC 1952 gzip members carrying a `BC` extra subfield with `BSIZE`).
 * Native `DecompressionStream('gzip')` throws `ERR_TRAILING_JUNK_AFTER_STREAM_END` in Node 24
 * or silently stops after the first 64 KB block in some browsers when fed multi-member BGZF streams.
 *
 * This helper detects BGZF headers, slices each member cleanly using `BSIZE`, skips empty 28-byte
 * EOF blocks, and decompresses members through native `DecompressionStream('gzip')` (with parallel
 * mini-batches for speed) while falling back seamlessly to standard single-stream gzip or plain VCF.
 */

function parseBgzfBlockSize(buf: Uint8Array, offset: number, available: number): number | null {
  if (available < 18) return null;
  if (buf[offset] !== 0x1f || buf[offset + 1] !== 0x8b || buf[offset + 2] !== 8) return null;
  const flg = buf[offset + 3];
  if ((flg & 0x04) === 0) return null; // FEXTRA must be set for BGZF

  const xlen = buf[offset + 10] | (buf[offset + 11] << 8);
  const extraEnd = 12 + xlen;
  if (available < extraEnd) return null;

  let p = 12;
  while (p + 4 <= extraEnd) {
    const si1 = buf[offset + p];
    const si2 = buf[offset + p + 1];
    const slen = buf[offset + p + 2] | (buf[offset + p + 3] << 8);
    if (si1 === 66 && si2 === 67 && slen === 2 && p + 6 <= extraEnd) {
      const bsizeMinus1 = buf[offset + p + 4] | (buf[offset + p + 5] << 8);
      const bsize = bsizeMinus1 + 1;
      if (bsize >= 28 && bsize <= 65536) {
        return bsize;
      }
      return null;
    }
    p += 4 + slen;
  }
  return null;
}

async function decompressGzipMember(member: Uint8Array): Promise<Uint8Array> {
  // Fast-skip standard 28-byte BGZF empty EOF block (ISIZE === 0)
  const len = member.byteLength;
  if (len === 28) {
    const isize =
      (member[len - 4] |
        (member[len - 3] << 8) |
        (member[len - 2] << 16) |
        (member[len - 1] << 24)) >>>
      0;
    if (isize === 0) return new Uint8Array(0);
  }
  const ab = await new Response(
    new Blob([member as unknown as BlobPart])
      .stream()
      .pipeThrough(new DecompressionStream('gzip') as unknown as TransformStream<Uint8Array, Uint8Array>)
  ).arrayBuffer();
  return new Uint8Array(ab);
}

/**
 * Opens a plain `.vcf`, standard `.vcf.gz`, or multi-member BGZF `.vcf.gz` `Blob`/`File`
 * as a clean UTF-8 byte `ReadableStream<Uint8Array>`.
 */
export async function openVcfByteStream(file: Blob): Promise<ReadableStream<Uint8Array>> {
  const probeLen = Math.min(file.size, 64);
  if (probeLen < 2) return file.stream();

  const probe = new Uint8Array(await file.slice(0, probeLen).arrayBuffer());
  const isGzip = probe[0] === 0x1f && probe[1] === 0x8b;
  if (!isGzip) {
    return file.stream();
  }

  if (typeof DecompressionStream === 'undefined') {
    throw new Error(
      'This browser does not support DecompressionStream("gzip"). Decompress the .vcf.gz or pack to .vcf.ozl.'
    );
  }

  // Check if this is a BGZF multi-member archive
  const firstBsize = parseBgzfBlockSize(probe, 0, probe.byteLength);
  if (firstBsize === null) {
    // Standard single-member .vcf.gz
    return file
      .stream()
      .pipeThrough(new DecompressionStream('gzip') as unknown as TransformStream<Uint8Array, Uint8Array>);
  }

  // Multi-member BGZF streaming reader (reads file in 2 MiB slices and decompresses members in mini-batches)
  const WINDOW_BYTES = 2 * 1024 * 1024;
  const BATCH_BLOCKS = 8;
  let fileOffset = 0;
  let windowBuf = new Uint8Array(0);
  let windowPos = 0;

  const ensureBytes = async (needed: number): Promise<void> => {
    const remaining = windowBuf.byteLength - windowPos;
    if (remaining >= needed || fileOffset >= file.size) return;

    const toRead = Math.min(file.size - fileOffset, Math.max(WINDOW_BYTES, needed));
    const nextChunk = new Uint8Array(await file.slice(fileOffset, fileOffset + toRead).arrayBuffer());
    fileOffset += nextChunk.byteLength;

    if (remaining === 0) {
      windowBuf = nextChunk;
      windowPos = 0;
    } else {
      const merged = new Uint8Array(remaining + nextChunk.byteLength);
      merged.set(windowBuf.subarray(windowPos), 0);
      merged.set(nextChunk, remaining);
      windowBuf = merged;
      windowPos = 0;
    }
  };

  return new ReadableStream<Uint8Array>({
    async pull(controller) {
      const batch: Uint8Array[] = [];

      while (batch.length < BATCH_BLOCKS) {
        await ensureBytes(64);
        const avail = windowBuf.byteLength - windowPos;
        if (avail === 0) break;

        let bsize = parseBgzfBlockSize(windowBuf, windowPos, avail);
        if (bsize === null) {
          // Header might have XLEN > 52 bytes; ensure up to 65536 bytes before giving up
          await ensureBytes(65536);
          const avail2 = windowBuf.byteLength - windowPos;
          bsize = parseBgzfBlockSize(windowBuf, windowPos, avail2);
          if (bsize === null) {
            throw new Error(
              `Corrupt or non-BGZF trailing member at byte offset ${fileOffset - avail2} in BGZF .vcf.gz`
            );
          }
        }

        await ensureBytes(bsize);
        const availAfter = windowBuf.byteLength - windowPos;
        if (availAfter < bsize) {
          throw new Error(
            `Truncated BGZF block (expected ${bsize} bytes, got ${availAfter} bytes at EOF)`
          );
        }

        batch.push(windowBuf.slice(windowPos, windowPos + bsize));
        windowPos += bsize;
      }

      if (batch.length === 0) {
        controller.close();
        return;
      }

      const decoded = await Promise.all(batch.map((m) => decompressGzipMember(m)));
      let enqueued = 0;
      for (const chunk of decoded) {
        if (chunk.byteLength > 0) {
          controller.enqueue(chunk);
          enqueued++;
        }
      }

      // If this batch only contained empty BGZF EOF marker blocks, pull again cleanly
      if (enqueued === 0) {
        if (windowBuf.byteLength - windowPos === 0 && fileOffset >= file.size) {
          controller.close();
        } else {
          // Enqueue empty chunk? Better: recursively check EOF cleanly via empty Uint8Array guard or loop
          controller.enqueue(new Uint8Array(0));
        }
      }
    },
  });
}
