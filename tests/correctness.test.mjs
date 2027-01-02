import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { describe, it } from 'node:test';
import { fileURLToPath } from 'node:url';

import {
  AF_BUCKETS,
  exportVariantsToCsv,
  exportVariantsToVcf,
  filterVisualVariants,
  isTrustedHuggingFaceUrl,
  parseLocalVcfFile,
} from '../packages/vcf-core/dist/index.js';
import { renderFigureSvg } from '../packages/svg-core/dist/index.js';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const REPO = path.resolve(__dirname, '..');
const CLI = path.join(REPO, 'packages/vcf-fig/bin/vcf-fig.mjs');

function sha256(str) {
  return crypto.createHash('sha256').update(str, 'utf8').digest('hex');
}

describe('1. Missing AF/AC semantics & singleton counts', () => {
  it('keeps missing AF as undefined, puts record in No AF bucket, and never counts it as singleton', async () => {
    const vcfText = [
      '##fileformat=VCFv4.3',
      '##INFO=<ID=CLNSIG,Number=1,Type=String,Description="ClinSig">',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      '17\t41200001\trs1\tA\tG\t.\t.\tCLNSIG=Pathogenic',
      '17\t41200002\trs2\tC\tT\t99\tPASS\tAC=1;AN=1000;AF=0.001;CLNSIG=Pathogenic',
      '17\t41200003\trs3\tG\tA\t99\tPASS\tAC=50;AN=1000;AF=0.05;CLNSIG=Benign',
    ].join('\n');

    const res = await parseLocalVcfFile(new Blob([vcfText]));
    assert.equal(res.variants.length, 3);
    assert.equal(res.variants[0].af, undefined, 'missing AF must stay undefined, not 0');
    assert.equal(res.variants[1].af, 0.001);
    assert.equal(res.variants[2].af, 0.05);

    const missingBucket = AF_BUCKETS.find((b) => b.id === 'missing');
    const singletonBucket = AF_BUCKETS.find((b) => b.id === 'singleton');
    assert.ok(missingBucket && singletonBucket);

    assert.equal(missingBucket.test(res.variants[0]), true);
    assert.equal(singletonBucket.test(res.variants[0]), false, 'missing AF/AC must NOT be a singleton');
    assert.equal(singletonBucket.test(res.variants[1]), true, 'AC=1 should be a singleton');
    assert.equal(singletonBucket.test(res.variants[2]), false);

    // CSV export must leave AF blank rather than writing 0
    const csv = exportVariantsToCsv(res.variants);
    const csvRow1 = csv.split('\n')[1].split(',');
    assert.equal(csvRow1[6], '', 'CSV AF cell for missing AF should be empty string');
  });

  it('real ClinVar BRCA1 sample has 0 false singletons among records lacking AF/AC', async () => {
    const buf = fs.readFileSync(path.join(REPO, 'web/public/samples/clinvar_brca1_grch37.vcf.bgz'));
    const res = await parseLocalVcfFile(new Blob([buf]));
    assert.equal(res.variants.length, 15409);
    const missingBucket = AF_BUCKETS.find((b) => b.id === 'missing');
    const singletonBucket = AF_BUCKETS.find((b) => b.id === 'singleton');
    const missingCount = res.variants.filter((v) => missingBucket.test(v)).length;
    const singletonCount = res.variants.filter((v) => singletonBucket.test(v)).length;
    assert.equal(missingCount, 13987);
    assert.equal(singletonCount, 0, 'ClinVar BRCA1 records without AF/AC must not be counted as singletons');
  });
});

describe('2. Strict VCF 4.3 PASS filtering', () => {
  it('rejects unassessed FILTER="." in both filterVisualVariants and renderFigureSvg with actionable warning', async () => {
    const vcfText = [
      '##fileformat=VCFv4.3',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      '17\t41200010\trs10\tA\tG\t.\t.\tCLNSIG=Pathogenic',
      '17\t41200020\trs20\tC\tT\t.\t.\tCLNSIG=Pathogenic',
    ].join('\n');
    const res = await parseLocalVcfFile(new Blob([vcfText]));

    const filtered = filterVisualVariants(res.variants, { passOnly: true });
    assert.equal(filtered.length, 0, 'FILTER="." must NOT pass strict passOnly');

    const fig = renderFigureSvg(
      {
        region: { contig: '17', start: 41200000, end: 41200100 },
        assembly: 'GRCh37',
        filters: { passOnly: true },
        layout: { widthMm: 89, mode: 'lollipop', intronScale: 'linear' },
      },
      res.variants
    );
    assert.equal(fig.report.variantsPlotted, 0);
    assert.ok(
      fig.report.warnings.some((w) => w.includes("FILTER='.'") && w.includes('unassessed')),
      `Expected unassessed FILTER warning, got: ${JSON.stringify(fig.report.warnings)}`
    );
  });
});

describe('3. Pinning / highlightIds must not silently bypass active filters', () => {
  it('excludes pinned variant failing active filter and warns in RenderReport', () => {
    const variants = [
      { contig: '17', pos: 41200010, id: '111', ref: 'A', alt: 'G', filter: 'LowQual', af: 0.25, clnsig: 'Benign' },
      { contig: '17', pos: 41200020, id: '222', ref: 'C', alt: 'T', filter: 'PASS', af: 0.0001, clnsig: 'Pathogenic' },
    ];
    const fig = renderFigureSvg(
      {
        region: { contig: '17', start: 41200000, end: 41200100 },
        assembly: 'GRCh37',
        filters: { passOnly: true, consequences: ['pathogenic'], highlightIds: ['111'] },
        layout: { widthMm: 89, mode: 'lollipop', intronScale: 'linear' },
      },
      variants
    );
    assert.equal(fig.report.variantsPlotted, 1, 'Pinned LowQual/Benign variant must NOT bypass passOnly/consequences');
    assert.ok(
      fig.report.warnings.some((w) => w.includes('pinned/highlighted variant(s) excluded by active filters')),
      `Expected excluded highlight warning, got: ${JSON.stringify(fig.report.warnings)}`
    );
  });
});

describe('4. Multi-contig retention & truncation reporting', () => {
  it('retains all 3 records across 2 contigs in contigSummaries', async () => {
    const vcfText = [
      '##fileformat=VCFv4.3',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      'chr1\t100\trs1\tA\tG\t50\tPASS\tAF=0.01',
      'chr1\t200\trs2\tC\tT\t60\tPASS\tAF=0.02',
      'chr2\t500\trs3\tG\tA\t70\tPASS\tAF=0.03',
    ].join('\n');
    const res = await parseLocalVcfFile(new Blob([vcfText]));
    assert.equal(res.variants.length, 3, 'All 3 records across both contigs must be retained');
    assert.equal(res.truncated, false);
    assert.deepEqual(res.contigsSeen, ['chr1', 'chr2']);
    assert.equal(res.contigSummaries.length, 2);
    assert.deepEqual(res.contigSummaries[0], { contig: 'chr1', count: 2, minPos: 100, maxPos: 200 });
    assert.deepEqual(res.contigSummaries[1], { contig: 'chr2', count: 1, minPos: 500, maxPos: 500 });
  });

  it('sets truncated=true and totalRecordsSeen > maxVariants when capped', async () => {
    const vcfText = [
      '##fileformat=VCFv4.3',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      'chr1\t100\trs1\tA\tG\t50\tPASS\tAF=0.01',
      'chr1\t200\trs2\tC\tT\t60\tPASS\tAF=0.02',
      'chr1\t300\trs3\tG\tA\t70\tPASS\tAF=0.03',
    ].join('\n');
    const res = await parseLocalVcfFile(new Blob([vcfText]), { maxVariants: 2 });
    assert.equal(res.variants.length, 2);
    assert.equal(res.truncated, true);
    assert.ok(res.totalRecordsSeen >= 3);
  });
});

describe('5. Lossless filtered .vcf export on 100-sample CHEK2 cohort', () => {
  it('preserves sample genotypes, IDs, QUAL, INFO, FORMAT, and contains zero ozl-vcf remnants', async () => {
    const buf = fs.readFileSync(path.join(REPO, 'web/public/samples/1kgp3_chek2_100s_grch37.vcf.bgz'));
    const res = await parseLocalVcfFile(new Blob([buf]));
    assert.equal(res.sampleNames.length, 100);

    const slice = res.variants.slice(0, 5);
    const exported = exportVariantsToVcf(slice, {
      sourceUrl: '1kgp3_chek2_100s_grch37.vcf.bgz',
      headerLines: res.headerLines,
    });
    assert.ok(!exported.includes('##source=ozl-vcf'), 'Exported VCF must not contain synthetic ##source=ozl-vcf');
    assert.ok(!exported.includes('OZL_CAT'), 'Exported VCF must not contain stale OZL_CAT tag');
    assert.ok(exported.includes('##vcffig_export=filtered_slice'));

    const lines = exported.trim().split('\n');
    const chromLine = lines.find((l) => l.startsWith('#CHROM\t'));
    assert.ok(chromLine, 'Missing #CHROM header line');
    assert.equal(chromLine.split('\t').length, 9 + 100, 'Must preserve all 100 sample columns');

    const dataLines = lines.filter((l) => !l.startsWith('#'));
    assert.equal(dataLines.length, 5);
    for (let i = 0; i < 5; i++) {
      assert.equal(dataLines[i], slice[i].rawLine, `Exported record ${i} must match original VCF line losslessly`);
      assert.equal(dataLines[i].split('\t').length, 9 + 100, 'Data row must preserve all 100 sample genotypes');
    }
  });
});

describe('6. Hugging Face credential host isolation', () => {
  it('allows only HTTPS huggingface.co hosts and rejects all other origins', () => {
    assert.equal(isTrustedHuggingFaceUrl('https://huggingface.co/datasets/org/repo/resolve/main/a.vcf.gz'), true);
    assert.equal(isTrustedHuggingFaceUrl('https://cdn-lfs.huggingface.co/repos/a.vcf.gz'), true);
    assert.equal(isTrustedHuggingFaceUrl('http://huggingface.co/datasets/org/repo/resolve/main/a.vcf.gz'), false);
    assert.equal(isTrustedHuggingFaceUrl('https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz'), false);
    assert.equal(isTrustedHuggingFaceUrl('https://evil-huggingface.co/datasets/org/repo/a.vcf.gz'), false);
    assert.equal(isTrustedHuggingFaceUrl('https://huggingface.co.evil.com/a.vcf.gz'), false);
    assert.equal(isTrustedHuggingFaceUrl('https://s3.amazonaws.com/bucket/file.vcf.gz'), false);
    assert.equal(isTrustedHuggingFaceUrl('not-a-url'), false);
  });
});

describe('7. Reference Publication SVGs regenerate byte-identically via vcf-fig CLI', () => {
  const cases = [
    {
      name: '01_brca1_clinvar_density_89mm.svg',
      args: [
        'render', path.join(REPO, 'web/public/samples/clinvar_brca1_grch37.vcf.bgz'),
        '--gene', 'BRCA1', '--assembly', 'GRCh37', '--consequences', 'pathogenic,likely_pathogenic',
        '--mode', 'density', '--intron-scale', 'compressed', '--width', '89mm',
        '--title', 'BRCA1 Pathogenic Variants (ClinVar GRCh37)',
      ],
    },
    {
      name: '02_tp53_clinvar_hotspots_136mm.svg',
      args: [
        'render', path.join(REPO, 'web/public/samples/clinvar_tp53_grch37.vcf.bgz'),
        '--gene', 'TP53', '--region', '17:7577025-7577595', '--assembly', 'GRCh37', '--consequences', 'pathogenic',
        '--mode', 'lollipop', '--intron-scale', 'compressed', '--width', '136mm', '--max-labels', '4',
        '--highlight', '140821,12366,12356,376655',
        '--title', 'TP53 Exons 7–8 Pathogenic Hotspots (ClinVar)',
      ],
    },
    {
      name: '03_app_gnomad_v41_grch38_180mm.svg',
      args: [
        'render', path.join(REPO, 'web/public/samples/gnomad_app_grch38.vcf.bgz'),
        '--gene', 'APP', '--assembly', 'GRCh38', '--pass-only', '--consequences', 'plof,missense,synonymous',
        '--mode', 'density', '--intron-scale', 'compressed', '--width', '180mm',
        '--title', 'APP Coding Variants Across 18 Exons (gnomAD v4.1 · GRCh38)',
      ],
    },
    {
      name: '04_sod1_gnomad_v41_grch38_136mm.svg',
      args: [
        'render', path.join(REPO, 'web/public/samples/gnomad_sod1_grch38.vcf.bgz'),
        '--gene', 'SOD1', '--assembly', 'GRCh38', '--pass-only', '--af-max', '0.000003',
        '--consequences', 'plof,missense', '--mode', 'lollipop', '--intron-scale', 'compressed',
        '--width', '136mm', '--max-labels', '5',
        '--title', 'SOD1 Ultra-Rare pLoF & Missense Variants (gnomAD v4.1 · GRCh38)',
      ],
    },
  ];

  for (const c of cases) {
    it(`regenerates examples/${c.name} byte-identically with 0 <clipPath> and 0 warnings`, () => {
      const tmpOut = `/tmp/test_${c.name}`;
      const stdout = execFileSync('node', [CLI, ...c.args, '--out', tmpOut, '--report', 'json'], {
        encoding: 'utf8',
      });
      const report = JSON.parse(stdout);
      assert.deepEqual(report.warnings, [], `Unexpected warnings for ${c.name}: ${JSON.stringify(report.warnings)}`);

      const got = fs.readFileSync(tmpOut, 'utf8');
      const expected = fs.readFileSync(path.join(REPO, 'examples', c.name), 'utf8');
      assert.ok(!got.includes('<clipPath'), `${c.name} must contain zero <clipPath>`);
      assert.equal(sha256(got), sha256(expected), `${c.name} SHA-256 diverged from examples/${c.name}`);
      fs.unlinkSync(tmpOut);
    });
  }
});
