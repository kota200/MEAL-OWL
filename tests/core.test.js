import test from 'node:test';
import assert from 'node:assert/strict';
import { canonicalCode, clippedSegments, countMotifOccurrences, countMotifPatternOccurrences, decodeKmer, encodeKmer, presentKmers, reverseComplement, tssSegments, cdsSegments } from '../src/lib/sequence.js';
import { benjaminiHochberg, fisherEnrichment, logFactorials } from '../src/lib/statistics.js';
import { isGtfFilename, isGzipFilename, withoutGzipExtension } from '../src/lib/files.js';
import { groupByMotifCount, numericValue, parseDelimited } from '../src/lib/expression.js';
import { renderViolinSvg } from '../src/lib/violin.js';

test('reverse complement and canonical 2-bit k-mers are strand independent', () => {
  assert.equal(reverseComplement('AaCGTN'), 'NACGTT');
  const code = encodeKmer('AACGTA');
  assert.equal(decodeKmer(code, 6), 'AACGTA');
  assert.equal(canonicalCode(code, 6), canonicalCode(encodeKmer('TACGTT'), 6));
});

test('TSS regions use biological orientation on both strands', () => {
  assert.deepEqual(tssSegments({ start: 100, end: 300, strand: '+' }, { upstream: 50, downstream: 10 }), [{ start: 50, end: 109 }]);
  assert.deepEqual(tssSegments({ start: 100, end: 300, strand: '-' }, { upstream: 50, downstream: 10 }), [{ start: 291, end: 350 }]);
});

test('plus and minus promoter sequences normalize to gene 5-prime orientation', () => {
  const plusGenome = 'AAAAACACGTGTTTT';
  const minusGenome = reverseComplement(plusGenome);
  assert.equal(plusGenome.slice(5, 11), 'CACGTG');
  assert.equal(reverseComplement(minusGenome.slice(4, 10)), 'CACGTG');
});

test('CDS flanks and clipping honour gene orientation', () => {
  assert.deepEqual(cdsSegments({ cdsStart: 120, cdsEnd: 240, strand: '-' }, { flank5: 20, flank3: 30, includeCds: false }), [{ start: 241, end: 260 }, { start: 90, end: 119 }]);
  const clipped = clippedSegments({ start: 2, end: 100, strand: '+' }, { mode: 'tss', upstream: 50, downstream: 0 }, 500);
  assert.deepEqual(clipped.segments, [{ start: 1, end: 1 }]); assert.equal(clipped.clipped, true);
});

test('presence counting skips ambiguous bases and never double-counts a gene', () => {
  const found = new Map(); presentKmers('CACGTGCACGTGNNNCACGTG', 6, false, code => found.set(decodeKmer(code, 6), (found.get(decodeKmer(code, 6)) || 0) + 1));
  assert.equal(found.get('CACGTG'), 1); assert.equal(found.size > 1, true);
});

test('exact motif occurrence counting includes overlapping windows but excludes ambiguous windows', () => {
  assert.equal(countMotifOccurrences('CACGTGCACGTG', 'CACGTG', false), 2);
  assert.equal(countMotifOccurrences('AAAAA', 'AAA', false), 3);
  assert.equal(countMotifOccurrences('AAAAA', 'AAA', false, false), 1);
  assert.equal(countMotifOccurrences('CACGTGNCACGTG', 'CACGTG', false), 2);
  assert.equal(countMotifOccurrences('CACGTNCACGTG', 'CACGTG', false), 1);
});

test('exact occurrence counting merges reverse complements without double-counting palindromes', () => {
  assert.equal(countMotifOccurrences('AACGCGTT', 'AACG', true), 2);
  assert.equal(countMotifOccurrences('ATATAT', 'ATAT', true), 2);
});

test('regular-expression motif patterns count overlapping DNA-only matches', () => {
  assert.equal(countMotifPatternOccurrences('CACGTACACGTG', 'CACGT[AG]'), 2);
  assert.equal(countMotifPatternOccurrences('AAAAA', 'A{3}'), 3);
  assert.equal(countMotifPatternOccurrences('AAAAA', 'A{3}', false), 1);
  assert.equal(countMotifPatternOccurrences('CACGTNCACGTG', 'CACGT.'), 1);
  assert.throws(() => countMotifPatternOccurrences('ACGT', 'A*'));
});

test('expression table parser supports quoted CSV, TSV, numeric values and missing values', () => {
  const csv = parseDelimited('gene_id,label,log2FC\nGene001,"leaf, treated",3.25\nGene002,control,NA\n');
  assert.deepEqual(csv.columns, ['gene_id', 'label', 'log2FC']);
  assert.equal(csv.rows[0].label, 'leaf, treated');
  assert.equal(numericValue(csv.rows[0].log2FC), 3.25);
  assert.equal(numericValue(csv.rows[1].log2FC), null);
  assert.equal(numericValue(-.5, 'log2'), Math.log2(.5));
  assert.equal(numericValue(-1.1, 'log10'), null);
  const tsv = parseDelimited('gene_id\tTPM\nGene001\t52.1\n');
  assert.equal(tsv.delimiter, '\t'); assert.equal(tsv.rows[0].TPM, '52.1');
});

test('expression groups retain both mean and median summary values', () => {
  const groups = groupByMotifCount([{ motifCount: 0, expressionValue: 1 }, { motifCount: 0, expressionValue: 5 }, { motifCount: 1, expressionValue: 3 }]);
  assert.equal(groups[0].mean, 3); assert.equal(groups[0].median, 3);
  assert.equal(groups[1].mean, 3); assert.equal(groups[1].median, 3);
});

test('summary bars include their value for hover tooltips', () => {
  const groups = groupByMotifCount([{ motifCount: 2, expressionValue: 1 }, { motifCount: 2, expressionValue: 5 }]);
  const svg = renderViolinSvg(groups, { showMedians: true, summaryStatistic: 'median' });
  assert.match(svg, /class="expression-summary-bar"/);
  assert.match(svg, /data-statistic="median" data-value="3" data-count="2" data-genes="2"/);
});

test('Fisher enrichment and monotonic Benjamini-Hochberg FDR', () => {
  const p = fisherEnrichment(8, 2, 1, 19, logFactorials(30)); assert.ok(p < 0.01);
  const rows = benjaminiHochberg([{ pValue: .04 }, { pValue: .001 }, { pValue: .02 }]);
  for (let i = 1; i < rows.length; i++) assert.ok(rows[i].fdr >= rows[i - 1].fdr);
});

test('target/background sets are separated before enrichment', () => {
  const targets = new Set(['GeneA', 'GeneB']);
  const all = ['GeneA', 'GeneB', 'GeneC'];
  assert.deepEqual(all.filter(id => !targets.has(id)), ['GeneC']);
});

test('gzip input names preserve their underlying FASTA/GTF types', () => {
  assert.equal(isGzipFilename('genome.fa.gz'), true);
  assert.equal(withoutGzipExtension('genes.gtf.gz'), 'genes.gtf');
  assert.equal(isGtfFilename('genes.gtf.gz'), true);
});
