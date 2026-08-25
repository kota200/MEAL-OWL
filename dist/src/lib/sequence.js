export const BASE = { A: 0, C: 1, G: 2, T: 3 };
const DECODE = ['A', 'C', 'G', 'T'];

export function reverseComplement(sequence) {
  let out = '';
  for (let i = sequence.length - 1; i >= 0; i--) {
    const base = sequence.charCodeAt(i) & ~32;
    out += base === 65 ? 'T' : base === 67 ? 'G' : base === 71 ? 'C' : base === 84 ? 'A' : 'N';
  }
  return out;
}

export function encodeKmer(kmer) {
  let value = 0;
  for (let i = 0; i < kmer.length; i++) {
    const base = BASE[kmer[i].toUpperCase()];
    if (base === undefined) return null;
    value = value * 4 + base;
  }
  return value >>> 0;
}

export function decodeKmer(value, k) {
  const result = new Array(k);
  for (let i = k - 1; i >= 0; i--) { result[i] = DECODE[value % 4]; value = Math.floor(value / 4); }
  return result.join('');
}

export function reverseComplementCode(value, k) {
  let result = 0;
  for (let i = 0; i < k; i++) { result = result * 4 + (3 - (value % 4)); value = Math.floor(value / 4); }
  return result >>> 0;
}

export function canonicalCode(value, k, merge = true) {
  if (!merge) return value >>> 0;
  const rc = reverseComplementCode(value, k);
  return Math.min(value >>> 0, rc >>> 0) >>> 0;
}

/** Calls callback once for each distinct valid A/C/G/T k-mer in one sequence. */
export function presentKmers(sequence, k, merge, callback) {
  let code = 0, valid = 0;
  const divisor = 4 ** (k - 1);
  const seen = new Set();
  for (let i = 0; i < sequence.length; i++) {
    const base = BASE[sequence[i].toUpperCase()];
    if (base === undefined) { code = 0; valid = 0; continue; }
    code = ((code % divisor) * 4 + base) >>> 0;
    valid++;
    if (valid >= k) seen.add(canonicalCode(code, k, merge));
  }
  for (const motif of seen) callback(motif);
}

/**
 * Counts every valid (including overlapping) occurrence of a motif.  This is
 * deliberately separate from presentKmers(): enrichment is still one vote per
 * gene, while expression plots use an exact per-gene copy number.
 */
export function countMotifOccurrences(sequence, motif, mergeRc = false, countOverlaps = true) {
  const normalized = String(motif || '').toUpperCase();
  const k = normalized.length;
  const motifCode = encodeKmer(normalized);
  if (motifCode === null || k < 1 || k > 15) return 0;
  const wanted = canonicalCode(motifCode, k, mergeRc);
  let code = 0, valid = 0, count = 0;
  const divisor = 4 ** (k - 1);
  for (let i = 0; i < sequence.length; i++) {
    const base = BASE[sequence[i].toUpperCase()];
    if (base === undefined) { code = 0; valid = 0; continue; }
    code = ((code % divisor) * 4 + base) >>> 0;
    valid++;
    if (valid >= k && canonicalCode(code, k, mergeRc) === wanted) {
      count++;
      if (!countOverlaps) { code = 0; valid = 0; i += k - 1; }
    }
  }
  return count;
}

/**
 * Counts overlapping matches for a DNA-oriented regular expression. Ambiguous
 * bases split the sequence, so a regex window can never cross an N or match it
 * through a dot. Reverse-complement merging is intentionally for exact motifs
 * only: a generic regular expression cannot be safely reverse-complemented.
 */
export function countMotifPatternOccurrences(sequence, pattern, countOverlaps = true) {
  let matcher, emptinessCheck;
  try {
    matcher = new RegExp(`(?=(${pattern}))`, 'gi');
    emptinessCheck = new RegExp(pattern, 'i');
  } catch {
    throw new Error('Motif regular expression is invalid.');
  }
  if (emptinessCheck.test('')) throw new Error('Motif regular expression must match at least one base.');
  let count = 0;
  for (const part of String(sequence || '').toUpperCase().split(/[^ACGT]+/)) {
    matcher.lastIndex = 0;
    let match;
    while ((match = matcher.exec(part))) {
      if (!match[1]?.length) throw new Error('Motif regular expression must match at least one base.');
      count++;
      // Lookaheads are zero-width. Advance by one for all overlaps, or past
      // this match when non-overlapping copy numbers are requested.
      matcher.lastIndex = match.index + (countOverlaps ? 1 : match[1].length);
    }
  }
  return count;
}

export function tssSegments(gene, settings) {
  const tss = gene.strand === '-' ? gene.end : gene.start;
  const [start, end] = gene.strand === '-'
    ? [tss - settings.downstream + 1, tss + settings.upstream]
    : [tss - settings.upstream, tss + settings.downstream - 1];
  return [{ start, end }];
}

export function cdsSegments(gene, settings) {
  if (!gene.cdsStart || !gene.cdsEnd) return null;
  const low = gene.cdsStart, high = gene.cdsEnd;
  if (gene.strand !== '-') {
    const pieces = [{ start: low - settings.flank5, end: low - 1 }];
    if (settings.includeCds) pieces.push({ start: low, end: high });
    pieces.push({ start: high + 1, end: high + settings.flank3 });
    return pieces;
  }
  const pieces = [{ start: high + 1, end: high + settings.flank5 }];
  if (settings.includeCds) pieces.push({ start: low, end: high });
  pieces.push({ start: low - settings.flank3, end: low - 1 });
  return pieces;
}

export function clippedSegments(gene, settings, sequenceLength) {
  const raw = settings.mode === 'cds' ? cdsSegments(gene, settings) : tssSegments(gene, settings);
  if (!raw) return { segments: null, clipped: false };
  let clipped = false;
  const segments = [];
  for (const piece of raw) {
    const start = Math.max(1, piece.start), end = Math.min(sequenceLength, piece.end);
    if (start !== piece.start || end !== piece.end) clipped = true;
    if (start <= end) segments.push({ start, end });
  }
  return { segments, clipped };
}
