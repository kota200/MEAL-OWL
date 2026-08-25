export function logFactorials(max) {
  const logs = new Float64Array(max + 1);
  for (let i = 2; i <= max; i++) logs[i] = logs[i - 1] + Math.log(i);
  return logs;
}
function logChoose(n, k, logs) { return k < 0 || k > n ? -Infinity : logs[n] - logs[k] - logs[n - k]; }
function logAdd(a, b) { if (a === -Infinity) return b; if (b === -Infinity) return a; return a > b ? a + Math.log1p(Math.exp(b - a)) : b + Math.log1p(Math.exp(a - b)); }

/** One-sided (enrichment) Fisher exact test: P(X >= observed). */
export function fisherEnrichment(a, b, c, d, logs) {
  const n = a + b + c + d, row1 = a + b, col1 = a + c;
  if (!n || !row1 || !col1) return 1;
  const max = Math.min(row1, col1), denominator = logChoose(n, row1, logs);
  let total = -Infinity;
  for (let x = a; x <= max; x++) total = logAdd(total, logChoose(col1, x, logs) + logChoose(n - col1, row1 - x, logs) - denominator);
  return Math.min(1, Math.exp(total));
}

export function oddsRatio(a, b, c, d) {
  if (b * c === 0) return a * d === 0 ? 0 : Infinity;
  return (a * d) / (b * c);
}

export function benjaminiHochberg(rows) {
  const ordered = [...rows].sort((x, y) => x.pValue - y.pValue);
  let previous = 1;
  for (let i = ordered.length - 1; i >= 0; i--) {
    const adjusted = Math.min(previous, (ordered[i].pValue * ordered.length) / (i + 1));
    ordered[i].fdr = Math.min(1, adjusted);
    previous = ordered[i].fdr;
  }
  return ordered;
}
