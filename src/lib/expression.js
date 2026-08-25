/** Parse a small gene-level CSV/TSV table locally, respecting CSV quotes. */
export function detectDelimiter(text) {
  const first = String(text || '').split(/\r?\n/, 1)[0] || '';
  return countDelimited(first, '\t') > countDelimited(first, ',') ? '\t' : ',';
}

function countDelimited(line, delimiter) {
  let count = 0, quoted = false;
  for (let i = 0; i < line.length; i++) {
    if (line[i] === '"') {
      if (quoted && line[i + 1] === '"') i++;
      else quoted = !quoted;
    } else if (!quoted && line[i] === delimiter) count++;
  }
  return count;
}

export function parseDelimited(text, delimiter = detectDelimiter(text)) {
  const rows = []; let row = [], cell = '', quoted = false;
  const input = String(text || '').replace(/^\uFEFF/, '');
  for (let i = 0; i < input.length; i++) {
    const char = input[i];
    if (char === '"') {
      if (quoted && input[i + 1] === '"') { cell += '"'; i++; }
      else quoted = !quoted;
    } else if (!quoted && char === delimiter) { row.push(cell); cell = ''; }
    else if (!quoted && (char === '\n' || char === '\r')) {
      if (char === '\r' && input[i + 1] === '\n') i++;
      row.push(cell); if (row.some(value => value !== '')) rows.push(row); row = []; cell = '';
    } else cell += char;
  }
  if (cell || row.length) { row.push(cell); if (row.some(value => value !== '')) rows.push(row); }
  const [headers = [], ...data] = rows;
  const columns = headers.map((value, index) => value.trim() || `Column ${index + 1}`);
  return { delimiter, columns, rows: data.map(values => Object.fromEntries(columns.map((column, index) => [column, values[index] ?? '']))) };
}

export function numericValue(value, transformation = 'none') {
  const raw = String(value ?? '').trim();
  if (!raw || /^(na|nan|null)$/i.test(raw)) return null;
  const number = Number(raw);
  if (!Number.isFinite(number)) return null;
  if (transformation === 'log2' || transformation === 'log10') {
    if (number < -1) return null;
    return transformation === 'log2' ? Math.log2(number + 1) : Math.log10(number + 1);
  }
  return number;
}

export function median(values) {
  const sorted = [...values].sort((a, b) => a - b), middle = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}

export function mean(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

export function groupByMotifCount(rows) {
  const groups = new Map();
  for (const row of rows) {
    const values = groups.get(row.motifCount) || [];
    values.push(row); groups.set(row.motifCount, values);
  }
  return [...groups.entries()].sort(([a], [b]) => a - b).map(([count, values]) => {
    const expression = values.map(row => row.expressionValue);
    return { count, values, mean: mean(expression), median: median(expression) };
  });
}
