import { mean, median } from './expression.js';

const palette = ['#9a9d4b', '#a8b63e', '#d4a72c', '#e28a32', '#cf5d4d', '#9f679b', '#5c9bb0'];
const esc = value => String(value).replace(/[&<>"']/g, char => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[char]);
const num = value => Number.isFinite(value) ? Number(value.toFixed(3)) : 0;

function gaussian(value) { return Math.exp(-0.5 * value * value) / Math.sqrt(2 * Math.PI); }
export function kde(values, min, max, steps = 64) {
  if (values.length < 2 || min === max) return [];
  const mean = values.reduce((sum, value) => sum + value, 0) / values.length;
  const deviation = Math.sqrt(values.reduce((sum, value) => sum + (value - mean) ** 2, 0) / Math.max(1, values.length - 1));
  const sorted = [...values].sort((a, b) => a - b);
  const iqr = sorted[Math.floor((sorted.length - 1) * .75)] - sorted[Math.floor((sorted.length - 1) * .25)];
  const scale = Math.max(1e-9, Math.min(deviation || Infinity, iqr / 1.34 || Infinity));
  const bandwidth = Math.max((max - min) / 100, 0.9 * scale * values.length ** -.2);
  return Array.from({ length: steps }, (_, index) => {
    const y = min + ((max - min) * index) / (steps - 1);
    return { y, density: values.reduce((sum, value) => sum + gaussian((y - value) / bandwidth), 0) / (values.length * bandwidth) };
  });
}

function jitter(key) {
  let hash = 2166136261;
  for (let i = 0; i < key.length; i++) { hash ^= key.charCodeAt(i); hash = Math.imul(hash, 16777619); }
  return ((hash >>> 0) / 4294967295) - .5;
}

/** Return a standalone, publication-oriented SVG violin plot. */
export function renderViolinSvg(groups, options = {}) {
  const width = Math.max(720, groups.length * 120 + 140), height = 540, margin = { top: 34, right: 30, bottom: 105, left: 82 };
  const plotWidth = width - margin.left - margin.right, plotHeight = height - margin.top - margin.bottom;
  const values = groups.flatMap(group => group.values.map(row => row.expressionValue));
  if (!values.length) return '';
  let low = Math.min(...values), high = Math.max(...values);
  if (low === high) { low -= 1; high += 1; } else { const pad = (high - low) * .08; low -= pad; high += pad; }
  const y = value => margin.top + ((high - value) / (high - low)) * plotHeight;
  const x = index => margin.left + plotWidth * ((index + .5) / groups.length);
  const ticks = 5;
  const svg = [`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="Expression by motif copy number" style="background:#fff;font-family:system-ui,-apple-system,Segoe UI,sans-serif">`, '<rect width="100%" height="100%" fill="#fff"/>'];
  for (let i = 0; i <= ticks; i++) { const value = low + ((high - low) * i) / ticks, py = y(value); svg.push(`<line x1="${margin.left}" y1="${num(py)}" x2="${width - margin.right}" y2="${num(py)}" stroke="#e7ece8" stroke-width="1"/>`, `<text x="${margin.left - 10}" y="${num(py + 4)}" text-anchor="end" fill="#26332c" font-size="12">${num(value)}</text>`); }
  svg.push(`<line x1="${margin.left}" y1="${margin.top}" x2="${margin.left}" y2="${height - margin.bottom}" stroke="#17241d" stroke-width="1.5"/>`, `<line x1="${margin.left}" y1="${height - margin.bottom}" x2="${width - margin.right}" y2="${height - margin.bottom}" stroke="#17241d" stroke-width="1.5"/>`);
  groups.forEach((group, index) => {
    const cx = x(index), entries = group.values, nums = entries.map(row => row.expressionValue), color = palette[index % palette.length];
    if (options.showViolin && nums.length >= 2) {
      const density = kde(nums, low, high), maximum = Math.max(...density.map(point => point.density), 1e-12), half = Math.min(42, (plotWidth / groups.length) * .34);
      const left = density.map(point => `${num(cx - (point.density / maximum) * half)},${num(y(point.y))}`).join(' ');
      const right = [...density].reverse().map(point => `${num(cx + (point.density / maximum) * half)},${num(y(point.y))}`).join(' ');
      svg.push(`<polygon points="${left} ${right}" fill="${color}" fill-opacity=".52" stroke="#26332c" stroke-width="1.3"/>`);
    }
    if (options.showPoints) {
      const limit = entries.length > 5000 ? 5000 : entries.length, stride = Math.max(1, Math.ceil(entries.length / limit));
      for (let rowIndex = 0; rowIndex < entries.length; rowIndex += stride) { const row = entries[rowIndex], px = cx + jitter(`${row.geneId}:${rowIndex}`) * 56, py = y(row.expressionValue); svg.push(`<circle class="expression-point" cx="${num(px)}" cy="${num(py)}" r="${entries.length > 1000 ? 1.6 : 2.3}" fill="#18231d" fill-opacity="${entries.length > 1000 ? .22 : .42}" data-gene="${esc(row.geneId)}" data-count="${group.count}" data-value="${num(row.expressionValue)}"/>`); }
    }
    if (options.showMedians) {
      const statistic = options.summaryStatistic === 'median' ? 'median' : 'mean', center = statistic === 'median' ? median(nums) : mean(nums), py = y(center);
      svg.push(`<line class="expression-summary-bar" x1="${num(cx - 26)}" y1="${num(py)}" x2="${num(cx + 26)}" y2="${num(py)}" stroke="#00aeb7" stroke-width="5" stroke-linecap="square" data-statistic="${statistic}" data-value="${num(center)}" data-count="${group.count}" data-genes="${entries.length}"/>`);
    }
    svg.push(`<text x="${num(cx)}" y="${height - margin.bottom + 23}" text-anchor="middle" fill="#17241d" font-size="13">${group.count}</text><text x="${num(cx)}" y="${height - margin.bottom + 42}" text-anchor="middle" fill="#526059" font-size="11">n=${entries.length}</text>`);
  });
  svg.push(`<text x="${margin.left + plotWidth / 2}" y="${height - 25}" text-anchor="middle" fill="#17241d" font-size="14">${esc(options.xLabel || 'Motif count in the analyzed region')}</text>`, `<text x="20" y="${margin.top + plotHeight / 2}" transform="rotate(-90 20 ${margin.top + plotHeight / 2})" text-anchor="middle" fill="#17241d" font-size="14">${esc(options.yLabel || 'Expression')}</text></svg>`);
  return svg.join('');
}
