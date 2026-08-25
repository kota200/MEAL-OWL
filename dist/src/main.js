import { numericValue, parseDelimited, groupByMotifCount } from './lib/expression.js';
import { renderViolinSvg } from './lib/violin.js';

const $ = id => document.getElementById(id);
let worker, prepared = false, results = [], metadata = null, lastSummary = null, activeTask = null, featureCatalog = {}, expressionTable = null, expressionData = [], expressionUnmatched = [];
const ui = { fasta: $('fasta-file'), annotation: $('annotation-file'), prepare: $('prepare'), prepareCancel: $('prepare-cancel'), prepareProgress: $('prepare-progress'), prepareProgressBar: $('prepare-progress-bar'), prepareProgressText: $('prepare-progress-text'), run: $('run'), analysisCancel: $('analysis-cancel'), analysisProgress: $('analysis-progress'), analysisProgressBar: $('analysis-progress-bar'), analysisProgressText: $('analysis-progress-text'), estimate: $('estimate'), targetStatus: $('target-status'), runStatus: $('run-status'), resultBody: $('results-body'), detail: $('detail'), expressionFile: $('expression-file'), expressionFileStatus: $('expression-file-status'), expressionStatus: $('expression-status'), expressionRun: $('expression-run'), expressionCancel: $('expression-cancel'), expressionProgress: $('expression-progress'), expressionProgressBar: $('expression-progress-bar'), expressionProgressText: $('expression-progress-text'), expressionResult: $('expression-result'), expressionPlot: $('expression-plot'), expressionSummary: $('expression-summary-body'), expressionDataBody: $('expression-data-body') };
const uploadExamples = {
  'target-list': { filename: 'example-target-genes.txt', type: 'text/plain;charset=utf-8', body: ['AT1G01010', 'AT1G01020', 'AT1G01030', 'AT1G01040', ''].join(String.fromCharCode(10)) },
  'expression-table': { filename: 'example-expression-table.csv', type: 'text/csv;charset=utf-8', body: ['gene_id,TPM,log2FoldChange', 'AT1G01010,52.1,3.25', 'AT1G01020,37.4,2.10', 'AT1G01030,24.8,1.45', 'AT1G01040,8.4,-0.62', ''].join(String.fromCharCode(10)) }
};

function settings() { return { mode: document.querySelector('input[name=region]:checked').value, upstream: number('upstream'), downstream: number('downstream'), flank5: number('flank5'), flank3: number('flank3'), includeCds: $('include-cds').checked, k: number('k'), mergeRc: $('merge-rc').checked, minimum: number('minimum'), fdrThreshold: number('fdr') }; }
function number(id) { return Number($(id).value); }
function ids(text) { return [...new Set(String(text || '').split(/[\s,]+/).map(x => x.trim()).filter(Boolean))]; }
function format(value, digits = 3) { return value === Infinity ? '∞' : Number.isFinite(value) ? value.toExponential && (value < 0.001 && value !== 0) ? value.toExponential(2) : value.toFixed(digits) : '—'; }
function percent(value) { return `${(value * 100).toFixed(1)}%`; }
function setProgress(phase, percent, task = activeTask) {
  const analysis = task === 'analysis', expression = task === 'expression'; const bar = expression ? ui.expressionProgressBar : analysis ? ui.analysisProgressBar : ui.prepareProgressBar; const text = expression ? ui.expressionProgressText : analysis ? ui.analysisProgressText : ui.prepareProgressText;
  if (analysis) ui.analysisProgress.classList.remove('hidden'); if (expression) ui.expressionProgress.classList.remove('hidden');
  bar.value = percent; text.textContent = `${phase}… ${percent}%`;
}
function resetWorker() { if (worker) worker.terminate(); worker = new Worker(new URL('./workers/analysis-worker.js', import.meta.url), { type: 'module' }); worker.onmessage = receive; }

function receive({ data }) {
  if (data.type === 'progress') setProgress(data.phase, data.percent);
  if (data.type === 'error') { const target = activeTask === 'expression' ? ui.expressionStatus : ui.runStatus; target.textContent = `Error: ${data.message}`; setProgress(`Error: ${data.message}`, 0); ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = true; ui.expressionCancel.disabled = true; ui.prepare.disabled = false; ui.run.disabled = !prepared; ui.expressionRun.disabled = !prepared || !expressionTable; activeTask = null; }
  if (data.type === 'cancelled') { const target = activeTask === 'expression' ? ui.expressionStatus : ui.runStatus; target.textContent = 'Analysis cancelled.'; ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = true; ui.expressionCancel.disabled = true; ui.prepare.disabled = false; ui.run.disabled = !prepared; ui.expressionRun.disabled = !prepared || !expressionTable; activeTask = null; }
  if (data.type === 'prepared') {
    prepared = true; ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = true; ui.prepare.disabled = false; ui.run.disabled = false;
    $('fasta-status').textContent = `${data.sequenceCount} FASTA sequences indexed locally (${prettyBytes(data.genomeBytes)}).`;
    $('annotation-status').textContent = `${data.geneCount.toLocaleString()} gene records parsed locally.`;
    featureCatalog = data.featureCatalog; const featureSelect = $('feature-type'); featureSelect.innerHTML = Object.entries(featureCatalog).map(([type, details]) => `<option value="${escapeHtml(type)}">${escapeHtml(details.label || type)} (${details.count.toLocaleString()})</option>`).join(''); featureSelect.value = featureCatalog.gene ? 'gene' : featureSelect.value; featureSelect.disabled = false; populateIdFields(); populateExpressionAnnotationControls();
    const estimated = data.geneCount * estimateLength(); const risk = estimated > 250_000_000 ? 'Higher: reduce region size or use a smaller background list.' : estimated > 75_000_000 ? 'Moderate' : 'Low';
    ui.estimate.className = `summary${risk.startsWith('Higher') ? ' warn' : ''}`; ui.estimate.textContent = `Genome size: ${prettyBytes(data.genomeBytes)} · Annotated genes: ${data.geneCount.toLocaleString()} · Estimated analyzed sequence: ${prettyBases(estimated)} · Memory risk: ${risk}.`;
    const unmatched = data.unmatchedSequenceIds.length; if (unmatched) $('annotation-status').textContent += ` Warning: ${unmatched} annotation sequence IDs could not be matched to the FASTA.`;
    updateTargetStatus(); setProgress('Indexes ready', 100, 'prepare'); activeTask = null;
  }
  if (data.type === 'analysisComplete') { results = data.results; metadata = data.metadata; lastSummary = data.summary; setProgress('Complete', 100, 'analysis'); activeTask = null; ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = true; ui.run.disabled = false; ui.prepare.disabled = false; ui.runStatus.textContent = summaryText(data.summary, data.results.length); renderResults(); }
  if (data.type === 'motifDetail') showDetail(data);
  if (data.type === 'expressionPlotComplete') completeExpressionPlot(data);
}
function prettyBytes(bytes) { return bytes < 1e6 ? `${(bytes / 1e3).toFixed(1)} KB` : `${(bytes / 1e6).toFixed(2)} MB`; }
function prettyBases(value) { return value >= 1e6 ? `${(value / 1e6).toFixed(1)} Mb` : `${Math.round(value / 1e3)} kb`; }
function estimateLength() { const s = settings(); return s.mode === 'tss' ? s.upstream + s.downstream : s.flank5 + s.flank3 + (s.includeCds ? 2000 : 0); }
function summaryText(s, motifs) { const backgroundNote = s.backgroundMode === 'random' ? ` Randomly sampled ${s.backgroundTotal.toLocaleString()} of ${s.backgroundCandidates.toLocaleString()} eligible non-target genes (requested ${s.randomBackgroundRequested.toLocaleString()}).` : ''; return `${s.targetsEntered} target IDs entered; ${s.targetsMatched} matched. Analyzed ${s.targetTotal} target and ${s.backgroundTotal} non-target background genes; ${motifs.toLocaleString()} tested motifs.${backgroundNote} ${s.clipped} regions clipped at sequence boundaries.${s.noCds ? ` ${s.noCds} genes were excluded because CDS annotations were unavailable.` : ''}${s.missingSeq ? ` ${s.missingSeq} genes were excluded because their FASTA sequence ID was unavailable.` : ''}`; }
function updateTargetStatus() { if (!prepared) return; const count = ids($('targets').value).length; const feature = $('feature-type').value; const field = $('gene-field').value; ui.targetStatus.textContent = count ? `${count} IDs entered. ${feature}.${field} values will be resolved to parent genes when analysis runs.` : 'Paste target IDs or upload a text list.'; }
function populateIdFields() { const feature = $('feature-type').value; const fields = featureCatalog[feature]?.fields || []; const select = $('gene-field'); select.innerHTML = fields.map(field => `<option value="${escapeHtml(field)}">${escapeHtml(field)}</option>`).join(''); select.disabled = !fields.length; updateTargetStatus(); }
function populateExpressionAnnotationControls() {
  const select = $('expression-feature-type');
  select.innerHTML = Object.entries(featureCatalog).map(([type, details]) => `<option value="${escapeHtml(type)}">${escapeHtml(details.label || type)} (${details.count.toLocaleString()})</option>`).join('');
  select.value = $('feature-type').value || (featureCatalog.gene ? 'gene' : select.value); select.disabled = !prepared;
  populateExpressionIdFields();
}
function populateExpressionIdFields() {
  const fields = featureCatalog[$('expression-feature-type').value]?.fields || [], select = $('expression-gene-field');
  select.innerHTML = fields.map(field => `<option value="${escapeHtml(field)}">${escapeHtml(field)}</option>`).join('');
  const preferred = $('gene-field').value;
  if ([...select.options].some(option => option.value === preferred)) select.value = preferred;
  select.disabled = !fields.length;
}
function populateExpressionColumns() {
  if (!expressionTable) return;
  const options = expressionTable.columns.map(column => `<option value="${escapeHtml(column)}">${escapeHtml(column)}</option>`).join('');
  $('expression-id-column').innerHTML = options; $('expression-value-column').innerHTML = options;
  const id = expressionTable.columns.find(column => /^(gene_?)?id$/i.test(column)) || expressionTable.columns.find(column => /gene/i.test(column)) || expressionTable.columns[0];
  const value = expressionTable.columns.find(column => /log2|fold|tpm|fpkm|expression|normalized/i.test(column)) || expressionTable.columns[1] || expressionTable.columns[0];
  $('expression-id-column').value = id; $('expression-value-column').value = value; $('expression-y-label').value = value;
  for (const id of ['expression-id-column', 'expression-value-column', 'expression-transform', 'expression-y-label', 'expression-motif', 'expression-motif-label', 'expression-merge-rc', 'expression-count-overlaps']) $(id).disabled = false;
  ui.expressionRun.disabled = !prepared;
}
function escapeHtml(value) { return String(value).replace(/[&<>'"]/g, char => ({ '&':'&amp;','<':'&lt;','>':'&gt;',"'":'&#39;','"':'&quot;' })[char]); }
function motifSearchRegex() {
  const input = $('filter-query'), query = input.value.trim();
  if (!query) { input.setCustomValidity(''); return null; }
  try { const regex = new RegExp(query, 'i'); input.setCustomValidity(''); return regex; }
  catch { input.setCustomValidity('Invalid regular expression.'); return false; }
}
function filtered() { const fdr = number('filter-fdr'), fold = number('filter-fold'), min = number('filter-min'), regex = motifSearchRegex(); return results.filter(row => row.fdr <= fdr && row.fold >= fold && row.targetCount >= min && (regex === null || (regex && (regex.test(row.motif) || regex.test(row.rc))))); }
function renderResults() { const rows = filtered(); ui.resultBody.innerHTML = rows.length ? rows.map(row => `<tr data-code="${row.code}"><td>${row.motif}</td><td>${row.rc}</td><td>${row.targetCount} / ${row.targetTotal}</td><td>${percent(row.targetFrequency)}</td><td>${row.backgroundCount} / ${row.backgroundTotal}</td><td>${percent(row.backgroundFrequency)}</td><td>${format(row.fold)}</td><td>${format(row.oddsRatio)}</td><td>${format(row.pValue)}</td><td>${format(row.fdr)}</td></tr>`).join('') : '<tr><td colspan="10">No motifs meet the current filters.</td></tr>'; }
function showDetail(data) { const row = results.find(item => item.code === data.code); if (!row) return; ui.detail.classList.remove('hidden'); ui.detail.innerHTML = `<strong>Motif: ${row.motif}</strong> (reverse complement: ${row.rc})<br />Target: ${row.targetCount} / ${row.targetTotal} (${percent(row.targetFrequency)}) · Background: ${row.backgroundCount} / ${row.backgroundTotal} (${percent(row.backgroundFrequency)})<br />Fold enrichment: ${format(row.fold)} · Odds ratio: ${format(row.oddsRatio)} · P-value: ${format(row.pValue)} · FDR: ${format(row.fdr)}<br /><button id="use-expression-motif" data-motif="${row.motif}">Use this motif for expression plot</button><br /><strong>Target genes containing this motif (${data.genes.length})</strong><ul>${data.genes.map(gene => `<li>${escapeHtml(gene)}</li>`).join('') || '<li>None</li>'}</ul>`; }
function download(name, type, body) { const link = Object.assign(document.createElement('a'), { href: URL.createObjectURL(new Blob([body], { type })), download: name }); link.click(); setTimeout(() => URL.revokeObjectURL(link.href), 0); }
function csvCell(value) { return `"${String(value ?? '').replaceAll('"', '""')}"`; }
function expressionSettings() { return { ...settings(), mergeRc: $('expression-merge-rc').checked }; }
function expressionXLabel() { const motif = $('expression-motif-label').value.trim() || $('expression-motif').value.trim(); const region = expressionSettings().mode === 'tss' ? 'promoter' : 'analyzed region'; return `${motif} count in the ${region}`; }
function renderExpressionPlot() {
  if (!expressionData.length) return;
  const groups = groupByMotifCount(expressionData), svg = renderViolinSvg(groups, { showPoints: $('plot-points').checked, showViolin: $('plot-violin').checked, showMedians: $('plot-medians').checked, summaryStatistic: $('plot-summary-statistic').value, xLabel: expressionXLabel(), yLabel: $('expression-y-label').value.trim() || 'Expression' });
  ui.expressionPlot.innerHTML = svg;
  ui.expressionSummary.innerHTML = groups.map(group => `<tr><td>${group.count}</td><td>${group.values.length.toLocaleString()}</td><td>${format(group.mean)}</td><td>${format(group.median)}</td></tr>`).join('');
  const motif = $('expression-motif').value.trim();
  ui.expressionDataBody.innerHTML = expressionData.map(row => `<tr><td>${escapeHtml(row.geneId)}</td><td>${escapeHtml(motif)}</td><td>${row.motifCount}</td><td>${format(row.expressionValue)}</td></tr>`).join('');
}
function completeExpressionPlot(data) {
  expressionData = data.dataset; expressionUnmatched = data.unmatchedIds; activeTask = null; ui.expressionCancel.disabled = true; ui.expressionRun.disabled = !prepared || !expressionTable; ui.prepare.disabled = false; ui.run.disabled = !prepared; setProgress('Complete', 100, 'expression');
  $('expression-unmatched-download').classList.toggle('hidden', !expressionUnmatched.length);
  const s = data.summary; ui.expressionStatus.textContent = `${s.rowsLoaded.toLocaleString()} valid expression rows loaded. ${s.matchedRows.toLocaleString()} IDs matched the annotation. ${s.plotted.toLocaleString()} genes had valid analyzed regions and numeric expression values. ${s.missingSeq + s.noCds} genes were excluded because their genomic region could not be extracted. ${s.unmatched.toLocaleString()} IDs were unmatched.${s.clipped ? ` ${s.clipped} plotted regions were clipped at sequence boundaries.` : ''}`;
  ui.expressionResult.classList.remove('hidden'); renderExpressionPlot();
}
function exportExpressionCsv() { return [['gene_id', 'motif', 'motif_count', 'expression_value'], ...expressionData.map(row => [row.geneId, $('expression-motif').value.trim(), row.motifCount, row.expressionValue])].map(row => row.map(csvCell).join(',')).join('\n'); }
function downloadExpressionPng() {
  const svg = ui.expressionPlot.querySelector('svg'); if (!svg) return;
  const source = new Blob([new XMLSerializer().serializeToString(svg)], { type: 'image/svg+xml;charset=utf-8' }), url = URL.createObjectURL(source), image = new Image();
  image.onload = () => { const canvas = document.createElement('canvas'), scale = 3, box = svg.viewBox.baseVal; canvas.width = box.width * scale; canvas.height = box.height * scale; const context = canvas.getContext('2d'); context.fillStyle = '#fff'; context.fillRect(0, 0, canvas.width, canvas.height); context.drawImage(image, 0, 0, canvas.width, canvas.height); URL.revokeObjectURL(url); canvas.toBlob(blob => { if (blob) download('expression-motif-copy-number.png', 'image/png', blob); }, 'image/png'); };
  image.src = url;
}
function exportRows(separator) { const columns = ['k-mer','reverse complement','target motif+ count','target total','target %','background motif+ count','background total','background %','fold enrichment','odds ratio','P-value','FDR']; const values = filtered().map(row => [row.motif,row.rc,row.targetCount,row.targetTotal,row.targetFrequency,row.backgroundCount,row.backgroundTotal,row.backgroundFrequency,row.fold,row.oddsRatio,row.pValue,row.fdr]); return [columns, ...values].map(row => row.map(value => `"${String(value).replaceAll('"','""')}"`).join(separator)).join('\n'); }

document.querySelectorAll('input[name=region]').forEach(input => input.addEventListener('change', () => { $('tss-settings').classList.toggle('hidden', input.value !== 'tss' || !input.checked); $('cds-settings').classList.toggle('hidden', input.value !== 'cds' || !input.checked); }));
$('target-file').addEventListener('change', async event => { const file = event.target.files[0]; if (file) { $('targets').value = await file.text(); updateTargetStatus(); } });
$('targets').addEventListener('input', updateTargetStatus);
$('feature-type').addEventListener('change', populateIdFields);
$('gene-field').addEventListener('change', updateTargetStatus);
$('background-list').addEventListener('input', () => {});
document.querySelectorAll('input[name=background]').forEach(input => input.addEventListener('change', () => { const mode = document.querySelector('input[name=background]:checked').value; $('background-list').disabled = mode !== 'custom'; $('background-random-count').disabled = mode !== 'random'; }));
ui.prepare.addEventListener('click', () => { const fasta = ui.fasta.files[0], annotation = ui.annotation.files[0]; if (!fasta || !annotation) { ui.runStatus.textContent = 'Choose both a FASTA and annotation file first.'; return; } resetWorker(); prepared = false; activeTask = 'prepare'; ui.run.disabled = true; ui.expressionRun.disabled = true; ui.prepare.disabled = true; ui.prepareCancel.disabled = false; ui.analysisCancel.disabled = true; setProgress('Starting local index preparation', 0); worker.postMessage({ type: 'prepare', fasta, annotation }); });
function cancelActiveTask() { const cancelledTask = activeTask; if (!cancelledTask) return; if (cancelledTask === 'expression') { worker?.postMessage({ type: 'cancel' }); ui.expressionCancel.disabled = true; ui.expressionStatus.textContent = 'Cancelling expression plot…'; return; } if (worker) { worker.terminate(); resetWorker(); } activeTask = null; prepared = false; ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = true; ui.prepare.disabled = false; ui.run.disabled = true; ui.expressionRun.disabled = true; if (cancelledTask === 'analysis') { setProgress('Analysis cancelled', 0, 'analysis'); ui.runStatus.textContent = 'Analysis cancelled. Build indexes again before running another analysis.'; } else { setProgress('Index preparation cancelled', 0, 'prepare'); ui.runStatus.textContent = 'Index preparation cancelled.'; } }
ui.prepareCancel.addEventListener('click', cancelActiveTask);
ui.analysisCancel.addEventListener('click', cancelActiveTask);
ui.run.addEventListener('click', () => { const config = settings(), backgroundMode = document.querySelector('input[name=background]:checked').value, randomBackgroundCount = number('background-random-count'); if (config.k < 5 || config.k > 15) { ui.runStatus.textContent = 'k-mer length must be between 5 and 15.'; return; } if (!ids($('targets').value).length) { ui.runStatus.textContent = 'Enter at least one target gene ID.'; return; } if (backgroundMode === 'random' && (!Number.isInteger(randomBackgroundCount) || randomBackgroundCount < 1)) { ui.runStatus.textContent = 'Random background size must be a positive whole number.'; return; } activeTask = 'analysis'; ui.run.disabled = true; ui.prepare.disabled = true; ui.prepareCancel.disabled = true; ui.analysisCancel.disabled = false; ui.detail.classList.add('hidden'); setProgress('Starting browser-only analysis', 0); worker.postMessage({ type: 'analyze', settings: config, targets: $('targets').value, customBackground: backgroundMode === 'custom' ? $('background-list').value : '', backgroundMode, randomBackgroundCount, featureType: $('feature-type').value, geneField: $('gene-field').value, annotationName: ui.annotation.files[0]?.name || '' }); });
ui.resultBody.addEventListener('click', event => { const tr = event.target.closest('tr[data-code]'); if (tr && worker && metadata) worker.postMessage({ type: 'detail', code: Number(tr.dataset.code), targets: $('targets').value, geneField: metadata.geneField, settings: metadata }); });
document.querySelectorAll('.filters input').forEach(input => input.addEventListener('input', renderResults));
document.querySelectorAll('[data-export]').forEach(button => button.addEventListener('click', () => { if (!results.length) return; const kind = button.dataset.export; if (kind === 'json') download('analysis-metadata.json', 'application/json', JSON.stringify({ ...metadata, summary: lastSummary }, null, 2)); else download(`motif-results.${kind}`, 'text/plain', exportRows(kind === 'csv' ? ',' : '\t')); }));
document.querySelectorAll('[data-example-toggle]').forEach(button => button.addEventListener('click', () => { const preview = $(button.dataset.exampleToggle), hidden = preview.classList.toggle('hidden'); button.textContent = hidden ? 'Show example' : 'Hide example'; button.setAttribute('aria-expanded', String(!hidden)); }));
document.querySelectorAll('[data-example-download]').forEach(button => button.addEventListener('click', () => { const example = uploadExamples[button.dataset.exampleDownload]; if (example) download(example.filename, example.type, example.body); }));
$('expression-feature-type').addEventListener('change', populateExpressionIdFields);
$('expression-value-column').addEventListener('change', () => { $('expression-y-label').value = $('expression-value-column').value; });
ui.expressionFile.addEventListener('change', async event => {
  const file = event.target.files[0]; if (!file) return;
  try { expressionTable = parseDelimited(await file.text()); if (!expressionTable.columns.length || !expressionTable.rows.length) throw new Error('The table needs a header row and at least one data row.'); populateExpressionColumns(); ui.expressionFileStatus.textContent = `${file.name}: ${expressionTable.rows.length.toLocaleString()} rows. Detected ${expressionTable.delimiter === '\t' ? 'tab' : 'comma'} delimiter. Columns: ${expressionTable.columns.join(', ')}.`; ui.expressionStatus.textContent = 'Choose columns and generate the plot. Only numeric expression values are used.'; }
  catch (error) { expressionTable = null; ui.expressionRun.disabled = true; ui.expressionFileStatus.textContent = `Could not read table: ${error.message}`; }
});
ui.expressionRun.addEventListener('click', () => {
  if (!prepared || !expressionTable) { ui.expressionStatus.textContent = 'Build indexes and load an expression table first.'; return; }
  const motif = $('expression-motif').value.trim(); const motifIsRegex = !/^[ACGT]{5,15}$/i.test(motif);
  if (!motif) { ui.expressionStatus.textContent = 'Enter an A/C/G/T motif (5–15 bp) or a regular-expression motif pattern.'; return; }
  if (motifIsRegex) {
    try { const check = new RegExp(motif, 'i'); if (check.test('')) throw new Error('empty'); }
    catch { ui.expressionStatus.textContent = 'Motif regular expression is invalid or can match an empty sequence.'; return; }
  }
  const idColumn = $('expression-id-column').value, valueColumn = $('expression-value-column').value, transform = $('expression-transform').value; let invalid = 0, missingId = 0;
  const rows = [];
  for (const row of expressionTable.rows) { const id = String(row[idColumn] ?? '').trim(), value = numericValue(row[valueColumn], transform); if (!id) { missingId++; continue; } if (value === null) { invalid++; continue; } rows.push({ id, value }); }
  if (!rows.length) { ui.expressionStatus.textContent = 'No rows have both a gene ID and a valid numeric expression value.'; return; }
  const transformWarning = transform !== 'none' && invalid ? ` ${invalid.toLocaleString()} values were excluded (missing, non-numeric, or below -1 for the selected transformation).` : invalid ? ` ${invalid.toLocaleString()} values were excluded because expression was missing or non-numeric.` : '';
  const regexWarning = motifIsRegex && $('expression-merge-rc').checked ? ' Reverse-complement merging is not applied to regular-expression motifs.' : '';
  ui.expressionStatus.textContent = `${expressionTable.rows.length.toLocaleString()} table rows read; ${rows.length.toLocaleString()} valid values will be analyzed.${transformWarning}${missingId ? ` ${missingId.toLocaleString()} rows had no gene ID.` : ''}${regexWarning}`;
  activeTask = 'expression'; ui.expressionRun.disabled = true; ui.expressionCancel.disabled = false; ui.prepare.disabled = true; ui.run.disabled = true; setProgress('Starting local expression × motif analysis', 0, 'expression');
  worker.postMessage({ type: 'expressionPlot', motif, motifIsRegex, countOverlaps: $('expression-count-overlaps').checked, expressionRows: rows, featureType: $('expression-feature-type').value, geneField: $('expression-gene-field').value, settings: expressionSettings() });
});
ui.expressionCancel.addEventListener('click', cancelActiveTask);
ui.detail.addEventListener('click', event => { if (event.target.id !== 'use-expression-motif') return; $('expression-motif').value = event.target.dataset.motif; $('expression-merge-rc').checked = metadata?.mergeRc ?? settings().mergeRc; $('expression-step').scrollIntoView({ behavior: 'smooth', block: 'start' }); });
for (const id of ['plot-points', 'plot-violin', 'plot-medians', 'plot-summary-statistic']) $(id).addEventListener('change', renderExpressionPlot);
$('expression-unmatched-download').addEventListener('click', () => download('unmatched-expression-ids.txt', 'text/plain', expressionUnmatched.join('\n')));
$('expression-svg').addEventListener('click', () => { const svg = ui.expressionPlot.querySelector('svg'); if (svg) download('expression-motif-copy-number.svg', 'image/svg+xml;charset=utf-8', new XMLSerializer().serializeToString(svg)); });
$('expression-png').addEventListener('click', downloadExpressionPng);
$('expression-csv').addEventListener('click', () => { if (expressionData.length) download('expression-motif-copy-number.csv', 'text/csv;charset=utf-8', exportExpressionCsv()); });
$('expression-plot-wrap').addEventListener('mousemove', event => {
  const target = event.target.closest('.expression-point, .expression-summary-bar'), tooltip = $('expression-tooltip');
  if (!target) { tooltip.classList.add('hidden'); return; }
  tooltip.classList.remove('hidden');
  tooltip.innerHTML = target.classList.contains('expression-summary-bar')
    ? `Motif count: ${target.dataset.count}<br />Genes: ${Number(target.dataset.genes).toLocaleString()}<br />${target.dataset.statistic === 'median' ? 'Median' : 'Mean'}: ${target.dataset.value}`
    : `Gene: ${escapeHtml(target.dataset.gene)}<br />Motif count: ${target.dataset.count}<br />Expression: ${target.dataset.value}`;
  const rect = event.currentTarget.getBoundingClientRect();
  tooltip.style.left = `${event.clientX - rect.left + event.currentTarget.scrollLeft + 12}px`;
  tooltip.style.top = `${event.clientY - rect.top + event.currentTarget.scrollTop + 12}px`;
});
$('expression-plot-wrap').addEventListener('mouseleave', () => $('expression-tooltip').classList.add('hidden'));
resetWorker();
