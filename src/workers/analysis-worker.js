import { canonicalCode, clippedSegments, countMotifOccurrences, countMotifPatternOccurrences, decodeKmer, presentKmers, reverseComplement, reverseComplementCode } from '../lib/sequence.js';
import { benjaminiHochberg, fisherEnrichment, logFactorials, oddsRatio } from '../lib/statistics.js';
import { isGtfFilename, isGzipFilename } from '../lib/files.js';

let state = { cancelled: false, fasta: null, fastaFilename: '', annotation: null, annotationFilename: '', index: new Map(), genes: [], fields: ['id'], temporaryEntries: [], lastTargetGeneIds: new Set() };
const decoder = new TextDecoder();
const post = (type, payload = {}) => self.postMessage({ type, ...payload });
const checkCancel = () => { if (state.cancelled) throw new Error('__cancelled__'); };

async function clearTemporaryFiles() {
  if (!state.temporaryEntries.length || !navigator.storage?.getDirectory) return;
  const root = await navigator.storage.getDirectory();
  await Promise.all(state.temporaryEntries.map(name => root.removeEntry(name).catch(() => {})));
  state.temporaryEntries = [];
}

/** Decompresses gzip directly into origin-private browser storage, never into a genome-sized JS string. */
async function materializeGzip(file, role) {
  if (!isGzipFilename(file.name)) return file;
  if (!('DecompressionStream' in self) || !navigator.storage?.getDirectory) {
    throw new Error('This browser does not support local streaming gzip decompression. Please use a current Chrome, Edge, Firefox, or Safari, or provide an uncompressed file.');
  }
  const root = await navigator.storage.getDirectory();
  const name = `motif-scanner-${role}-${crypto.randomUUID()}`;
  const handle = await root.getFileHandle(name, { create: true });
  const writable = await handle.createWritable(); let consumed = 0;
  const progress = new TransformStream({ transform(chunk, controller) {
    checkCancel(); consumed += chunk.byteLength;
    post('progress', { phase: `Decompressing ${role} locally`, percent: Math.round((consumed / file.size) * 12) });
    controller.enqueue(chunk);
  }});
  try {
    await file.stream().pipeThrough(progress).pipeThrough(new DecompressionStream('gzip')).pipeTo(writable);
    state.temporaryEntries.push(name);
    return await handle.getFile();
  } catch (error) {
    await root.removeEntry(name).catch(() => {});
    throw error;
  }
}

async function buildFastaIndex(file) {
  const index = new Map(), size = file.size, chunkSize = 1024 * 1024;
  let pending = new Uint8Array(0), offset = 0, current = null;
  for (; offset < size; offset += chunkSize) {
    checkCancel();
    const chunk = new Uint8Array(await file.slice(offset, Math.min(size, offset + chunkSize)).arrayBuffer());
    const merged = new Uint8Array(pending.length + chunk.length); merged.set(pending); merged.set(chunk, pending.length);
    const startOffset = offset - pending.length; let lineStart = 0;
    for (let i = 0; i < merged.length; i++) {
      if (merged[i] !== 10) continue;
      const raw = merged.subarray(lineStart, i); const content = raw[raw.length - 1] === 13 ? raw.subarray(0, -1) : raw;
      if (content.length && content[0] === 62) {
        const header = decoder.decode(content.subarray(1)).trim(); const id = header.split(/\s+/)[0];
        current = { id, offset: null, length: 0, basesPerLine: 0, bytesPerLine: 0 };
        if (index.has(id)) throw new Error(`FASTA sequence ID is duplicated: ${id}`);
        index.set(id, current);
      } else if (current && content.length) {
        const bases = content.filter(byte => byte !== 32 && byte !== 9).length;
        if (bases) {
          if (current.offset === null) { current.offset = startOffset + lineStart; current.basesPerLine = bases; current.bytesPerLine = raw.length + 1; }
          current.length += bases;
        }
      }
      lineStart = i + 1;
    }
    pending = merged.slice(lineStart);
    post('progress', { phase: 'Building FASTA index', percent: Math.round((Math.min(size, offset + chunkSize) / size) * 40) });
  }
  if (pending.length) { // valid FASTA normally ends in LF; accept a final sequence line
    const content = pending[pending.length - 1] === 13 ? pending.subarray(0, -1) : pending;
    if (current && content.length && content[0] !== 62) current.length += content.filter(byte => byte !== 32 && byte !== 9).length;
  }
  return index;
}

const yieldToEventLoop = () => new Promise(resolve => setTimeout(resolve, 0));

/**
 * Parses incrementally and deliberately yields after a bounded number of records.
 * This keeps progress/cancel messages responsive even for multi-million-row annotations.
 */
async function lines(file, callback, basePercent = 40, span = 35, phase = 'Parsing annotation') {
  const reader = file.stream().getReader(); const textDecoder = new TextDecoder(); let carry = '', read = 0, recordCount = 0;
  while (true) {
    checkCancel(); const { value, done } = await reader.read(); if (done) break;
    read += value.byteLength; const text = carry + textDecoder.decode(value, { stream: true }); let newline, start = 0;
    while ((newline = text.indexOf('\n', start)) !== -1) {
      const line = text.slice(start, newline).replace(/\r$/, ''); start = newline + 1; callback(line); recordCount++;
      if (recordCount % 5000 === 0) {
        post('progress', { phase: `${phase} (${recordCount.toLocaleString()} records)`, percent: basePercent + Math.round((read / file.size) * span) });
        await yieldToEventLoop(); checkCancel();
      }
    }
    carry = text.slice(start);
    if (carry.length > 4 * 1024 * 1024) throw new Error('Annotation contains a line longer than 4 MB. Please validate or re-export the GFF/GTF file.');
    post('progress', { phase: `${phase} (${recordCount.toLocaleString()} records)`, percent: basePercent + Math.round((read / file.size) * span) });
  }
  carry += textDecoder.decode(); if (carry) { callback(carry.replace(/\r$/, '')); recordCount++; }
}
function attributes(text, gtf) {
  const result = {};
  if (gtf) { for (const m of text.matchAll(/([^\s;]+)\s+"([^"]*)"/g)) result[m[1]] = m[2]; }
  else { for (const pair of text.split(';')) { const [key, ...rest] = pair.split('='); if (key) { const value = rest.join('='); try { result[key] = decodeURIComponent(value); } catch { result[key] = value; } } } }
  return result;
}
async function parseAnnotation(file, sourceName = file.name) {
  const gtf = isGtfFilename(sourceName); const genes = new Map(), transcripts = new Map(), cdsByParent = new Map(); const fields = new Set(['id']), featureCatalog = new Map();
  const addGene = (id, record, attrs) => {
    if (!id) return null;
    let gene = genes.get(id);
    if (!gene) { gene = { id, chr: record.chr, strand: record.strand, start: record.start, end: record.end, fields: { id }, cdsStart: null, cdsEnd: null, transcriptLength: 0 }; genes.set(id, gene); }
    gene.start = Math.min(gene.start, record.start); gene.end = Math.max(gene.end, record.end);
    for (const [key, value] of Object.entries(attrs)) if (value) { gene.fields[key] = value; fields.add(key); }
    return gene;
  };
  await lines(file, line => {
    if (!line || line[0] === '#') return; const p = line.split('\t'); if (p.length < 9) return;
    const record = { chr: p[0], type: p[2].toLowerCase(), label: p[2], start: Number(p[3]), end: Number(p[4]), strand: p[6] === '-' ? '-' : '+' };
    if (!Number.isFinite(record.start) || !Number.isFinite(record.end)) return;
    const attrs = attributes(p[8], gtf); let catalog = featureCatalog.get(record.type);
    if (!catalog) { catalog = { label: record.label, count: 0, fields: new Set() }; featureCatalog.set(record.type, catalog); }
    catalog.count++; for (const key of Object.keys(attrs)) catalog.fields.add(key);
    if (gtf) {
      const geneId = attrs.gene_id || attrs.gene_name; const gene = addGene(geneId, record, attrs); if (!gene) return;
      if (record.type === 'transcript') gene.transcriptLength = Math.max(gene.transcriptLength, record.end - record.start + 1);
      if (record.type === 'cds') { gene.cdsStart = gene.cdsStart === null ? record.start : Math.min(gene.cdsStart, record.start); gene.cdsEnd = gene.cdsEnd === null ? record.end : Math.max(gene.cdsEnd, record.end); }
      return;
    }
    const id = attrs.ID || attrs.Name; const parents = (attrs.Parent || '').split(',').filter(Boolean);
    if (record.type === 'gene') { addGene(id, record, attrs); return; }
    if (record.type === 'mrna' || record.type === 'transcript') {
      const geneId = parents[0] || id; const gene = addGene(geneId, record, {}); transcripts.set(id, geneId); if (gene) gene.transcriptLength = Math.max(gene.transcriptLength, record.end - record.start + 1); return;
    }
    if (record.type === 'cds') for (const parent of parents) {
      const bounds = cdsByParent.get(parent);
      if (bounds) { bounds.start = Math.min(bounds.start, record.start); bounds.end = Math.max(bounds.end, record.end); }
      else cdsByParent.set(parent, { start: record.start, end: record.end, chr: record.chr, strand: record.strand });
    }
  });
  for (const [parent, bounds] of cdsByParent) {
    const geneId = transcripts.get(parent) || parent; let gene = genes.get(geneId);
    if (!gene) gene = addGene(geneId, bounds, { ID: geneId });
    gene.cdsStart = gene.cdsStart === null ? bounds.start : Math.min(gene.cdsStart, bounds.start);
    gene.cdsEnd = gene.cdsEnd === null ? bounds.end : Math.max(gene.cdsEnd, bounds.end);
  }
  return { genes: [...genes.values()], fields: [...fields].sort(), featureCatalog: Object.fromEntries([...featureCatalog].map(([type, details]) => [type, { label: details.label, count: details.count, fields: [...details.fields].sort() }])) };
}

async function extract(indexEntry, start, end) {
  const first = start - 1, last = end - 1;
  const byteStart = indexEntry.offset + Math.floor(first / indexEntry.basesPerLine) * indexEntry.bytesPerLine + (first % indexEntry.basesPerLine);
  const byteEnd = indexEntry.offset + Math.floor(last / indexEntry.basesPerLine) * indexEntry.bytesPerLine + (last % indexEntry.basesPerLine) + 1;
  return decoder.decode(await state.fasta.slice(byteStart, byteEnd).arrayBuffer()).replace(/[^A-Za-z]/g, '').toUpperCase();
}
async function geneSequence(gene, settings) {
  const entry = state.index.get(gene.chr); if (!entry) return { sequence: null, clipped: false, reason: 'missing' };
  const { segments, clipped } = clippedSegments(gene, settings, entry.length); if (!segments) return { sequence: null, clipped, reason: 'cds' };
  const parts = [];
  for (const piece of segments) parts.push(await extract(entry, piece.start, piece.end));
  let sequence = parts.join(''); if (gene.strand === '-') sequence = reverseComplement(sequence);
  return { sequence, clipped };
}
function fieldValue(gene, field) { return gene.fields[field] || (field === 'id' ? gene.id : null); }
function mapGeneIds(ids, field) {
  const lookup = new Map(); for (const gene of state.genes) { const value = fieldValue(gene, field); if (value) lookup.set(value, gene); }
  const matched = [], unmatched = [], byInput = new Map(); for (const id of ids) { const gene = lookup.get(id); if (gene) { matched.push(gene); byInput.set(id, [gene]); } else unmatched.push(id); }
  return { matched: [...new Map(matched.map(g => [g.id, g])).values()], unmatched, byInput };
}
function parseIds(value) { return [...new Set(String(value || '').split(/[\s,]+/).map(x => x.trim()).filter(Boolean))]; }

/** Fisher-Yates sampling without replacement for a faster random background. */
function randomSample(values, count) {
  const sample = [...values];
  const limit = Math.min(count, sample.length);
  for (let i = 0; i < limit; i++) {
    const pick = i + Math.floor(Math.random() * (sample.length - i));
    [sample[i], sample[pick]] = [sample[pick], sample[i]];
  }
  return sample.slice(0, limit);
}

/** Resolves transcript/exon/CDS identifiers back to their annotated parent genes. */
async function mapFeatureIdsToGenes(ids, featureType, field) {
  if (featureType === 'gene') return mapGeneIds(ids, field);
  const genesById = new Map(state.genes.map(gene => [gene.id, gene]));
  // Parentless mRNA-only GFF3 files use the mRNA ID as the parsed internal
  // gene ID. Resolve those IDs before following any feature-parent links.
  const resolved = new Map();
  for (const id of ids) if (genesById.has(id)) resolved.set(id, new Set([id]));
  const wanted = new Set(ids.filter(id => !resolved.has(id)));
  if (!wanted.size) return resolvedFeatureMap(ids, resolved, genesById);
  const transcriptParents = new Map(), candidates = [];
  const gtf = isGtfFilename(state.annotationFilename);
  await lines(state.annotation, line => {
    if (!line || line[0] === '#') return; const p = line.split('\t'); if (p.length < 9) return;
    const type = p[2].toLowerCase(); if (type !== featureType && type !== 'mrna' && type !== 'transcript') return;
    const attrs = attributes(p[8], gtf);
    if (gtf) {
      if (type === featureType && wanted.has(attrs[field])) candidates.push({ input: attrs[field], parents: [attrs.gene_id || attrs.gene_name] });
      return;
    }
    if (type === 'mrna' || type === 'transcript') transcriptParents.set(attrs.ID, (attrs.Parent || '').split(',').filter(Boolean));
    if (type === featureType && wanted.has(attrs[field])) candidates.push({ input: attrs[field], parents: (attrs.Parent || '').split(',').filter(Boolean) });
  }, 5, 7, 'Resolving selected feature IDs');
  for (const candidate of candidates) {
    // Some GFF3 exports contain mRNA/CDS records but no separate `gene`
    // records. In that common form a parentless mRNA ID is already the
    // internal gene ID created during parsing, so resolve it directly.
    const parents = candidate.parents.length ? candidate.parents : (genesById.has(candidate.input) ? [candidate.input] : []);
    for (const parent of parents) {
      const geneIds = transcriptParents.get(parent) || [parent];
      for (const geneId of geneIds) if (genesById.has(geneId)) {
        const set = resolved.get(candidate.input) || new Set(); set.add(geneId); resolved.set(candidate.input, set);
      }
    }
  }
  return resolvedFeatureMap(ids, resolved, genesById);
}

function resolvedFeatureMap(ids, resolved, genesById) {
  const matched = [], unmatched = [];
  for (const id of ids) {
    const geneIds = resolved.get(id);
    if (!geneIds?.size) { unmatched.push(id); continue; }
    for (const geneId of geneIds) matched.push(genesById.get(geneId));
  }
  const byInput = new Map();
  for (const id of ids) {
    const geneIds = resolved.get(id);
    if (geneIds?.size) byInput.set(id, [...geneIds].map(geneId => genesById.get(geneId)));
  }
  return { matched: [...new Map(matched.map(gene => [gene.id, gene])).values()], unmatched, byInput };
}
async function analyze(message) {
  state.cancelled = false; const { settings, targets, customBackground, backgroundMode = 'all', randomBackgroundCount = 5000, geneField, featureType = 'gene' } = message;
  const targetMap = await mapFeatureIdsToGenes(parseIds(targets), featureType, geneField); const targetIds = new Set(targetMap.matched.map(g => g.id));
  const backgroundMap = backgroundMode === 'custom' ? await mapFeatureIdsToGenes(parseIds(customBackground), featureType, geneField) : { matched: state.genes, unmatched: [] };
  const backgroundCandidates = backgroundMap.matched.filter(g => !targetIds.has(g.id));
  const background = backgroundMode === 'random' ? randomSample(backgroundCandidates, Number(randomBackgroundCount)) : backgroundCandidates;
  if (!targetMap.matched.length || !background.length) {
    const targetMessage = `${targetMap.matched.length} target IDs matched out of ${parseIds(targets).length}`;
    const backgroundMessage = `${background.length} non-target background genes remain`;
    throw new Error(`Cannot start enrichment: ${targetMessage}; ${backgroundMessage}. Select the correct annotation feature/ID attribute and use a background with genes outside the target list.`);
  }
  const targetCounts = new Map(), backgroundCounts = new Map(); let clipped = 0, noCds = 0, missingSeq = 0;
  const process = async (genes, counts, label, start, end) => {
    let valid = 0;
    for (let i = 0; i < genes.length; i++) {
      checkCancel(); const result = await geneSequence(genes[i], settings);
      if (!result.sequence) { if (result.reason === 'cds') noCds++; else missingSeq++; continue; }
      if (result.clipped) clipped++; valid++; presentKmers(result.sequence, settings.k, settings.mergeRc, code => counts.set(code, (counts.get(code) || 0) + 1));
      if (i % 10 === 0 || i === genes.length - 1) post('progress', { phase: `Scanning ${label} gene regions`, percent: start + Math.round(((i + 1) / genes.length) * (end - start)) });
    }
    return valid;
  };
  state.lastTargetGeneIds = targetIds; const targetTotal = await process(targetMap.matched, targetCounts, 'target', 15, 60);
  const backgroundTotal = await process(background, backgroundCounts, 'background', 60, 88);
  post('progress', { phase: 'Testing motif enrichment', percent: 91 }); const logs = logFactorials(targetTotal + backgroundTotal); const rows = [];
  for (const [code, a] of targetCounts) {
    if (a < settings.minimum) continue; const c = backgroundCounts.get(code) || 0, b = targetTotal - a, d = backgroundTotal - c;
    const targetFrequency = targetTotal ? a / targetTotal : 0, backgroundFrequency = backgroundTotal ? c / backgroundTotal : 0;
    rows.push({ code, motif: decodeKmer(code, settings.k), rc: decodeKmer(reverseComplementCode(code, settings.k), settings.k), targetCount: a, targetTotal, backgroundCount: c, backgroundTotal, targetFrequency, backgroundFrequency, fold: backgroundFrequency === 0 ? Infinity : targetFrequency / backgroundFrequency, oddsRatio: oddsRatio(a, b, c, d), pValue: fisherEnrichment(a, b, c, d, logs) });
  }
  const results = benjaminiHochberg(rows).sort((a, b) => a.fdr - b.fdr || b.fold - a.fold);
  post('progress', { phase: 'Complete', percent: 100 });
  post('analysisComplete', { results, summary: { targetsEntered: parseIds(targets).length, targetsMatched: targetMap.matched.length, targetTotal, backgroundTotal, backgroundMode, backgroundCandidates: backgroundCandidates.length, randomBackgroundRequested: backgroundMode === 'random' ? Number(randomBackgroundCount) : null, unmatched: targetMap.unmatched, customUnmatched: backgroundMap.unmatched, clipped, noCds, missingSeq }, metadata: { genomeFilename: state.fastaFilename, annotationFilename: message.annotationName, ...settings, featureType, geneField, backgroundMode, randomBackgroundRequested: backgroundMode === 'random' ? Number(randomBackgroundCount) : null, analysisMode: 'presence/absence per gene', targetGeneCount: targetTotal, backgroundGeneCount: backgroundTotal, analysisDate: new Date().toISOString(), applicationVersion: '1.0.0' } });
}
async function motifDetail(message) {
  const code = message.code, genes = state.genes.filter(gene => state.lastTargetGeneIds.has(gene.id)), contained = [];
  for (let i = 0; i < genes.length; i++) { const result = await geneSequence(genes[i], message.settings); if (!result.sequence) continue; let found = false; presentKmers(result.sequence, message.settings.k, message.settings.mergeRc, value => { if (value === code) found = true; }); if (found) contained.push(fieldValue(genes[i], message.geneField) || genes[i].id); }
  post('motifDetail', { code, genes: contained });
}

/** Exact motif copy number per expression-associated gene; enrichment remains separate above. */
async function expressionPlot(message) {
  state.cancelled = false;
  const { expressionRows, geneField, featureType = 'gene', motif, motifIsRegex = false, countOverlaps = true, settings } = message;
  const uniqueIds = [...new Set(expressionRows.map(row => row.id))];
  post('progress', { phase: 'Resolving expression identifiers', percent: 3 });
  const mapped = await mapFeatureIdsToGenes(uniqueIds, featureType, geneField);
  const dataset = [], seenGenes = new Set(); let clipped = 0, noCds = 0, missingSeq = 0, matchedRows = 0;
  for (let i = 0; i < expressionRows.length; i++) {
    checkCancel();
    const row = expressionRows[i], genes = mapped.byInput.get(row.id);
    if (!genes?.length) continue;
    matchedRows++;
    for (const gene of genes) {
      // A gene-level table should have one point per annotation gene. Keep the
      // first row if an input table contains duplicate/alias identifiers.
      if (seenGenes.has(gene.id)) continue;
      seenGenes.add(gene.id);
      const result = await geneSequence(gene, settings);
      if (!result.sequence) { if (result.reason === 'cds') noCds++; else missingSeq++; continue; }
      if (result.clipped) clipped++;
      const motifCount = motifIsRegex ? countMotifPatternOccurrences(result.sequence, motif, countOverlaps) : countMotifOccurrences(result.sequence, motif, settings.mergeRc, countOverlaps);
      dataset.push({ geneId: gene.id, sourceId: row.id, motifCount, expressionValue: row.value });
    }
    if (i % 10 === 0 || i === expressionRows.length - 1) post('progress', { phase: 'Counting motif occurrences in analyzed regions', percent: 12 + Math.round(((i + 1) / expressionRows.length) * 86) });
  }
  post('expressionPlotComplete', { dataset, unmatchedIds: mapped.unmatched, summary: { rowsLoaded: expressionRows.length, matchedRows, unmatched: mapped.unmatched.length, plotted: dataset.length, clipped, noCds, missingSeq } });
}
self.onmessage = async ({ data }) => {
  try {
    if (data.type === 'cancel') { state.cancelled = true; return; }
    if (data.type === 'prepare') { state.cancelled = false; await clearTemporaryFiles(); state.fastaFilename = data.fasta.name; state.annotationFilename = data.annotation.name; state.fasta = await materializeGzip(data.fasta, 'FASTA'); state.annotation = await materializeGzip(data.annotation, 'annotation'); state.index = await buildFastaIndex(state.fasta); const parsed = await parseAnnotation(state.annotation, state.annotationFilename); state.genes = parsed.genes; state.fields = parsed.fields; state.lastTargetGeneIds = new Set(); const unmatched = [...new Set(state.genes.filter(g => !state.index.has(g.chr)).map(g => g.chr))]; const totalGenome = [...state.index.values()].reduce((sum, entry) => sum + entry.length, 0); post('prepared', { sequenceCount: state.index.size, genomeBytes: state.fasta.size, genomeBases: totalGenome, geneCount: state.genes.length, fields: state.fields, featureCatalog: parsed.featureCatalog, unmatchedSequenceIds: unmatched, compressed: isGzipFilename(data.fasta.name) || isGzipFilename(data.annotation.name) }); }
    if (data.type === 'analyze') await analyze(data);
    if (data.type === 'detail') await motifDetail(data);
    if (data.type === 'expressionPlot') await expressionPlot(data);
  } catch (error) { if (error.message === '__cancelled__') post('cancelled'); else post('error', { message: error.message || String(error) }); }
};
