# METAL-OWL: Motif Enrichment Analyzer on the Web (Lite)

<p align="center">
  <img src="./METAL-OWL.png" alt="METAL-OWL logo" width="180">
</p>

An installation-free, species-agnostic browser application for finding enriched exact k-mer motifs in gene-associated regions. It runs entirely on the user's browser and is suitable for static hosting, including Sakura Rental Server.

## Privacy

**Your data never leaves your computer.** Genome FASTA, annotation, target IDs, and results are never uploaded. There is no backend, account system, analytics request, or server-side storage.

## Client-side architecture

The main page remains responsive while a Web Worker parses annotation records, builds a small FAI-like FASTA index, extracts requested regions with `File.slice()`, counts k-mers, and runs statistics. The FASTA index stores only sequence ID, byte offset, sequence length, bases per line, and bytes per line. gzip inputs are streamed through the browser's native decompressor into temporary OPFS browser storage before indexing; they are not fully expanded in RAM. It deliberately does not build a whole-genome k-mer coordinate index or retain a genome-sized sequence string in RAM.

## Region definitions

### TSS-relative analysis

The default region is 500 bp upstream and 0 bp downstream of the TSS. Upstream/downstream are interpreted biologically on both strands. Minus-strand results are reverse-complemented so every sequence is scanned in gene 5′ → 3′ orientation.

### CDS-relative analysis

The app uses outer CDS boundaries (minimum CDS coordinate through maximum CDS coordinate). It supports orientation-aware 5′ and 3′ flanks and optional inclusion of the CDS interval. Genes without CDS annotation are excluded and reported.

Chromosome/scaffold boundaries are clipped rather than treated as errors.

## Target identifier selection

Step 6 first selects the annotation feature type (for example `gene`, `mRNA`, `exon`, or `CDS`), then an identifier attribute available on that feature, such as `ID`, `Name`, `Parent`, `gene_id`, or `transcript_id`. The selected values are resolved to their parent genes before region extraction. This preserves the app's gene-level presence/absence statistics while allowing transcript- or feature-level identifiers as input.

## k-mer analysis and statistics

- k = 5–15 (default 8), using compact 2-bit integer codes
- Optional reverse-complement merging (on by default)
- Presence/absence per gene, not repeat count per gene
- Invalid/ambiguous nucleotide windows are skipped
- Targets are compared with non-target background genes; targets are never included in the background group
- One-sided Fisher exact enrichment test, calculated in log-space
- Benjamini–Hochberg FDR correction over tested k-mers

Results can be filtered, inspected per motif, and exported as CSV, TSV, or analysis metadata JSON.

## Browser requirements

Use a current Chrome, Edge, Firefox, or Safari version with Web Workers, Streams, ES modules, and File APIs. Large genomes depend on available device storage and memory; the UI provides a coarse safety estimate before analysis.

## Local development and build

This project has no runtime dependencies. With Node.js 20+:

```text
npm test
npm run build
```

The build writes a self-contained `dist/` directory. Upload the *contents* of that directory to your Sakura public directory; no Node, PHP, Python, database, or upload endpoint is needed on the server.

## Test dataset

Run `node scripts/create-test-data.mjs` once to create `test-data/synthetic.fa`. Upload it with `test-data/synthetic.gff3` and `test-data/targets.txt`; select TSS-relative, upstream 500 bp, k = 6, and minimum target occurrence 3. `CACGTG` is deliberately placed in all three target promoters and should be enriched.

## Known limitations

- Motif-position histograms, OPFS/IndexedDB caches, and similar-motif/PWM analysis are reserved for future work.
- Workflow guidance is currently limited. The application does not yet explain which settings suit common biological questions, how its gene-set k-mer enrichment scan relates to tools such as HOMER, or how to interpret the resulting statistics. Step 7 identifies enriched exact k-mers using presence/absence per gene, Fisher's exact test, and FDR correction; it is not a general PWM-based de novo motif-discovery workflow.
- Step 9 quantifies the association between a user-specified exact motif or regular-expression pattern and a supplied gene-level expression value. It does not currently discover motifs de novo or screen all candidate motifs automatically for expression associations.
- The default workflow requires users to upload a reference genome and annotation and build local indexes before analysis. A faster, more direct mode based on pre-extracted target and background FASTA sequences, as well as reusable local indexes, is not yet available.
