# Synthetic validation dataset

Generate the test inputs once with `node scripts/create-test-data.mjs`; it creates a 20 kb genome, `synthetic.fa.gz`, and `synthetic.gff3.gz`. The genome contains `CACGTG` in the 500 bp promoter (in gene orientation) of GeneA, GeneB, and GeneC, and not the 12 background genes. Upload either plain or gzip FASTA/annotation pair with `targets.txt`, choose k = 6, and run analysis. `CACGTG` (or its canonical form) is expected among the FDR-filtered enriched results.
