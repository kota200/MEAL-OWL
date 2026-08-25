import { readFile, writeFile } from 'node:fs/promises';
import { gzipSync } from 'node:zlib';

const bases = Array(20000).fill('A');
// Promoters of GeneA/B are 501-1000 and 1501-2000. GeneC is minus strand: 3101-3600.
for (const position of [700, 1700, 3300]) bases.splice(position - 1, 6, ...'CACGTG');
const lines = []; for (let i = 0; i < bases.length; i += 80) lines.push(bases.slice(i, i + 80).join(''));
const fasta = `>chrTest synthetic 20kb genome\n${lines.join('\n')}\n`;
await writeFile(new URL('../test-data/synthetic.fa', import.meta.url), fasta);
await writeFile(new URL('../test-data/synthetic.fa.gz', import.meta.url), gzipSync(fasta));
const gff = await readFile(new URL('../test-data/synthetic.gff3', import.meta.url));
await writeFile(new URL('../test-data/synthetic.gff3.gz', import.meta.url), gzipSync(gff));
console.log('Created gzip and plain synthetic test files.');
