import { cp, mkdir, rm } from 'node:fs/promises';
import { existsSync } from 'node:fs';

const out = new URL('../dist/', import.meta.url);
if (existsSync(out)) await rm(out, { recursive: true, force: true });
await mkdir(out, { recursive: true });
for (const name of ['index.html', 'Help.html', 'METAL-OWL.png', 'styles.css', 'src']) {
  await cp(new URL(`../${name}`, import.meta.url), new URL(name, out), { recursive: true });
}
console.log('Static site written to dist/. Upload its contents to your web server.');
