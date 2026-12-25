// Smoke test of the WebAssembly build (DESIGN §16): run command lines through
// the wasm module in Node and compare every output with the CLI's, byte for
// byte. The native parity test (crates/cpgisle/tests/web.rs) covers the
// runner; this checks the wasm build itself (single-threaded rayon, file
// reads through the JavaScript callback, floating-point formatting).
//
//   node crates/cpgisle-web/tests/smoke.mjs target/web target/release/cpgisle

import { execFileSync } from 'node:child_process';
import { closeSync, mkdtempSync, openSync, readFileSync, readSync, readdirSync, copyFileSync, statSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';

const [webDir, cliBin] = process.argv.slice(2).map((p) => resolve(p));
if (!webDir || !cliBin) {
  console.error('usage: smoke.mjs WEB_DIR CPGISLE_BINARY');
  process.exit(2);
}
const data = resolve(new URL('../../../tests/data', import.meta.url).pathname);
const example = resolve(new URL('../www/examples/hoxa.fa.gz', import.meta.url).pathname);
const pkg = await import(join(webDir, 'pkg', 'cpgisle_web.js'));
pkg.initSync({ module: readFileSync(join(webDir, 'pkg', 'cpgisle_web_bg.wasm')) });

const fds = [];
globalThis.cpgisleReadAt = (handle, offset, buf) => readSync(fds[handle], buf, 0, buf.length, offset);
globalThis.cpgisleProgress = () => {};

const work = mkdtempSync(join(tmpdir(), 'cpgisle-web-'));
for (const f of readdirSync(data)) copyFileSync(join(data, f), join(work, f));
copyFileSync(example, join(work, 'hoxa.fa.gz'));

function webRun(args) {
  const files = new pkg.WebFiles();
  fds.length = 0;
  for (const name of readdirSync(work)) {
    fds.push(openSync(join(work, name), 'r'));
    files.add(name, fds.length - 1, statSync(join(work, name)).size);
  }
  const r = pkg.run(args, files);
  fds.forEach((fd) => closeSync(fd));
  const out = { error: r.error(), outputs: new Map(), view: JSON.parse(r.view()) };
  for (let i = 0; i < r.output_count(); i++) out.outputs.set(r.output_name(i), Buffer.from(r.output_data(i)));
  r.free();
  files.free();
  return out;
}

const cases = [
  'detect ucsc --mask soft --shores --shelves -f tsv -o hoxa.tsv hoxa.fa.gz',
  'detect ucsc -f tsv -o a.tsv genome.fa planted.fa',
  'detect ggf --merge-gap 300 -o b.bed multi.fa',
  'detect takai-jones -f gff3 -o c.gff3 genome.2bit',
  'detect cpgcluster --stats-scope genome -f json -o d.json genome.fa.bz2 multi.fa',
  'detect hmm --decode posterior --track t.bedGraph.gz -f tsv -o e.tsv hoxa.fa.gz',
  'detect ucsc --shores --open-sea --cluster-gap 5000 --prefix p -f ndjson genome.fa.gz',
  'detect ucsc --max-kmer-copies 1.5 --kmer-exclude-regex ^g1$ --shores --cluster-gap 5000 -f tsv -o k.tsv genome.fa planted.fa',
  'detect ucsc --measures kmer,flank -f json -o m.json hoxa.fa.gz genome.2bit',
];

let failed = 0;
for (const cmd of cases) {
  const args = cmd.split(' ');
  const web = webRun(args);
  if (web.error) {
    console.error(`FAIL ${cmd}\n  web error: ${web.error}`);
    failed += 1;
    continue;
  }
  execFileSync(cliBin, args, { cwd: work, stdio: 'pipe' });
  for (const [name, bytes] of web.outputs) {
    const cli = readFileSync(join(work, name));
    if (!cli.equals(bytes)) {
      console.error(`FAIL ${cmd}: ${name} differs (web ${bytes.length} B, CLI ${cli.length} B)`);
      failed += 1;
    }
  }
  console.log(`ok   ${cmd} (${[...web.outputs.keys()].join(', ')})`);
}

const hoxa = webRun(['detect', 'ucsc', '--mask', 'soft', '-o', 'x.bed', 'hoxa.fa.gz']);
const islands = hoxa.view.contigs[0].features.filter((f) => f[2] === 'island').length;
if (islands !== 37) {
  console.error(`FAIL example: ${islands} islands, expected 37 (UCSC cpgIslandExt in this region)`);
  failed += 1;
}
const err = webRun(['detect', 'ucsc', 'missing.fa']);
if (!err.error || !err.error.includes('missing.fa: no such file')) {
  console.error(`FAIL missing file: ${err.error}`);
  failed += 1;
}
console.log(failed ? `${failed} failure(s)` : 'all ok');
process.exit(failed ? 1 : 0);
