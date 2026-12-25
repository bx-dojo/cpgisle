// The page's worker after a crash of the wasm module (DESIGN §16): it must
// answer with `crashed`, so that the page starts a new worker. A callback that
// throws stops the module in the middle of a run, as running out of memory
// does: nothing it holds can be freed any more.
//
//   node crates/cpgisle-web/tests/worker_crash.mjs target/web

import { readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const webDir = resolve(process.argv[2] ?? 'target/web');
const fail = (msg) => { console.error(`FAIL ${msg}`); process.exit(1); };

// What the worker uses of a browser.
const posted = [];
let wake = () => {};
globalThis.self = globalThis;
self.postMessage = (msg) => { posted.push(msg); wake(); };
globalThis.FileReaderSync = class { readAsArrayBuffer(b) { return b.bytes; } };
globalThis.fetch = async (url) => new Response(readFileSync(new URL(url)), { headers: { 'Content-Type': 'application/wasm' } });
const blob = (bytes) => ({
  bytes: bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength),
  size: bytes.byteLength,
  slice: (from, to) => blob(bytes.subarray(from, to)),
});
async function next(type) {
  const timer = setTimeout(() => fail(`no '${type}' message from the worker`), 20_000);
  for (;;) {
    const i = posted.findIndex((m) => m.type === type);
    if (i >= 0) { clearTimeout(timer); return posted.splice(0, i + 1)[i]; }
    await new Promise((done) => { wake = done; });
  }
}
process.on('unhandledRejection', (e) => fail(`unhandled error in the worker: ${e}`));

await import(pathToFileURL(join(webDir, 'worker.js')));
await next('ready');
const fasta = readFileSync(new URL('../../../tests/data/planted.fa', import.meta.url));
const send = (id, args) => self.onmessage({ data: { type: 'run', id, args, files: [{ name: 'a.fa', blob: blob(fasta) }] } });

send(1, ['detect', 'ucsc', '-o', 'a.bed', 'a.fa']);
const good = await next('done');
if (good.error || good.crashed || good.outputs.length !== 1) fail(`normal run: ${good.error}`);

send(2, ['detect', 'ucsc', 'missing.fa']);
const user = await next('done');
if (!user.error || user.crashed) fail('a user error is not a crash');

self.cpgisleProgress = () => { throw new Error('simulated crash'); };
send(3, ['detect', 'ucsc', '-o', 'a.bed', 'a.fa']);
const crash = await next('done');
if (crash.id !== 3 || !crash.crashed || !crash.error.includes('simulated crash')) fail(`crash: ${JSON.stringify(crash)}`);
console.log('ok   the worker reports a crash of the wasm module');
