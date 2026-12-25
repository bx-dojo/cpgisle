// Web Worker of the cpgisle web app (DESIGN §16). Runs the WebAssembly build
// of cpgisle; reads the user's files synchronously in slices with
// FileReaderSync, so files are never loaded whole and never leave the
// browser.

import init, { WebFiles, run, schema } from './pkg/cpgisle_web.js';

const reader = new FileReaderSync();
/** Files of the current run, by handle. */
let blobs = [];
let lastProgress = 0;
let status = '';

function post(msg, transfer) {
  self.postMessage(msg, transfer || []);
}

// Called by the wasm module: fill `buf` from byte `offset` of file `handle`.
self.cpgisleReadAt = (handle, offset, buf) => {
  const blob = blobs[handle];
  const end = Math.min(offset + buf.length, blob.size);
  if (end <= offset) return 0;
  const bytes = new Uint8Array(reader.readAsArrayBuffer(blob.slice(offset, end)));
  buf.set(bytes);
  const now = performance.now();
  if (now - lastProgress > 150) {
    lastProgress = now;
    post({ type: 'progress', text: status, file: blob.name, fraction: end / blob.size });
  }
  return bytes.length;
};

// Called by the wasm module: one status line per contig.
self.cpgisleProgress = (text) => {
  status = text;
  post({ type: 'progress', text });
};

const ready = init().then(() => {
  post({ type: 'ready', schema: JSON.parse(schema()) });
}).catch((e) => post({ type: 'fatal', error: String(e) }));

self.onmessage = async (ev) => {
  const msg = ev.data;
  if (msg.type !== 'run') return;
  await ready;
  try {
    runFiles(msg);
  } catch (e) {
    // Errors in the user's data come back in the result. An exception means
    // that the module itself stopped, e.g. out of memory. Its state cannot be
    // trusted (or freed) any more, so the page replaces this worker.
    post({
      type: 'done',
      id: msg.id,
      crashed: true,
      error: `internal error: ${e} (see the browser console). Large genomes can need more memory than a browser allows; the command-line tool has no such limit.`,
      messages: [],
      outputs: [],
    });
  }
};

function runFiles(msg) {
  blobs = msg.files.map((f) => f.blob);
  const files = new WebFiles();
  msg.files.forEach((f, i) => files.add(f.name, i, f.blob.size));
  const started = performance.now();
  const result = run(msg.args, files);
  files.free();
  const outputs = [];
  for (let i = 0; i < result.output_count(); i++) {
    outputs.push({ name: result.output_name(i), data: result.output_data(i).buffer });
  }
  const reply = {
    type: 'done',
    id: msg.id,
    seconds: (performance.now() - started) / 1000,
    error: result.error() ?? null,
    usage: result.usage(),
    text: result.text() ?? null,
    messages: JSON.parse(result.messages()),
    view: JSON.parse(result.view()),
    outputs,
  };
  result.free();
  blobs = [];
  post(reply, outputs.map((o) => o.data));
}
