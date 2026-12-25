// UI of the cpgisle web app (DESIGN §16). The form is generated from the
// command line's own definition (schema from the wasm module), builds a
// `cpgisle` command line, and the worker runs exactly that command line.

const $ = (id) => document.getElementById(id);

/** Arguments not offered on the page (one thread in the browser). */
const HIDDEN = new Set(['threads']);
/** Arguments whose value names a file the user added. */
const FILE_ARGS = new Set(['islands', 'genome', 'chrom_sizes', 'params', 'contigs_file']);
/** Order of the option groups (clap help headings). Options the CLI hides
 * from `-h` (shown by `--help`) are advanced: they go under "Advanced
 * options", closed at first. */
const GROUP_ORDER = ['Input', 'Thresholds', 'Algorithm', 'Sequence', 'Annotation', 'Measures', 'Output', 'Statistics', 'Performance'];
const KINDS = ['island', 'shore', 'shelf', 'open_sea', 'cluster'];
const KIND_LABEL = { island: 'islands', shore: 'shores', shelf: 'shelves', open_sea: 'open sea', cluster: 'clusters' };
const PAGE = 100;
const SEQ_NAME = /\.(fa|fasta|fna|fas|seq|2bit)(\.(gz|bgz|bz2))?$/i;

const state = {
  schema: null,
  files: [], // { name, blob }
  command: 'detect ucsc',
  values: {}, // command → { argId: value }
  advancedOpen: false,
  inputs: [], // input sequence files (the positional arguments), shared by all commands
  result: null,
  view: { contig: 0, from: 0, to: 0, kinds: new Set(['island', 'shore', 'shelf', 'cluster']), page: 0, all: false },
};
let worker = null;
let runId = 0;
let running = false;

// ---------------------------------------------------------------- worker

function startWorker() {
  worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
  worker.onmessage = (ev) => onWorker(ev.data);
  worker.onerror = (ev) => {
    finishRun();
    showError(`The worker failed: ${ev.message || 'unknown error'}. This browser may not support module workers.`);
  };
}

function onWorker(msg) {
  switch (msg.type) {
    case 'ready':
      if (!state.schema) {
        state.schema = msg.schema;
        $('version').textContent = `cpgisle ${msg.schema.version}`;
        buildTabs();
        renderForm();
      }
      $('run').disabled = false;
      $('run').textContent = 'Run';
      break;
    case 'progress':
      if (msg.text) $('status').textContent = msg.text;
      if (msg.fraction !== undefined) {
        $('progress').hidden = false;
        $('progress').firstElementChild.style.width = `${(100 * msg.fraction).toFixed(1)}%`;
      }
      break;
    case 'done':
      if (msg.id === runId) {
        finishRun();
        if (msg.crashed) restartWorker();
        showResult(msg);
      }
      break;
    case 'fatal':
      $('run').textContent = 'Unavailable';
      showError(`Could not load the WebAssembly module: ${msg.error}`);
      break;
    default:
  }
}

// ---------------------------------------------------------------- files

function formatSize(n) {
  if (n < 1024) return `${n} B`;
  const units = ['KB', 'MB', 'GB'];
  let v = n / 1024;
  let u = 0;
  while (v >= 1024 && u < units.length - 1) { v /= 1024; u += 1; }
  return `${v.toFixed(v < 10 ? 1 : 0)} ${units[u]}`;
}

function addFile(name, blob) {
  const i = state.files.findIndex((f) => f.name === name);
  if (i >= 0) state.files[i] = { name, blob };
  else state.files.push({ name, blob });
  // A new sequence file is selected as input.
  if (SEQ_NAME.test(name) && !state.inputs.includes(name)) state.inputs.push(name);
  renderFiles();
  renderForm();
}

function removeFile(name) {
  state.files = state.files.filter((f) => f.name !== name);
  state.inputs = state.inputs.filter((n) => n !== name);
  for (const vals of Object.values(state.values)) {
    for (const [k, v] of Object.entries(vals)) {
      if (v === name && FILE_ARGS.has(k)) vals[k] = '';
    }
  }
  renderFiles();
  renderForm();
}

function renderFiles() {
  const ul = $('file-list');
  ul.replaceChildren(...state.files.map((f) => {
    const li = document.createElement('li');
    const name = document.createElement('span');
    name.className = 'name';
    name.textContent = f.name;
    const size = document.createElement('span');
    size.className = 'size';
    size.textContent = formatSize(f.blob.size);
    const rm = document.createElement('button');
    rm.type = 'button';
    rm.className = 'secondary';
    rm.title = `Remove ${f.name}`;
    rm.textContent = '×';
    rm.onclick = () => removeFile(f.name);
    li.append(name, size, rm);
    return li;
  }));
}

function setupFiles() {
  const drop = $('drop');
  const input = $('file-input');
  input.onchange = () => { for (const f of input.files) addFile(f.name, f); input.value = ''; };
  drop.ondragover = (e) => { e.preventDefault(); drop.classList.add('over'); };
  drop.ondragleave = () => drop.classList.remove('over');
  drop.ondrop = (e) => {
    e.preventDefault();
    drop.classList.remove('over');
    for (const f of e.dataTransfer.files) addFile(f.name, f);
  };
  drop.onkeydown = (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); input.click(); } };
  $('paste-toggle').onclick = () => { $('paste').hidden = !$('paste').hidden; };
  $('paste-add').onclick = () => {
    let text = $('paste-text').value.trim();
    if (!text) return;
    if (!text.startsWith('>')) text = `>pasted\n${text}`;
    const name = $('paste-name').value.trim() || 'pasted.fa';
    addFile(name, new Blob([`${text}\n`], { type: 'text/plain' }));
    $('paste-text').value = '';
    $('paste').hidden = true;
  };
  $('example').onclick = async () => {
    const btn = $('example');
    btn.disabled = true;
    try {
      const resp = await fetch(new URL('./examples/hoxa.fa.gz', import.meta.url));
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      addFile('hoxa.fa.gz', await resp.blob());
      selectCommand('detect ucsc');
      state.inputs = ['hoxa.fa.gz'];
      vals().mask = 'soft';
      vals().shores = true;
      renderForm();
      $('status').textContent = 'Example: hg38 chr7:27,090,001–27,260,000 (HOXA cluster), soft-masked. With --mask soft, ucsc gives the 37 islands of the UCSC track in this region.';
    } catch (e) {
      showError(`Could not load the example: ${e.message}`);
    } finally {
      btn.disabled = false;
    }
  };
}

// ---------------------------------------------------------------- form

function commands() { return state.schema.commands; }
function current() { return commands().find((c) => c.path.join(' ') === state.command); }

/** Values of the current command (created with the defaults on first use). */
function vals() {
  const cmd = current();
  if (!state.values[state.command]) {
    const v = {};
    for (const a of cmd.args) {
      if (a.positional) continue;
      if (a.flag) v[a.id] = false;
      else if (a.id === 'islands') v[a.id] = (state.files.find((f) => /\.bed(\.gz)?$/i.test(f.name)) || {}).name || '';
      else v[a.id] = a.default.length ? a.default.join(',') : '';
    }
    state.values[state.command] = v;
  }
  return state.values[state.command];
}

function buildTabs() {
  const tabs = $('commands');
  tabs.replaceChildren(...commands().map((c) => {
    const key = c.path.join(' ');
    const b = document.createElement('button');
    b.type = 'button';
    b.role = 'tab';
    b.textContent = c.path[c.path.length - 1];
    b.title = c.about || '';
    b.dataset.key = key;
    b.onclick = () => { selectCommand(key); renderForm(); };
    return b;
  }));
}

function selectCommand(key) {
  state.command = key;
  for (const b of $('commands').children) b.setAttribute('aria-selected', String(b.dataset.key === key));
}

function fieldLabel(a) {
  if (a.positional) return 'Input sequence files';
  const name = a.long ? `--${a.long}` : a.id;
  return name;
}

function makeField(a, v) {
  // (Checkbox lists have a label each, so their field is not one.)
  const wrap = document.createElement(a.choices.length && a.multiple ? 'div' : 'label');
  wrap.className = 'field';
  const label = document.createElement('span');
  label.className = 'label';
  const code = document.createElement('code');
  code.textContent = fieldLabel(a);
  label.append(code);
  const help = document.createElement('span');
  help.className = 'help';
  help.textContent = a.help || '';
  let input;
  if (a.positional) {
    wrap.classList.add('wide');
    input = document.createElement('div');
    input.className = 'inputs-list';
    const seqFiles = state.files;
    if (!seqFiles.length) {
      input.textContent = 'Add files in step 1.';
      input.classList.add('hint');
    }
    for (const f of seqFiles) {
      const l = document.createElement('label');
      const cb = document.createElement('input');
      cb.type = 'checkbox';
      cb.checked = state.inputs.includes(f.name);
      cb.onchange = () => {
        const set = new Set(state.inputs);
        if (cb.checked) set.add(f.name); else set.delete(f.name);
        state.inputs = state.files.map((x) => x.name).filter((n) => set.has(n));
        updateCommand();
      };
      l.append(cb, ` ${f.name}`);
      input.append(l);
    }
    wrap.append(label, input, help);
    return wrap;
  }
  if (a.flag) {
    wrap.classList.add('check');
    input = document.createElement('input');
    input.type = 'checkbox';
    input.checked = Boolean(v[a.id]);
    input.onchange = () => { v[a.id] = input.checked; updateCommand(); };
    const text = document.createElement('span');
    text.className = 'field';
    text.append(label, help);
    wrap.append(input, text);
    return wrap;
  }
  if (FILE_ARGS.has(a.id)) {
    input = document.createElement('select');
    const none = new Option(a.required ? '(choose a file)' : '(none)', '');
    input.append(none, ...state.files.map((f) => new Option(f.name, f.name)));
    input.value = v[a.id] || '';
    input.onchange = () => { v[a.id] = input.value; updateCommand(); };
  } else if (a.choices.length && a.multiple) {
    // Several of a list of choices: comma-separated on the command line.
    input = document.createElement('div');
    input.className = 'inputs-list';
    for (const c of a.choices) {
      const l = document.createElement('label');
      const cb = document.createElement('input');
      cb.type = 'checkbox';
      cb.checked = v[a.id].split(',').includes(c.name);
      cb.onchange = () => {
        const set = new Set(v[a.id].split(','));
        if (cb.checked) set.add(c.name); else set.delete(c.name);
        v[a.id] = a.choices.map((x) => x.name).filter((n) => set.has(n)).join(',');
        updateCommand();
      };
      if (c.help) l.title = c.help;
      l.append(cb, ` ${c.name}`);
      input.append(l);
    }
  } else if (a.choices.length) {
    input = document.createElement('select');
    input.append(...a.choices.map((c) => {
      const o = new Option(c.name, c.name);
      if (c.help) o.title = c.help;
      return o;
    }));
    input.value = v[a.id];
    input.onchange = () => { v[a.id] = input.value; updateCommand(); };
  } else {
    input = document.createElement('input');
    input.type = 'text';
    input.value = v[a.id];
    input.placeholder = a.default.length ? a.default.join(',') : (a.value_name || '');
    if (['output', 'prefix', 'track'].includes(a.id)) input.placeholder = a.id === 'output' ? 'cpgisle.<format>' : 'name';
    if (/^(BP|INT|N|K|FRAC|RATIO|P)$/.test(a.value_name || '')) input.inputMode = 'decimal';
    input.oninput = () => { v[a.id] = input.value.trim(); updateCommand(); };
  }
  input.setAttribute('aria-label', fieldLabel(a));
  wrap.append(label, input, help);
  return wrap;
}

/** Option groups of `args`, as fieldsets in GROUP_ORDER. */
function fieldsets(args, v) {
  const groups = new Map();
  for (const a of args) {
    const g = a.positional ? 'Input' : (a.heading || 'Options');
    if (!groups.has(g)) groups.set(g, []);
    groups.get(g).push(a);
  }
  const order = [...GROUP_ORDER, ...[...groups.keys()].filter((g) => !GROUP_ORDER.includes(g))];
  return order.filter((g) => groups.has(g)).map((g) => {
    const fs = document.createElement('fieldset');
    const legend = document.createElement('legend');
    legend.textContent = g;
    const fields = document.createElement('div');
    fields.className = 'fields';
    fields.append(...groups.get(g).map((a) => makeField(a, v)));
    fs.append(legend, fields);
    return fs;
  });
}

/** True if argument `a` has a value other than its default. */
function changed(a, v) {
  if (a.flag) return Boolean(v[a.id]);
  return v[a.id] !== '' && v[a.id] !== a.default.join(',');
}

function shownArgs() {
  return current().args.filter((a) => !a.hidden && !HIDDEN.has(a.id));
}

function renderForm() {
  if (!state.schema) return;
  selectCommand(state.command);
  const cmd = current();
  const v = vals();
  $('about').textContent = cmd.about || '';
  $('refs').hidden = !cmd.references;
  $('refs-text').textContent = (cmd.references || '').replace(/^References:\n/, '');
  const args = shownArgs();
  const parts = fieldsets(args.filter((a) => !a.advanced), v);
  const advanced = args.filter((a) => a.advanced);
  if (advanced.length) {
    const more = document.createElement('details');
    more.className = 'group advanced';
    more.open = state.advancedOpen;
    more.ontoggle = () => { state.advancedOpen = more.open; };
    const summary = document.createElement('summary');
    summary.id = 'advanced-summary';
    more.append(summary, ...fieldsets(advanced, v));
    parts.push(more);
  }
  $('form').replaceChildren(...parts);
  updateCommand();
}

/** Quote a word for the shell when needed. */
function quote(w) {
  return /^[\w@%+=:,./-]+$/.test(w) ? w : `'${w.replace(/'/g, "'\\''")}'`;
}

function commandArgs() {
  const cmd = current();
  const v = vals();
  const out = [...cmd.path];
  let positional = [];
  for (const a of cmd.args) {
    if (a.hidden || HIDDEN.has(a.id)) continue;
    const val = v[a.id];
    const opt = a.short ? `-${a.short}` : `--${a.long}`;
    if (a.positional) positional = state.inputs;
    else if (a.flag) { if (val) out.push(`--${a.long}`); }
    else if (changed(a, v)) out.push(opt, val);
  }
  return [...out, ...positional];
}

function updateCommand() {
  $('cmdline').value = ['cpgisle', ...commandArgs()].map(quote).join(' ');
  const summary = $('advanced-summary');
  if (summary) {
    const v = vals();
    const n = shownArgs().filter((a) => a.advanced && changed(a, v)).length;
    summary.textContent = `Advanced options${n ? ` (${n} changed)` : ''}`;
    summary.classList.toggle('changed', n > 0);
  }
}

/** Split a command line like a POSIX shell (quotes and backslashes). */
function splitWords(s) {
  const words = [];
  let cur = '';
  let inWord = false;
  for (let i = 0; i < s.length; i++) {
    const c = s[i];
    if (c === "'") {
      const j = s.indexOf("'", i + 1);
      if (j < 0) throw new Error('unterminated quote');
      cur += s.slice(i + 1, j); i = j; inWord = true;
    } else if (c === '"') {
      let j = i + 1;
      for (; j < s.length && s[j] !== '"'; j++) {
        if (s[j] === '\\' && j + 1 < s.length) j++;
        cur += s[j];
      }
      if (j >= s.length) throw new Error('unterminated quote');
      i = j; inWord = true;
    } else if (c === '\\' && i + 1 < s.length) {
      cur += s[++i]; inWord = true;
    } else if (/\s/.test(c)) {
      if (inWord) { words.push(cur); cur = ''; inWord = false; }
    } else {
      cur += c; inWord = true;
    }
  }
  if (inWord) words.push(cur);
  return words;
}

// ---------------------------------------------------------------- run

function runCommand() {
  if (running) return;
  let words;
  try {
    words = splitWords($('cmdline').value.trim());
  } catch (e) {
    showError(`Command line: ${e.message}`);
    return;
  }
  if (words[0] === 'cpgisle') words.shift();
  if (!words.length) return;
  running = true;
  runId += 1;
  $('run').disabled = true;
  $('stop').hidden = false;
  $('status').textContent = 'Running…';
  $('progress').hidden = false;
  $('progress').firstElementChild.style.width = '0%';
  worker.postMessage({ type: 'run', id: runId, args: words, files: state.files.map((f) => ({ name: f.name, blob: f.blob })) });
}

function finishRun() {
  running = false;
  $('run').disabled = false;
  $('stop').hidden = true;
  $('progress').hidden = true;
}

function stopRun() {
  finishRun();
  $('status').textContent = 'Stopped.';
  restartWorker();
}

/** Replace the worker; Run stays off until the new one is ready. */
function restartWorker() {
  worker.terminate();
  $('run').disabled = true;
  $('run').textContent = 'Loading…';
  startWorker();
}

function showError(text) {
  $('results').hidden = false;
  const e = $('error');
  e.hidden = false;
  e.textContent = text;
}

/** Download links of the last result. */
let objectUrls = [];

function showResult(msg) {
  $('results').hidden = false;
  $('error').hidden = true;
  $('text-out').hidden = true;
  $('view').hidden = true;
  objectUrls.forEach((u) => URL.revokeObjectURL(u));
  objectUrls = [];
  $('downloads').replaceChildren();
  $('summary').replaceChildren();
  const ul = $('messages');
  ul.replaceChildren(...(msg.messages || []).map(([level, text]) => {
    const li = document.createElement('li');
    li.className = level;
    li.textContent = `${level === 'warn' ? 'warning' : 'info'}: ${text}`;
    return li;
  }));
  if (msg.error) {
    showError(msg.error);
    $('status').textContent = msg.usage ? 'Command-line error.' : 'Failed.';
    return;
  }
  if (msg.text) {
    $('text-out').hidden = false;
    $('text-out').textContent = msg.text;
    $('status').textContent = '';
    return;
  }
  $('status').textContent = `Done in ${msg.seconds.toFixed(2)} s.`;
  for (const o of msg.outputs) {
    const blob = new Blob([o.data]);
    const url = URL.createObjectURL(blob);
    objectUrls.push(url);
    const a = document.createElement('a');
    a.href = url;
    a.download = o.name.split('/').pop();
    a.textContent = `⤓ ${o.name}`;
    const s = document.createElement('span');
    s.textContent = formatSize(blob.size);
    a.append(' ', s);
    $('downloads').append(a);
  }
  state.result = msg.view;
  const counts = Object.fromEntries(KINDS.map((k) => [k, 0]));
  let bases = 0;
  for (const c of msg.view.contigs) {
    bases += c.len;
    for (const f of c.features) counts[f[2]] += 1;
  }
  const stats = [[msg.view.contigs.length, 'contigs'], [formatBases(bases), 'sequence']];
  for (const k of KINDS) if (counts[k]) stats.push([counts[k].toLocaleString(), KIND_LABEL[k]]);
  $('summary').replaceChildren(...stats.map(([b, s]) => {
    const d = document.createElement('div');
    d.className = 'stat';
    const bb = document.createElement('b');
    bb.textContent = b;
    const ss = document.createElement('span');
    ss.textContent = s;
    d.append(bb, ss);
    return d;
  }));
  if (msg.view.truncated) {
    const li = document.createElement('li');
    li.className = 'info';
    li.textContent = 'info: the table and plot show the first 200,000 features; the downloads have all of them.';
    ul.append(li);
  }
  if (msg.view.contigs.length) setupView();
}

function formatBases(n) {
  if (n >= 1e9) return `${(n / 1e9).toFixed(2)} Gb`;
  if (n >= 1e6) return `${(n / 1e6).toFixed(2)} Mb`;
  if (n >= 1e3) return `${(n / 1e3).toFixed(1)} kb`;
  return `${n} bp`;
}

// ---------------------------------------------------------------- view

function setupView() {
  const view = state.view;
  const contigs = state.result.contigs;
  $('view').hidden = false;
  const sel = $('contig');
  sel.replaceChildren(...contigs.map((c, i) => new Option(`${c.name} (${formatBases(c.len)}, ${c.features.filter((f) => f[2] === 'island').length} islands)`, i)));
  // Start on the first contig with islands.
  const first = contigs.findIndex((c) => c.features.some((f) => f[2] === 'island'));
  view.contig = Math.max(first, 0);
  sel.value = view.contig;
  view.page = 0;
  const present = new Set(contigs.flatMap((c) => c.features.map((f) => f[2])));
  $('kinds').replaceChildren(...KINDS.filter((k) => present.has(k)).map((k) => {
    const l = document.createElement('label');
    l.className = 'chip';
    const cb = document.createElement('input');
    cb.type = 'checkbox';
    cb.checked = view.kinds.has(k);
    cb.onchange = () => {
      if (cb.checked) view.kinds.add(k); else view.kinds.delete(k);
      view.page = 0;
      drawPlot();
      renderTable();
    };
    const sw = document.createElement('span');
    sw.className = 'swatch';
    sw.style.background = `var(--k-${k})`;
    l.append(cb, sw, KIND_LABEL[k]);
    return l;
  }));
  zoomTo(0, contigs[view.contig].len);
  renderTable();
}

function zoomTo(from, to) {
  const c = state.result.contigs[state.view.contig];
  const span = Math.max(to - from, Math.min(c.len, 50));
  state.view.from = Math.max(0, Math.min(from, c.len - span));
  state.view.to = Math.min(c.len, state.view.from + span);
  const whole = state.view.from === 0 && state.view.to === c.len;
  $('zoom-info').textContent = whole ? '' : `${c.name}:${(state.view.from + 1).toLocaleString()}–${state.view.to.toLocaleString()}`;
  $('zoom-reset').hidden = whole;
  drawPlot();
}

function cssVar(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

const plotLayout = { left: 60, right: 12, top: 18, laneH: 12, lanes: 3, gap: 14, lineH: 130, axisH: 22 };

function drawPlot() {
  const canvas = $('plot');
  const c = state.result.contigs[state.view.contig];
  const dpr = window.devicePixelRatio || 1;
  const L = plotLayout;
  const width = canvas.clientWidth;
  const lanesH = L.lanes * (L.laneH + 4);
  const height = L.top + lanesH + L.gap + L.lineH + L.axisH;
  canvas.height = height * dpr;
  canvas.width = width * dpr;
  canvas.style.height = `${height}px`;
  const g = canvas.getContext('2d');
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.clearRect(0, 0, width, height);
  const { from, to } = state.view;
  const plotW = width - L.left - L.right;
  const x = (p) => L.left + ((p - from) / (to - from)) * plotW;
  const text = cssVar('--text');
  const muted = cssVar('--muted');
  const line = cssVar('--line');
  g.font = '11px system-ui, sans-serif';
  g.textBaseline = 'middle';
  // Feature lanes: islands; shores and shelves; clusters (and open sea).
  const laneOf = { island: 0, shore: 1, shelf: 1, open_sea: 1, cluster: 2 };
  const laneName = ['islands', 'flanks', 'clusters'];
  for (let i = 0; i < L.lanes; i++) {
    g.fillStyle = muted;
    g.textAlign = 'right';
    g.fillText(laneName[i], L.left - 6, L.top + i * (L.laneH + 4) + L.laneH / 2);
  }
  const order = ['open_sea', 'shelf', 'shore', 'cluster', 'island'];
  for (const k of order) {
    if (!state.view.kinds.has(k)) continue;
    g.fillStyle = cssVar(`--k-${k}`);
    const y = L.top + laneOf[k] * (L.laneH + 4);
    for (const f of c.features) {
      if (f[2] !== k || f[1] <= from || f[0] >= to) continue;
      const x0 = x(Math.max(f[0], from));
      const x1 = x(Math.min(f[1], to));
      g.fillRect(x0, y, Math.max(x1 - x0, 1), L.laneH);
    }
  }
  // GC and obs/exp.
  const top = L.top + lanesH + L.gap;
  const ymax = 1.2;
  const y = (v) => top + L.lineH - (v / ymax) * L.lineH;
  g.strokeStyle = line;
  g.lineWidth = 1;
  g.textAlign = 'right';
  for (const v of [0, 0.5, 1]) {
    g.beginPath();
    g.moveTo(L.left, y(v));
    g.lineTo(width - L.right, y(v));
    g.stroke();
    g.fillStyle = muted;
    g.fillText(v.toFixed(1), L.left - 6, y(v));
  }
  if (c.bin) {
    for (const [key, color] of [['gc', '--s-gc'], ['obs_exp', '--s-oe']]) {
      g.strokeStyle = cssVar(color);
      g.lineWidth = 1.5;
      g.beginPath();
      let pen = false;
      c[key].forEach((v, i) => {
        const mid = i * c.bin + c.bin / 2;
        if (v === null || mid < from - c.bin || mid > to + c.bin) { pen = false; return; }
        const px = x(mid);
        const py = y(Math.min(v, ymax));
        if (pen) g.lineTo(px, py); else g.moveTo(px, py);
        pen = true;
      });
      g.stroke();
    }
    // Legend.
    g.textAlign = 'left';
    let lx = L.left + 4;
    for (const [label, color] of [['GC fraction', '--s-gc'], ['obs/exp', '--s-oe']]) {
      g.fillStyle = cssVar(color);
      g.fillRect(lx, top + 2, 14, 3);
      g.fillStyle = text;
      g.fillText(label, lx + 18, top + 4);
      lx += g.measureText(label).width + 36;
    }
  } else {
    g.fillStyle = muted;
    g.textAlign = 'center';
    g.fillText('no sequence (chrom sizes only)', L.left + plotW / 2, top + L.lineH / 2);
  }
  // Axis.
  const axisY = top + L.lineH + 4;
  g.fillStyle = muted;
  g.textAlign = 'center';
  g.textBaseline = 'top';
  const ticks = niceTicks(from, to, Math.max(2, Math.floor(plotW / 110)));
  for (const t of ticks) {
    g.fillRect(x(t), axisY, 1, 4);
    g.fillText(formatPos(t, to - from), x(t), axisY + 6);
  }
  if (drag) {
    g.fillStyle = cssVar('--accent');
    g.globalAlpha = 0.15;
    g.fillRect(Math.min(drag.x0, drag.x1), L.top - 6, Math.abs(drag.x1 - drag.x0), height - L.top - L.axisH + 6);
    g.globalAlpha = 1;
  }
}

function niceTicks(a, b, n) {
  const raw = (b - a) / n;
  const p = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].map((m) => m * p).find((s) => s >= raw) || raw;
  const out = [];
  for (let t = Math.ceil(a / step) * step; t <= b; t += step) out.push(t);
  return out;
}

function formatPos(p, span) {
  if (span > 5e6) return `${(p / 1e6).toFixed(span > 5e7 ? 0 : 1)} Mb`;
  if (span > 5e3) return `${(p / 1e3).toFixed(span > 5e4 ? 0 : 1)} kb`;
  return p.toLocaleString();
}

let drag = null;

function plotPos(ev) {
  const r = $('plot').getBoundingClientRect();
  const L = plotLayout;
  const px = ev.clientX - r.left;
  const plotW = r.width - L.left - L.right;
  const { from, to } = state.view;
  return { px, pos: from + ((px - L.left) / plotW) * (to - from), py: ev.clientY - r.top };
}

function setupPlot() {
  const canvas = $('plot');
  canvas.onpointerdown = (ev) => {
    const { px } = plotPos(ev);
    drag = { x0: px, x1: px };
    canvas.setPointerCapture(ev.pointerId);
  };
  canvas.onpointermove = (ev) => {
    const { px, pos, py } = plotPos(ev);
    if (drag) { drag.x1 = px; drawPlot(); return; }
    showTip(pos, px, py);
  };
  canvas.onpointerup = (ev) => {
    if (!drag) return;
    const d = drag;
    drag = null;
    if (Math.abs(d.x1 - d.x0) > 4) {
      const r = canvas.getBoundingClientRect();
      const L = plotLayout;
      const plotW = r.width - L.left - L.right;
      const { from, to } = state.view;
      const toPos = (px) => from + ((px - L.left) / plotW) * (to - from);
      zoomTo(Math.round(toPos(Math.min(d.x0, d.x1))), Math.round(toPos(Math.max(d.x0, d.x1))));
    } else {
      drawPlot();
    }
    showTip(plotPos(ev).pos, plotPos(ev).px, plotPos(ev).py);
  };
  canvas.onpointerleave = () => { $('tip').hidden = true; };
  canvas.ondblclick = () => zoomTo(0, state.result.contigs[state.view.contig].len);
  $('zoom-reset').onclick = () => zoomTo(0, state.result.contigs[state.view.contig].len);
  $('contig').onchange = () => {
    state.view.contig = Number($('contig').value);
    state.view.page = 0;
    zoomTo(0, state.result.contigs[state.view.contig].len);
    renderTable();
  };
  window.addEventListener('resize', () => { if (state.result && !$('view').hidden) drawPlot(); });
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { if (state.result && !$('view').hidden) drawPlot(); });
}

function showTip(pos, px, py) {
  const c = state.result.contigs[state.view.contig];
  const tip = $('tip');
  if (pos < state.view.from || pos > state.view.to) { tip.hidden = true; return; }
  const p = Math.floor(pos);
  const lines = [`${c.name}:${(p + 1).toLocaleString()}`];
  for (const f of c.features) {
    if (f[0] <= p && p < f[1] && state.view.kinds.has(f[2])) lines.push(`${f[4]} ${f[0].toLocaleString()}–${f[1].toLocaleString()}`);
  }
  if (c.bin) {
    const i = Math.floor(p / c.bin);
    const gc = c.gc[i];
    const oe = c.obs_exp[i];
    if (gc !== undefined) lines.push(`GC ${gc ?? '–'} · obs/exp ${oe ?? '–'} (bin ${formatBases(c.bin)})`);
  }
  tip.textContent = lines.join('\n');
  tip.style.whiteSpace = 'pre';
  tip.hidden = false;
  const box = $('plot').getBoundingClientRect();
  tip.style.left = `${Math.min(px + 12, box.width - tip.offsetWidth - 4)}px`;
  tip.style.top = `${py + 12}px`;
}

// ---------------------------------------------------------------- table

function tableRows() {
  const view = state.view;
  const contigs = view.all ? state.result.contigs : [state.result.contigs[view.contig]];
  const rows = [];
  for (const c of contigs) for (const f of c.features) if (view.kinds.has(f[2])) rows.push([c, f]);
  return rows;
}

function fmt(v, digits) {
  if (v === null || v === undefined) return '';
  if (typeof v === 'number' && digits !== undefined) return v.toFixed(digits);
  return typeof v === 'number' ? v.toLocaleString() : v;
}

function renderTable() {
  const rows = tableRows();
  const view = state.view;
  const pages = Math.max(1, Math.ceil(rows.length / PAGE));
  view.page = Math.min(view.page, pages - 1);
  const slice = rows.slice(view.page * PAGE, (view.page + 1) * PAGE);
  $('table').tBodies[0].replaceChildren(...slice.map(([c, f]) => {
    const tr = document.createElement('tr');
    const cells = [
      [f[4]], [c.name], [fmt(f[0]), 'num'], [fmt(f[1]), 'num'], [f[2]], [f[3] || ''],
      [fmt(f[1] - f[0]), 'num'], [fmt(f[5]), 'num'], [fmt(f[6], 3), 'num'], [fmt(f[7], 3), 'num'],
      [fmt(f[8]), 'num'], [f[9] === null ? '' : Number(f[9]).toExponential(2), 'num'],
    ];
    for (const [t, cls] of cells) {
      const td = document.createElement('td');
      td.textContent = t;
      if (cls) td.className = cls;
      tr.append(td);
    }
    tr.onclick = () => {
      const i = state.result.contigs.indexOf(c);
      if (i !== view.contig) { view.contig = i; $('contig').value = i; }
      const pad = Math.max(2000, (f[1] - f[0]) * 2);
      zoomTo(f[0] - pad, f[1] + pad);
      $('plot').scrollIntoView({ behavior: 'smooth', block: 'center' });
    };
    return tr;
  }));
  $('page').textContent = rows.length
    ? `${(view.page * PAGE + 1).toLocaleString()}–${(view.page * PAGE + slice.length).toLocaleString()} of ${rows.length.toLocaleString()}`
    : 'no features';
  $('prev').disabled = view.page === 0;
  $('next').disabled = view.page >= pages - 1;
}

function setupTable() {
  $('prev').onclick = () => { state.view.page -= 1; renderTable(); };
  $('next').onclick = () => { state.view.page += 1; renderTable(); };
  $('all-contigs').onchange = () => { state.view.all = $('all-contigs').checked; state.view.page = 0; renderTable(); };
}

// ---------------------------------------------------------------- start

setupFiles();
setupPlot();
setupTable();
$('run').onclick = runCommand;
$('stop').onclick = stopRun;
$('copy').onclick = async () => {
  try {
    await navigator.clipboard.writeText($('cmdline').value);
    $('status').textContent = 'Command copied.';
  } catch {
    $('cmdline').select();
  }
};
$('cmdline').onkeydown = (e) => { if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) runCommand(); };
startWorker();
