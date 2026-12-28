'use strict';
const INK = { blue: '#1f5fae', green: '#137a35', yellow: '#13262c', red: '#cc2b1d', orange: '#b85a00', purple: '#7a3fa0' };
const DIN = 'Bahnschrift,"DIN Alternate","Roboto Condensed","Segoe UI",sans-serif';
const $ = (id) => document.getElementById(id);
const samples = []; // {name, size, date, well, title, file, run, axis, ladder?, loci?, from?, fit?, own?, manual, past, dirty, error?}
// Storage can be blocked for local files; the program then works without remembering anything.
const recall = (k) => { try { return localStorage.getItem(`${TOOL.id}:${k}`); } catch { return null; } };
const remember = (k, v) => { try { localStorage.setItem(`${TOOL.id}:${k}`, v); } catch { /* not remembered */ } };
let lang = recall('lang') || (navigator.language.startsWith('nl') ? 'nl' : 'en');
let current = null, tab = 0, view = { from: 0, to: 1 }, kitName = '';
let picked = null; // {c, scan}: the chosen peak
let hidden = new Set(); // dyes that are switched off
let set = { ...Str.DEFAULTS };
try { for (const [k, v] of Object.entries(JSON.parse(recall('set')) || {})) if (k in set && Number.isFinite(v)) set[k] = v; } catch { /* defaults */ }
let refs = []; // reference profiles: {on, profile} or {on, sample}, for an open sample whose alleles serve as reference
let compared = null; // the comparison of the current sample, while that tab is open
let status = () => '';

const t = (key, vars = {}) => TEXT[lang][key].replace(/\{(\w+)\}/g, (_, k) => vars[k]);
const el = (tag, props = {}, ...kids) => { const e = Object.assign(document.createElement(tag), props); e.append(...kids); return e; };
const setStatus = (f) => { status = f; $('status').textContent = f(); };
const num = (v, d = 1) => { const s = v.toFixed(d); return lang === 'nl' ? s.replace('.', ',') : s; };
const flagged = (s) => (s.loci || []).filter((l) => l.flags.length && l.flags[0] !== 'noladder' && !(s.ladder && !l.flags.includes('gaps')));
const filled = (s) => (s.loci || []).filter((l) => l.called.length);
const kits = () => { const only = KITS.filter((k) => k.name === kitName); return only.length ? only : KITS; };

// ---------- files ----------

let queue = Promise.resolve(); // one batch at a time
function add(files) {
  const list = [...files];
  return (queue = queue.then(() => load(list)).catch(console.error));
}
async function load(files) {
  let skipped = 0, first = null;
  for (const [i, f] of files.entries()) {
    setStatus(() => t('busy', { i: i + 1, n: files.length }));
    await new Promise((r) => setTimeout(r)); // let the page repaint between files
    if (samples.some((s) => s.name === f.name && s.size === f.size && s.date === f.lastModified)) { skipped++; continue; }
    const s = { name: f.name, size: f.size, date: f.lastModified, manual: {}, past: [] };
    try {
      const bytes = new Uint8Array(await f.arrayBuffer());
      read(s, bytes);
    } catch (e) {
      if (!e.code) console.error(e);
      s.error = e.code in TEXT.en ? e.code : 'unknown';
    }
    const m = /^([A-H])0?(1[0-2]|[1-9])$/i.exec(s.file?.well || '');
    s.well = m ? m[1].toUpperCase() + m[2] : '';
    samples.push(s);
    first ??= s;
  }
  const order = (s) => (s.well ? s.well[0] + s.well.slice(1).padStart(2, '0') : 'Z');
  samples.sort((a, b) => order(a).localeCompare(order(b)) || a.name.localeCompare(b.name));
  evaluate();
  if (!current) { const s = samples.find((x) => x.loci && !x.ladder) || samples.find((x) => x.run) || first; if (s) select(s); }
  const l = samples.filter((s) => s.ladder).length, bad = samples.filter((s) => s.error).length;
  setStatus(() => t(l === 1 ? 'done1' : 'done', { n: samples.length, l }) + (bad ? ' ' + t('failed', { n: bad }) : '') + (skipped ? ' ' + t('dup', { n: skipped }) : ''));
  render();
}
function read(s, bytes) {
  const file = Str.open(bytes), run = Str.analyse(file, KITS, STANDARDS);
  s.title = file.sample || s.name.replace(/\.(fsa|hid)$/i, '');
  const strong = run.dyes.reduce((n, c) => n + run.peaks[c].filter((p) => p.bp && p.h > 60).length, 0);
  s.maybe = /ladder|\bAL\b/i.test(`${file.type} ${s.title} ${s.name}`) || strong > 90; // worth trying as a ladder
  for (const c in run.flat) run.flat[c] = Float32Array.from(run.flat[c]);
  s.file = { well: file.well, run: file.run, start: file.start, dyes: file.dyes };
  s.run = run;
  const pts = run.ils?.points;
  s.axis = Float32Array.from(run.flat[run.size], (_, i) => (!pts ? i : i <= pts[0].at ? pts[0].size + (i - pts[0].at) / 10 : i >= pts.at(-1).at ? pts.at(-1).size + (i - pts.at(-1).at) / 10 : Str.sizeAt(pts, i)));
  findLadder(s);
}
const findLadder = (s) => { s.ladder = s.maybe && s.run.ils ? Str.findLadder(s.run, kits()) : null; };

const suits = (l, s) => l.ladder && l.ladder.kit.size === s.run.size && s.run.dyes.every((c) => l.ladder.kit.channels.includes(c));
/** Choose a ladder for every sample and name its peaks. */
function evaluate(list = samples) {
  for (const s of list) {
    s.loci = s.from = null;
    if (!s.run?.ils) continue;
    if (s.ladder) { s.loci = ladderLoci(s); continue; }
    const fits = samples.filter((l) => l.ladder && suits(l, s)).map((l) => ({ l, fit: Str.ladderFit(s.run, l.ladder), far: l.file.run === s.file.run ? 0 : 1 }));
    if (!fits.length) continue;
    fits.sort((a, b) => a.fit + 0.02 * a.far - b.fit - 0.02 * b.far);
    const best = fits.find((f) => f.l === s.own) || fits[0];
    s.from = best.l; s.fit = best.fit;
    s.loci = Str.call(s.run, best.l.ladder, set, s.manual);
  }
}
/** A ladder shows its own alleles. */
function ladderLoci(s) {
  return Str.call(s.run, s.ladder, { ...set, threshold: 30 }).map((l) => {
    const called = l.rungs.map((r) => ({ ...s.run.peaks[l.c].find((p) => p.bp === r.bp), name: r.name, known: true, why: '', off: 0, locus: l.name }));
    return { ...l, called, peaks: called, flags: l.flags.filter((f) => f === 'gaps' || f === 'noladder') };
  });
}

function download(name, parts) {
  const a = el('a', { href: URL.createObjectURL(new Blob(parts)), download: name });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 10000);
}
const dyeName = (s, c) => s.file.dyes[c] || (s.from || s).ladder?.kit.dyes[(s.from || s).ladder.kit.channels.indexOf(c)]?.[0] || String(c);
function saveTable(name, rows) {
  // A leading = would run as a formula in Excel. Dutch Excel reads 9.3 as a date, so there it is written as text on purpose.
  const cell = (v) => (lang === 'nl' && /^\d+\.\d\*?$/.test(v) ? `"=""${v}"""` : `"${String(v ?? '').replace(/"/g, '""').replace(/^[=+\-@\t]/, "'$&")}"`);
  // Excel expects semicolons where the comma is the decimal sign, and the mark in front to read accents.
  download(name, ['\ufeff' + rows.map((r) => r.map(cell).join(lang === 'nl' ? ';' : ',')).join('\r\n') + '\r\n']);
}
function saveCsv() {
  const list = samples.filter((s) => s.loci && !s.ladder), most = Math.max(2, ...list.flatMap((s) => s.loci.map((l) => l.called.length)));
  const nth = (k) => Array.from({ length: most }, (_, i) => t(k, { i: i + 1 }));
  const rows = list.flatMap((s) => s.loci.map((l) => {
    const col = (f) => Array.from({ length: most }, (_, i) => (l.called[i] ? f(l.called[i]) : ''));
    return [s.name, s.title, l.name, dyeName(s, l.c), ...col(Str.label), ...col((p) => num(p.bp, 2)), ...col((p) => Math.round(p.h)), l.flags.map((f) => t('f' + f)).join('; ')];
  }));
  saveTable('str_alleles.csv', [[...TEXT[lang].csvHead, ...nth('csvAllele'), ...nth('csvSize'), ...nth('csvHeight'), t('csvNote')], ...rows]);
  samples.forEach((s) => { s.dirty = false; });
}

// ---------- side: plate and list ----------

const bounds = (s = current) => { const p = s.run.ils?.points; return p ? [p[0].size - 2, p.at(-1).size + 2] : [0, s.axis.length - 1]; };
/** All loci, or the whole size standard when there are none. */
function whole() {
  const l = tab !== 1 && current.loci, [a, b] = bounds();
  return l?.length ? [Math.max(a, Math.min(...l.map((x) => x.from)) - 6), Math.min(b, Math.max(...l.map((x) => x.to)) + 6)] : [a, b];
}
function select(s) {
  const same = current?.run && s.run && Boolean(current.run.ils) === Boolean(s.run.ils);
  current = s;
  picked = null;
  if (s.run && !same) [view.from, view.to] = whole();
}
const open = (s) => { select(s); render(); };

const lociText = (s, none = 'kEmpty') => { const n = filled(s).length; return n ? t(n === 1 ? 'kSample1' : 'kSample', { n }) : t(none); };
function describe(s) {
  if (s.error) return t(s.error);
  if (s.ladder) return t('kLadder', { kit: s.ladder.kit.name, n: s.ladder.matched, m: s.ladder.total });
  if (!s.loci) return t('kSizes');
  const k = flagged(s).length;
  return lociText(s) + (k ? t('kCheck', { n: k }) : '') + (s.past.length ? t('edited') : '');
}
const wrong = (s) => Boolean(s.error || !s.run.ils || !s.loci);
function renderSide() {
  const plate = [el('span')];
  for (let c = 1; c <= 12; c++) plate.push(el('span', {}, String(c)));
  for (const r of 'ABCDEFGH') {
    plate.push(el('span', {}, r));
    for (let c = 1; c <= 12; c++) {
      const here = samples.filter((s) => s.well === r + c);
      if (!here.length) { plate.push(el('i')); continue; }
      const at = here.indexOf(current), names = here.map((s) => s.title || s.name).join(', '), ladder = here.some((s) => s.ladder);
      const b = el('button', { type: 'button', title: names, ariaLabel: `${r + c}: ${names}`, className: here.every(wrong) ? 'bad' : ladder ? 'ladder' : '',
        onclick: () => { open(here[(at + 1) % here.length]); $('plate').querySelector('[aria-pressed=true]').focus(); } }, ladder ? 'L' : ''); // several samples in one well take turns
      b.setAttribute('aria-pressed', at >= 0);
      plate.push(b);
    }
  }
  $('plate').replaceChildren(...plate);
  $('list').replaceChildren(...samples.map((s) => {
    const b = el('button', { type: 'button', title: s.name, onclick: () => { open(s); $('list').querySelector('[aria-current=true]').focus(); } }, el('b', {}, s.well), el('span', {}, s.title || s.name), el('small', {}, describe(s)));
    b.setAttribute('aria-current', s === current);
    return el('li', { className: wrong(s) ? 'bad' : '' }, b);
  }));
  const on = $('list').querySelector('[aria-current=true]'), box = $('list'); // scroll the list only, never the page
  if (on && (on.offsetTop < box.offsetTop + box.scrollTop || on.offsetTop + on.offsetHeight > box.offsetTop + box.scrollTop + box.clientHeight)) box.scrollTop = on.offsetTop - box.offsetTop - 20;
  $('batch').hidden = !samples.length;
  $('csv').disabled = !samples.some((s) => s.loci && !s.ladder);
}

// ---------- page ----------

const DYE_NAMES = ['', 'blue', 'green', 'yellow', 'red', 'orange', 'purple'];
const ink = (c) => INK[c === 4 && current?.run?.size === 4 ? 'red' : DYE_NAMES[c]] || '#4d626a';

function render() {
  document.documentElement.lang = lang;
  document.querySelectorAll('[data-t]').forEach((e) => { e.textContent = t(e.dataset.t); });
  document.querySelectorAll('[data-ta]').forEach((e) => { e.ariaLabel = t(e.dataset.ta); if (e.tagName === 'BUTTON') e.title = e.ariaLabel; });
  $('lang').textContent = t('other');
  feedback($('feedback'), { ...TOOL, lang });
  $('lang').lang = lang === 'nl' ? 'en' : 'nl';
  $('status').textContent = status();
  for (const id of ['limits', 'whys']) $(id).replaceChildren(...TEXT[lang][id].map((x) => el('li', {}, x)));
  $('keys').replaceChildren(...TEXT[lang].keys.map(([k, x]) => el('li', {}, el('kbd', {}, k), ' ' + x)));
  $('sources').replaceChildren(...TEXT[lang].sources.map(([x, href]) => el('li', {}, el('a', { href, target: '_blank', rel: 'noopener noreferrer' }, x))));
  renderUpdate();
  renderSide();
  $('start').hidden = Boolean(current);
  $('work').hidden = !current;
  if (!current) return demo();
  const s = current, usable = Boolean(s.run);
  $('name').textContent = s.title && s.title !== s.name ? `${s.title} (${s.name})` : s.name;
  $('summary').className = s.error ? 'bad' : 'dim';
  $('summary').textContent = s.error ? t(s.error) : !s.run.ils ? t('sScan') : s.ladder ? t('sLadder', { kit: s.ladder.kit.name, n: s.ladder.matched, m: s.ladder.total })
    : s.loci ? t('sSample', { n: lociText(s, 'sEmpty'), kit: s.from.ladder.kit.name, ladder: s.from.title }) : t('sSizes');
  $('notes').replaceChildren(...(usable ? notes(s) : []).map((x) => el('li', {}, x)));
  for (const id of ['axis', 'stage', 'read', 'edit', 'split', 'panel', 'png']) $(id).hidden = !usable;
  if (!usable) return;
  renderDyes();
  renderPanel();
  showPicked();
}
/** What is wrong with the whole file, worst first. */
function notes(s) {
  const out = [], { ils } = s.run;
  if (!ils) return [t('nIls')];
  if (ils.found < ils.range) out.push(t('nIlsPart', { n: ils.found, m: ils.range }));
  if (ils.worst > 1) out.push(t('nIlsOff', { d: num(ils.worst) }));
  if (!s.loci) return [...out, t('nLadder')];
  if (s.from && s.fit > 0.35 && filled(s).length > 3) out.push(t('nFit', { d: num(s.fit, 2) }));
  if (s.from && s.from.file.run !== s.file.run && s.from.file.run && s.file.run) out.push(t('nRun'));
  const gaps = s.loci.filter((l) => l.flags.includes('gaps') || l.flags.includes('noladder')).map((l) => l.name);
  if (gaps.length) out.push(t('nGaps', { loci: gaps.join(', ') }));
  return out;
}
function renderDyes() {
  $('dyes').hidden = tab === 1;
  $('dyes').replaceChildren(...current.run.dyes.map((c) => {
    const b = el('button', { type: 'button', onclick: () => {
      if (hidden.has(c)) hidden.delete(c); else if (current.run.dyes.filter((d) => !hidden.has(d)).length > 1) hidden.add(c);
      renderDyes(); draw(); $('dyes').children[current.run.dyes.indexOf(c)].focus();
    } }, dyeName(current, c));
    b.style.color = ink(c);
    b.setAttribute('aria-pressed', !hidden.has(c));
    return b;
  }));
}

const table = (head, rows) => el('table', {}, el('thead', {}, el('tr', {}, ...head.map((h) => el('th', { scope: 'col' }, h)))), el('tbody', {}, ...rows));
const link = (label, onclick) => el('button', { type: 'button', className: 'link', onclick }, label);
const list = (items) => { const td = el('td'); items.forEach((x, i) => td.append(...(i ? [' '] : []), x)); return td; };
function renderPanel() {
  compared = tab === 3 ? compareNow() : null;
  [0, 1, 2, 3, 4].forEach((i) => { $('t' + i).setAttribute('aria-selected', i === tab); $('t' + i).tabIndex = i === tab ? 0 : -1; $('b' + i).hidden = i !== tab; });
  const s = current, choose = (l, p) => { pick({ c: l.c, scan: p.scan }, true); };
  if (tab === 0) {
    $('allelesText').textContent = t(!s.loci ? 'noAlleles' : s.ladder ? 'rungsText' : 'allelesText');
    $('alleles').replaceChildren(...(s.loci ? [table([t('locus'), t('alleles'), t('bps'), t('heights'), ...(s.ladder ? [] : [t('notCalled')]), t('note')], s.loci.map((l) => {
      const name = el('td', { className: 'dye' }, link(l.name, () => goLocus(l)));
      name.style.setProperty('--c', ink(l.c));
      const row = el('tr', {}, name, list(l.called.map((p) => link(Str.label(p), () => choose(l, p)))), el('td', {}, l.called.map((p) => num(p.bp, s.ladder ? 1 : 2)).join(' / ')), el('td', {}, l.called.map((p) => Math.round(p.h)).join(' / ')),
        ...(s.ladder ? [] : [list(l.peaks.filter((p) => p.why).map((p) => link(`${Str.label(p)} (${t('w' + p.why)})`, () => choose(l, p))))]), el('td', { className: 'flag' }, l.flags.map((f) => t('f' + f)).join('; ')));
      row.dataset.locus = l.name;
      return row;
    }))] : []));
  }
  if (tab === 1) {
    const { ils } = s.run;
    $('sizeText').textContent = ils ? t('sizeText', { name: ils.name, n: ils.found, m: ils.range, a: ils.points[0].size, b: ils.points.at(-1).size, d: num(ils.worst, 2) }) : t('sizeNone');
    $('sizes').replaceChildren(...(ils ? [table([t('expected'), t('found'), t('height'), t('diff')], ils.points.map((p, i, all) => {
      const off = i && i < all.length - 1 ? Str.sizeAt(all.filter((q) => q !== p), p.at) - p.size : null;
      return el('tr', {}, el('td', {}, String(p.size)), el('td', {}, String(Math.round(p.at))), el('td', {}, String(Math.round(p.h))), el('td', { className: Math.abs(off) > 1 ? 'flag' : '' }, off === null ? '–' : num(off, 2)));
    }))] : []));
  }
  if (tab === 2) {
    const rows = samples.filter((x) => x.loci && !x.ladder), names = [...new Set(rows.flatMap((x) => x.loci.map((l) => l.name)))];
    $('matrixText').textContent = t(rows.length ? 'matrixText' : 'matrixNone');
    const head = table([t('locus'), ...rows.map((x) => link(x.title, () => open(x)))], names.map((n) => el('tr', {}, el('td', {}, n), ...rows.map((x) => {
      const l = x.loci.find((y) => y.name === n);
      return el('td', { className: l?.flags.length ? 'warn' : '', title: l ? l.flags.map((f) => t('f' + f)).join('; ') : '' }, l ? l.called.map(Str.label).join(', ') || '–' : '');
    }))));
    $('matrix').replaceChildren(...(rows.length ? [head] : []));
  }
  if (tab === 3) renderRefs();
  if (tab === 4) {
    const fits = samples.filter((l) => suitsSafe(l, s));
    $('ladder').replaceChildren(el('option', { value: '' }, t(fits.length ? 'ladderAuto' : 'ladderNone')), ...fits.map((l) => el('option', { value: samples.indexOf(l), selected: l === s.own }, `${l.title}${l.well ? ` (${l.well})` : ''}: ${l.ladder.kit.name}`)));
    $('ladder').disabled = !fits.length || Boolean(s.ladder);
    $('kit').replaceChildren(el('option', { value: '' }, t('kitAuto')), ...KITS.map((k) => el('option', { value: k.name, selected: k.name === kitName }, k.name)));
    $('set').replaceChildren(...Object.keys(Str.DEFAULTS).map((k) => el('label', { className: 'pick' }, el('span', {}, t('set_' + k)), el('input', { type: 'number', min: k === 'threshold' ? 30 : 0, max: 32000, step: 1, value: set[k], onchange: (e) => {
      const v = Number(e.target.value), max = /threshold|stochastic/.test(k) ? 32000 : 100;
      if (e.target.value === '' || !Number.isFinite(v)) { e.target.value = set[k]; return; }
      set[k] = Math.min(max, Math.max(k === 'threshold' ? 30 : 0, v)); // peaks below 30 RFU are not kept
      e.target.value = set[k];
      remember('set', JSON.stringify(set));
      recount();
    } }))));
  }
  if (tab !== 0) return;
  markRow();
}
const suitsSafe = (l, s) => Boolean(l.ladder && s.run && suits(l, s));
/** After a new setting: everything except the controls that have the focus. */
function recount() { evaluate(); const s = current; renderSide(); $('summary').textContent = s.loci && !s.ladder ? t('sSample', { n: lociText(s, 'sEmpty'), kit: s.from.ladder.kit.name, ladder: s.from.title }) : $('summary').textContent; $('notes').replaceChildren(...notes(s).map((x) => el('li', {}, x))); showPicked(); }

// ---------- reference profiles ----------

const LETTERS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ', letter = (i) => LETTERS[i] || String(i + 1);
const refName = (r) => (r.sample ? r.sample.title || r.sample.name : r.profile.name);
const ownFile = (r) => r.sample === current;
/** The references that are switched on, compared with the current sample; null when there is nothing to compare. */
function compareNow() {
  const s = current, use = refs.map((r, i) => ({ r, i })).filter(({ r }) => r.on && !ownFile(r));
  if (!s.loci || s.ladder || !use.length) return null;
  return { use, ...Compare.compare(s.loci, s.run, use.map(({ r }) => (r.sample ? Compare.fromLoci(refName(r), r.sample.loci || []) : r.profile)), set) };
}
const whyNot = (a) => (a.state === 'absent' ? t('refAbsent') : `${t(a.state === 'low' ? 'wbelow' : 'w' + a.why)}, ${Math.round(a.h)} RFU`);
function sumText(x) {
  if (!x.loci) return t('refNothing');
  const missing = x.filtered + x.low + x.absent, parts = [['refSumFiltered', x.filtered], ['refSumLow', x.low], ['refSumAbsent', x.absent]].filter(([, n]) => n).map(([k, n]) => t(k, { n }));
  return t('refSum', { full: x.full, loci: x.loci }) + (missing ? ' ' + t('refSumMissing', { n: missing, m: x.alleles, how: parts.join(', ') }) : '');
}
function renderRefs() {
  const s = current, free = samples.filter((x) => x.loci && !x.ladder && !refs.some((r) => r.sample === x));
  $('refSample').replaceChildren(el('option', { value: '' }, t('refSample')), ...free.map((x) => el('option', { value: samples.indexOf(x) }, x.title || x.name)));
  $('refSample').disabled = !free.length;
  $('refText').textContent = t(!s.loci ? 'noAlleles' : s.ladder ? 'refLadder' : refs.length ? 'refText' : 'refNone');
  $('refs').replaceChildren(...refs.map((r, i) => {
    const k = compared ? compared.use.findIndex((u) => u.i === i) : -1, unread = r.profile?.unread || [];
    const box = el('input', { type: 'checkbox', checked: r.on, onchange: (e) => { r.on = e.target.checked; renderPanel(); draw(); $('refs').querySelectorAll('input')[i].focus(); } });
    return el('li', {}, el('b', {}, letter(i)), el('label', { className: 'check' }, box, refName(r)), link(t('refRemove'), () => { refs.splice(i, 1); renderPanel(); draw(); $('refType').focus(); }),
      ...(ownFile(r) ? [el('p', { className: 'dim' }, t('refSame'))] : k >= 0 ? [el('p', {}, sumText(compared.sums[k]))] : []), ...(unread.length ? [el('p', { className: 'flag' }, t('refUnread', { list: unread.join(', ') }))] : []));
  }));
  $('refTable').hidden = !compared;
  if (!compared) return;
  const choose = (row, a) => pick({ c: row.c, scan: a.scan }, true);
  $('compared').replaceChildren(table([t('locus'), t('refTrace'), ...compared.use.map(({ r, i }) => `${letter(i)}: ${refName(r)}`), t('refExtra'), t('note')], compared.rows.map((row) => {
    const name = el('td', { className: 'dye' }, link(row.name, () => goLocus(s.loci.find((l) => l.name === row.name))));
    name.style.setProperty('--c', ink(row.c));
    const tr = el('tr', {}, name, el('td', {}, row.called.map(Str.label).join('  ') || '–'), ...row.cells.map((x) => {
      if (!x) return el('td', { className: 'off' }, t('refSkip'));
      const td = el('td');
      x.list.forEach((a, n) => td.append(...(n ? ['  '] : []), a.state === 'seen' ? a.name : el('span', { className: 'miss' }, a.scan < 0 ? `${a.name} (${whyNot(a)})` : link(`${a.name} (${whyNot(a)})`, () => choose(row, a)))));
      return td;
    }), el('td', {}, row.extra.map(Str.label).join('  ')), el('td', { className: 'flag' }, row.dropout ? t('refDropout') : ''));
    tr.dataset.locus = row.name;
    return tr;
  })));
  markRow();
}
function saveComparison() {
  const head = [t('locus'), t('refTrace'), ...compared.use.map(({ r, i }) => `${letter(i)}: ${refName(r)}`), t('refExtra'), t('note')];
  saveTable('str_comparison.csv', [head, ...compared.rows.map((r) => [r.name, r.called.map(Str.label).join(' '), ...r.cells.map((x) => (x ? x.list.map((a) => (a.state === 'seen' ? a.name : `${a.name} (${whyNot(a)})`)).join(' ') : t('refSkip'))), r.extra.map(Str.label).join(' '), r.dropout ? t('refDropout') : ''])]);
}
function addTyped() {
  const found = Compare.read($('refInput').value, $('refName').value.trim() || t('refDefault', { n: refs.length + 1 }));
  if (!found.length) { $('refError').textContent = t('refBad'); return; }
  refs.push(...found.map((profile) => ({ on: true, profile })));
  $('refDialog').close();
  renderPanel();
  draw();
}

// ---------- chosen peak ----------

const inLocus = (p) => current.loci?.find((l) => l.c === p.c && l.peaks.some((q) => q.scan === p.scan));
function info() {
  if (!picked) return null;
  const l = inLocus(picked), p = l?.peaks.find((q) => q.scan === picked.scan) || (picked.c === current.run.size ? current.run.ils?.points : current.run.peaks[picked.c])?.find((q) => q.scan === picked.scan);
  return p && { l, p };
}
function pick(p, show) {
  picked = p;
  const x = current.axis[p.scan], w = view.to - view.from;
  if (hidden.has(p.c)) { hidden.delete(p.c); renderDyes(); }
  if (show && w > 60 && current.run.ils) { view.from = x - 20; view.to = x + 20; } else if (x < view.from || x > view.to) { view.from = x - w / 2; view.to = x + w / 2; }
  showPicked();
}
function showPicked() {
  const i = info(), s = current;
  let text = t('readHint');
  if (i) {
    const h = Math.round(i.p.h), { l, p } = i;
    if (picked.c === s.run.size) text = t('readFragment', { s: p.size, bp: Math.round(p.at), h });
    else if (l) text = t('readPeak', { locus: l.name + ', ', a: Str.label(p), bp: num(p.bp, 2), h }) + (p.why ? t('readNot', { why: t('w' + p.why) }) : p.manual ? t('readManual') : '');
    else if (p.bp) text = t('readPlain', { bp: num(p.bp, 2), h }) + (s.loci ? t('readNot', { why: t(p.h < set.threshold ? 'wbelow' : 'woutside') }) : '');
    else text = t('readScan', { bp: p.scan, h });
  }
  $('read').textContent = text;
  const can = Boolean(i?.l) && !s.ladder;
  $('toggle').disabled = !can;
  $('toggle').textContent = t(can && i.p.why ? 'keep' : 'drop');
  $('undo').disabled = !s.past.length;
  const f = flagged(s), k = f.findIndex((l) => l.name === place);
  $('count').textContent = !f.length ? t('countNone') : k < 0 ? t('countAll', { n: f.length }) : t('count', { k: k + 1, n: f.length });
  $('prev').disabled = $('next').disabled = !f.length;
  markRow();
  draw();
}
function markRow() {
  const name = info()?.l?.name;
  for (const id of ['alleles', 'compared']) $(id).querySelectorAll('tbody tr').forEach((r) => r.classList.toggle('on', r.dataset.locus === name));
}
function toggle() {
  const i = info();
  if (!i?.l || current.ladder) return;
  current.past.push({ ...current.manual });
  current.manual[`${i.l.name}@${i.p.scan}`] = Boolean(i.p.why);
  changed();
}
function undo() {
  if (!current?.past?.length) return;
  current.manual = current.past.pop();
  changed();
}
function changed() { current.dirty = current.past.length > 0; evaluate([current]); renderSide(); renderPanel(); showPicked(); }

let place = ''; // the locus that is zoomed in on
function goLocus(l) {
  place = l.name;
  if (hidden.has(l.c)) { hidden.delete(l.c); renderDyes(); }
  view.from = l.from - 3; view.to = l.to + 3;
  if (info()?.l?.name !== l.name) picked = null;
  showPicked();
  const row = [...$(tab === 3 ? 'compared' : 'alleles').querySelectorAll('tr')].find((r) => r.dataset.locus === l.name);
  if (row && (tab === 0 || tab === 3)) { const b = $('b' + tab); if (row.offsetTop < b.scrollTop || row.offsetTop + 40 > b.scrollTop + b.clientHeight) b.scrollTop = row.offsetTop - 60; }
}
function stepFlag(d) {
  const f = flagged(current);
  if (!f.length) return;
  if (tab === 1) setTab(0);
  const k = f.findIndex((l) => l.name === place);
  goLocus(f[k < 0 ? (d > 0 ? 0 : f.length - 1) : (k + d + f.length) % f.length]);
}
/** The previous or next peak above the threshold in the same colour. */
function step(d) {
  const c = picked ? picked.c : rows()[0], all = c === current.run.size ? current.run.ils?.points || [] : current.run.peaks[c].filter((p) => p.h >= set.threshold && (p.bp || !current.run.ils));
  const from = picked ? picked.scan : d > 0 ? current.axis.findIndex((x) => x >= view.from) : current.axis.findIndex((x) => x > view.to);
  const next = d > 0 ? all.find((p) => p.scan > from) : all.findLast((p) => p.scan < from);
  if (next) pick({ c, scan: next.scan });
}
function otherDye(d) {
  const r = rows(), c = r[Math.min(r.length - 1, Math.max(0, (picked ? r.indexOf(picked.c) : -1) + d))];
  if (tab === 1) return;
  const x = picked ? picked.scan : current.axis.findIndex((v) => v >= (view.from + view.to) / 2), all = current.run.peaks[c].filter((p) => p.h >= set.threshold && (p.bp || !current.run.ils));
  if (all.length) pick({ c, scan: all.reduce((a, b) => (Math.abs(b.scan - x) < Math.abs(a.scan - x) ? b : a)).scan });
}

// ---------- drawing ----------

const BAR = 19, LABELS = 40, ROW = 96, MARKS = 18, SIDE = 62; // SIDE: room on the left for the name of the colour
const rows = () => (tab === 1 ? [current.run.size] : current.run.dyes.filter((c) => !hidden.has(c)));
function sharpCanvas(cv, w, h, scale = devicePixelRatio || 1) {
  cv.width = Math.round(w * scale); cv.height = Math.round(h * scale);
  const ctx = cv.getContext('2d');
  ctx.setTransform(scale, 0, 0, scale, 0, 0);
  ctx.clearRect(0, 0, w, h);
  return ctx;
}
let waiting = 0;
function draw() { cancelAnimationFrame(waiting); waiting = requestAnimationFrame(paint); }
function clampView() {
  const [a, b] = bounds(), least = current.run.ils ? 6 : 100, w = Math.min(b - a, Math.max(least, view.to - view.from));
  const mid = Math.min(b - w / 2, Math.max(a + w / 2, (view.from + view.to) / 2));
  view.from = mid - w / 2; view.to = mid + w / 2;
}
function paint() {
  if (!current?.run || !$('stage').clientWidth) return;
  clampView();
  const r = rows(), w = $('stage').clientWidth, h = Math.max($('stage').clientHeight - 1, r.length * (ROW + (compared ? 2 * MARKS : 0)));
  $('trace').style.height = h + 'px';
  drawAxis(sharpCanvas($('axis'), $('stage').clientWidth, 24), w);
  const ctx = sharpCanvas($('trace'), w, h);
  r.forEach((c, i) => { ctx.save(); ctx.translate(0, (i * h) / r.length); drawRow(ctx, current, c, w, h / r.length, view); ctx.restore(); });
}
function ticks(from, to, w) {
  const rough = ((to - from) * 80) / w, p = 10 ** Math.floor(Math.log10(rough)), gap = [1, 2, 5, 10].map((k) => k * p).find((g) => g >= rough), out = [];
  for (let v = Math.ceil(from / gap) * gap; v <= to; v += gap) out.push(v);
  return out;
}
function drawAxis(ctx, w) {
  ctx.fillStyle = '#4d626a'; ctx.font = `13px ${DIN}`; ctx.textAlign = 'center';
  for (const v of ticks(view.from, view.to, w)) {
    const x = SIDE + ((v - view.from) / (view.to - view.from)) * (w - SIDE);
    if (x < 14 || x > w - 40) continue;
    ctx.fillText(String(Math.round(v * 10) / 10), x, 15); ctx.fillRect(x, 19, 1, 5);
  }
  ctx.textAlign = 'right'; ctx.fillText(current.run.ils ? 'bp' : 'scan', w - 4, 15);
}
/** First scan at or past a place on the axis. */
function scanFrom(axis, v) { let lo = 0, hi = axis.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (axis[m] < v) lo = m + 1; else hi = m; } return lo; }

function drawRow(ctx, s, c, w, h, v, part = 1) {
  const y = s.run.flat[c], X = (bp) => SIDE + ((bp - v.from) / (v.to - v.from)) * (w - SIDE), colour = ink(c), size = c === s.run.size, base = h - LABELS, marks = s === current && !size ? compared : null, plot = base - BAR - 6 - (marks ? MARKS : 0);
  const a = Math.max(0, scanFrom(s.axis, v.from) - 1), b = Math.min(y.length - 1, scanFrom(s.axis, v.to) + 1);
  let max = 0;
  for (let i = a; i <= b; i++) if (y[i] > max) max = y[i];
  const top = Math.max(max * 1.06, size ? 200 : set.threshold * 2), Y = (val) => base - Math.max(0, val / top) * plot;
  ctx.fillStyle = '#e4ecec';
  for (const g of ticks(v.from, v.to, w)) ctx.fillRect(X(g), BAR + 2, 1, base - BAR - 2);
  // locus bars
  const loci = size ? [] : (s.loci || []).filter((l) => l.c === c && l.to > v.from && l.from < v.to);
  ctx.font = `600 13px ${DIN}`; ctx.textAlign = 'center';
  for (const l of loci) {
    const x0 = Math.max(SIDE, X(l.from)), x1 = Math.min(w, X(l.to)), warn = flagged(s).includes(l);
    ctx.fillStyle = warn ? '#fbdca6' : '#d3e5e3'; ctx.fillRect(x0 + 1, 1, Math.max(1, x1 - x0 - 2), BAR - 2);
    ctx.fillStyle = warn ? '#6d3b00' : '#13262c';
    const room = x1 - x0 - 6;
    ctx.font = `600 13px ${DIN}`;
    if (ctx.measureText(l.name).width > room) ctx.font = `600 10.5px ${DIN}`;
    if (ctx.measureText(l.name).width < room + 5) ctx.fillText(l.name, (x0 + x1) / 2, 14.5);
  }
  // threshold
  if (!size && Y(set.threshold) > BAR + 4) { ctx.strokeStyle = '#8fa3a8'; ctx.lineWidth = 1; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(SIDE, Y(set.threshold)); ctx.lineTo(w, Y(set.threshold)); ctx.stroke(); ctx.setLineDash([]); }
  const mine = s === current ? info() : null;
  if (mine && picked.c === c) { ctx.fillStyle = '#c5e2e6'; ctx.fillRect(X(s.axis[picked.scan]) - 5, BAR, 10, base - BAR); }
  if (marks) drawMarks(ctx, marks.rows.filter((q) => loci.some((l) => l.name === q.name)), marks.use, X, w, base);
  // trace
  ctx.save(); ctx.beginPath(); ctx.rect(SIDE, BAR, (w - SIDE) * part, base - BAR + 1); ctx.clip();
  ctx.strokeStyle = colour; ctx.lineWidth = 1.5; ctx.lineJoin = 'round'; ctx.beginPath();
  for (let i = a; i <= b; i++) ctx.lineTo(X(s.axis[i]), Y(y[i]));
  ctx.stroke(); ctx.restore();
  ctx.fillStyle = '#cbd6d8'; ctx.fillRect(SIDE, base, w - SIDE, 1);
  // colour name and scale
  ctx.textAlign = 'left'; ctx.font = `600 13px ${DIN}`;
  ctx.fillStyle = colour; ctx.fillText(dyeName(s, c), 0, BAR + 14);
  ctx.fillStyle = '#4d626a'; ctx.font = `12px ${DIN}`; ctx.fillText(String(Math.round(max)), 0, BAR + 30); ctx.fillText('RFU', 0, BAR + 43);
  // names below the peaks
  const near = (v.to - v.from) / w < 0.13;
  const names = size ? (s.run.ils?.points || []).map((p) => ({ x: X(p.size), text: String(p.size), scan: p.scan }))
    : loci.flatMap((l) => l.peaks.filter((p) => !p.why || near).map((p) => ({ x: X(p.bp), text: p.why ? t('w' + p.why) : Str.label(p), sub: near && !p.why ? String(Math.round(p.h)) : '', dim: Boolean(p.why), odd: !p.known || p.manual, scan: p.scan })));
  drawNames(ctx, names.filter((n) => n.x > SIDE - 3 && n.x < SIDE + (w - SIDE) * part + 5).sort((p, q) => p.dim - q.dim || p.x - q.x), base, w, colour, s.ladder || size, c);
}
/** The letter of a reference where its alleles should be, amber when the trace does not show that allele. */
function drawMarks(ctx, found, use, X, w, base) {
  const at = new Map();
  for (const q of found) q.cells.forEach((x, k) => x?.list.forEach((a) => {
    if (a.bp === null) return;
    const id = `${q.name} ${a.name}`, m = at.get(id) || { x: X(a.bp), text: '', miss: a.state !== 'seen' };
    m.text += letter(use[k].i);
    at.set(id, m);
  }));
  let end = -Infinity;
  ctx.font = `600 12px ${DIN}`; ctx.textAlign = 'center';
  for (const m of [...at.values()].filter((v) => v.x > SIDE && v.x < w).sort((a, b) => a.x - b.x)) {
    ctx.fillStyle = m.miss ? '#f2a93b' : '#b5c3c6'; ctx.fillRect(m.x - 0.5, BAR + MARKS - 2, m.miss ? 1.5 : 1, m.miss ? base - BAR - MARKS + 2 : 5);
    const half = ctx.measureText(m.text).width / 2 + 2;
    if (m.x - half < end) continue; // zooming in shows the rest
    if (m.miss) { ctx.fillStyle = '#fdeccb'; ctx.fillRect(m.x - half, BAR + 2, 2 * half, 14); }
    ctx.fillStyle = m.miss ? '#8a4b00' : '#13262c'; ctx.fillText(m.text, m.x, BAR + 13);
    end = m.x + half;
  }
}
/** Labels in two lines; in a crowded ladder the ones that do not fit are left out, in a sample they move aside. */
function drawNames(ctx, names, base, w, colour, crowded, c) {
  const taken = [[], []];
  ctx.textAlign = 'center';
  for (const n of names) {
    ctx.font = `600 14px ${DIN}`;
    const text = n.dim ? n.text : n.sub ? `${n.text}  ${n.sub}` : n.text;
    if (n.dim) ctx.font = `12px ${DIN}`;
    const half = ctx.measureText(text).width / 2 + 4, free = (lane, x) => taken[lane].every(([p, q]) => x + half <= p || x - half >= q), home = Math.min(w - half, Math.max(half, n.x));
    let x = home, lane = [0, 1].find((l) => free(l, home));
    if (lane === undefined) {
      if (crowded || n.dim) continue;
      for (let d = 2; lane === undefined && d < 90; d += 2) for (const s of [d, -d]) { const at = Math.min(w - half, Math.max(half, home + s)); lane = [0, 1].find((l) => free(l, at)); if (lane !== undefined) { x = at; break; } }
      if (lane === undefined) continue;
    }
    taken[lane].push([x - half, x + half]);
    const y = base + 4 + lane * 18;
    ctx.strokeStyle = n.dim ? '#b5c3c6' : colour; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(n.x, base); ctx.lineTo(x, y); ctx.stroke();
    if (!n.dim) { ctx.fillStyle = n.odd ? '#fdeccb' : '#fff'; ctx.fillRect(x - half + 1, y, 2 * half - 2, 16); ctx.strokeRect(x - half + 1.5, y + 0.5, 2 * half - 3, 16); }
    if (picked && picked.c === c && picked.scan === n.scan) { ctx.fillStyle = '#c5e2e6'; ctx.fillRect(x - half + 2, y + 1, 2 * half - 4, 15); }
    ctx.fillStyle = n.dim ? '#4d626a' : '#13262c';
    ctx.fillText(text, x, y + 13);
  }
}
/** The view as it is on the screen, without the name of the file. */
function savePicture() {
  const r = rows(), w = $('stage').clientWidth, h = $('trace').clientHeight, cv = el('canvas'), ctx = sharpCanvas(cv, w + 32, h + 48, 2);
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, w + 32, h + 48);
  ctx.translate(16, 12); drawAxis(ctx, w); ctx.translate(0, 24);
  r.forEach((c, i) => { ctx.save(); ctx.translate(0, (i * h) / r.length); drawRow(ctx, current, c, w, h / r.length, view); ctx.restore(); });
  cv.toBlob((blob) => download('str_profile.png', [blob]));
}

const width = () => $('stage').clientWidth - SIDE;
const pan = (px) => { const d = (px * (view.to - view.from)) / width(); view.from += d; view.to += d; draw(); };
function zoom(f, px) {
  const x = px === undefined && picked ? Math.min(width(), Math.max(0, ((current.axis[picked.scan] - view.from) / (view.to - view.from)) * width())) : px ?? width() / 2;
  const at = view.from + (x / width()) * (view.to - view.from);
  clampView();
  view.from = at - (at - view.from) * f; view.to = at + (view.to - at) * f;
  draw();
}
function showAll() { [view.from, view.to] = whole(); place = ''; showPicked(); }

let drag = null;
const cv = $('trace');
const along = (e) => Math.max(0, e.offsetX - SIDE);
function under(e) {
  const r = rows(), h = cv.clientHeight / r.length, i = Math.min(r.length - 1, Math.max(0, Math.floor(e.offsetY / h)));
  return { c: r[i], y: e.offsetY - i * h, v: view.from + (along(e) / width()) * (view.to - view.from) };
}
cv.addEventListener('pointerdown', (e) => { cv.setPointerCapture(e.pointerId); drag = { x: e.offsetX, from: e.offsetX }; });
cv.addEventListener('pointermove', (e) => {
  if (drag) { if (drag.moved || Math.abs(e.offsetX - drag.from) > 4) { drag.moved = true; pan(drag.x - e.offsetX); drag.x = e.offsetX; } return; }
  const u = under(e);
  cv.style.cursor = u.y < BAR && current.loci && tab !== 1 ? 'pointer' : '';
});
cv.addEventListener('pointerup', (e) => {
  const d = drag;
  drag = null;
  if (!d || d.moved) return;
  const { c, y, v } = under(e), run = current.run;
  if (y < BAR && tab !== 1) {
    const l = current.loci?.find((x) => x.c === c && v > x.from && v < x.to);
    if (l) return place === l.name ? showAll() : goLocus(l);
  }
  const reach = (14 * (view.to - view.from)) / width();
  const near = (c === run.size ? run.ils?.points || [] : run.peaks[c]).filter((p) => Math.abs(current.axis[p.scan] - v) < reach && p.h >= Math.min(60, set.threshold));
  if (near.length) pick({ c, scan: near.reduce((a, b) => (b.h * (1 - Math.abs(current.axis[b.scan] - v) / reach) > a.h * (1 - Math.abs(current.axis[a.scan] - v) / reach) ? b : a)).scan }); // the highest close by
  else { picked = null; showPicked(); }
});
cv.addEventListener('pointercancel', () => { drag = null; });
cv.addEventListener('wheel', (e) => {
  if (e.ctrlKey) { e.preventDefault(); zoom(e.deltaY > 0 ? 1.25 : 0.8, along(e)); } else if (e.shiftKey || e.deltaX) { e.preventDefault(); pan(e.deltaX || e.deltaY); }
}, { passive: false });
cv.addEventListener('keydown', (e) => {
  const act = { ArrowLeft: () => (e.shiftKey ? pan(-width() / 2) : step(-1)), ArrowRight: () => (e.shiftKey ? pan(width() / 2) : step(1)), ArrowUp: () => otherDye(-1), ArrowDown: () => otherDye(1),
    '+': () => zoom(0.67), '=': () => zoom(0.67), '-': () => zoom(1.5), Home: showAll, Enter: toggle }[e.key];
  if (act && !e.ctrlKey && !e.metaKey && !e.altKey) { e.preventDefault(); act(); }
});
new ResizeObserver(draw).observe($('stage'));

// ---------- start screen: a part of the invented example, drawn as the run comes in ----------

let demoData = null, demoTimer = 0;
function demo() {
  cancelAnimationFrame(demoTimer);
  demoData ??= (() => {
    const [ladder, person] = Example.run().slice(0, 2).map((f) => { const s = { name: f.name, manual: {}, past: [] }; read(s, f.bytes); return s; });
    person.loci = Str.call(person.run, ladder.ladder); person.from = ladder;
    return person;
  })();
  const begin = performance.now(), still = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const frame = (now) => {
    const box = $('demo');
    if (current || !box.clientWidth) return;
    const w = box.clientWidth, part = still ? 1 : Math.min(1, Math.max(0, (now - begin - 300) / 1800));
    drawRow(sharpCanvas(box, w, box.clientHeight), demoData, 1, w, box.clientHeight, { from: 88, to: w < 600 ? 215 : 380 }, part);
    if (part < 1) demoTimer = requestAnimationFrame(frame);
  };
  demoTimer = requestAnimationFrame(frame);
}
let demoWidth = 0;
new ResizeObserver(() => { if (!current && $('demo').clientWidth !== demoWidth) { demoWidth = $('demo').clientWidth; demo(); } }).observe($('demo'));

// ---------- buttons ----------

$('left').onclick = () => pan(-width() * 0.8);
$('right').onclick = () => pan(width() * 0.8);
$('in').onclick = () => zoom(0.67);
$('out').onclick = () => zoom(1.5);
$('all').onclick = showAll;
$('prev').onclick = () => stepFlag(-1);
$('next').onclick = () => stepFlag(1);
$('toggle').onclick = toggle;
$('undo').onclick = undo;
const setTab = (i) => { const swap = (tab === 1) !== (i === 1); tab = i; if (swap) { picked = null; showAll(); } renderDyes(); renderPanel(); showPicked(); };
[0, 1, 2, 3, 4].forEach((i) => {
  $('t' + i).onclick = () => setTab(i);
  $('t' + i).onkeydown = (e) => { const d = { ArrowRight: 1, ArrowLeft: 4 }[e.key]; if (d) { setTab((i + d) % 5); $('t' + tab).focus(); } };
});
$('ladder').onchange = (e) => { current.own = e.target.value === '' ? null : samples[e.target.value]; evaluate([current]); render(); };
$('kit').onchange = (e) => { kitName = e.target.value; samples.forEach((s) => { if (s.run) findLadder(s); }); evaluate(); render(); };
$('reset').onclick = () => { set = { ...Str.DEFAULTS }; remember('set', '{}'); evaluate(); render(); };
$('refType').onclick = () => { $('refForm').reset(); $('refError').textContent = ''; $('refDialog').showModal(); };
$('refCancel').onclick = () => $('refDialog').close();
$('refInput').oninput = seal; // a profile is private, also when someone types it
$('refFile').onchange = async (e) => {
  const file = e.target.files[0];
  e.target.value = '';
  if (!file) return;
  seal();
  const bytes = await file.arrayBuffer();
  try { $('refInput').value = new TextDecoder('utf-8', { fatal: true }).decode(bytes); } catch { $('refInput').value = new TextDecoder('windows-1252').decode(bytes); }
  $('refName').value ||= file.name.replace(/\.\w+$/, '');
};
$('refForm').onsubmit = (e) => { e.preventDefault(); addTyped(); };
$('refSample').onchange = (e) => { if (e.target.value === '') return; refs.push({ on: true, sample: samples[e.target.value] }); renderPanel(); draw(); $('refSample').focus(); };
$('refCsv').onclick = saveComparison;
$('png').onclick = savePicture;
$('csv').onclick = saveCsv;
addEventListener('keydown', (e) => {
  if (e.key.toLowerCase() === 'z' && (e.ctrlKey || e.metaKey) && !e.shiftKey && !e.target.closest('input') && current?.past?.length) { e.preventDefault(); undo(); }
});

/** Height of the lower panel, in percent of the window. */
function setPanel(pct) {
  const p = Math.min(70, Math.max(15, pct));
  document.documentElement.style.setProperty('--panel', p + '%');
  $('split').setAttribute('aria-valuenow', Math.round(p));
  remember('panel', p);
}
setPanel(Number(recall('panel')) || 24);
$('split').onpointerdown = (e) => { e.preventDefault(); $('split').focus(); $('split').setPointerCapture(e.pointerId); };
$('split').onpointermove = (e) => { if ($('split').hasPointerCapture(e.pointerId)) setPanel(100 * (1 - e.clientY / innerHeight)); };
$('split').onkeydown = (e) => { const d = { ArrowUp: 4, ArrowDown: -4 }[e.key]; if (d) { e.preventDefault(); setPanel(Number($('split').getAttribute('aria-valuenow')) + d); } };
addEventListener('beforeunload', (e) => { if (samples.some((s) => s.dirty)) e.preventDefault(); });

$('clear').onclick = () => { // loading the page again empties everything and allows the update check again
  if (samples.some((s) => s.dirty) && !confirm(t('sureClear'))) return;
  samples.forEach((s) => { s.dirty = false; });
  location.reload();
};
$('help').onclick = () => $('about').showModal();
$('example').onclick = async () => {
  await add(Example.run().map((f) => new File([f.bytes], f.name, { lastModified: 0 })));
  if (refs.length) return;
  refs = [{ on: true, sample: samples.find((s) => s.title === 'Person 1') }, ...Compare.read(Example.profile('Person 2', Example.TWO)), ...Compare.read(Example.profile('Person 3', Example.THREE))].map((r) => (r.sample ? r : { on: true, profile: r }));
  render();
};
const ours = (files) => files.filter((f) => /\.(fsa|hid)$/i.test(f.name)); // a folder also holds reports and such
const addFolder = (files) => { const l = ours(files); if (l.length) add(l); else setStatus(() => t('noFiles')); };
$('folder').onchange = (e) => { const files = [...e.target.files]; e.target.value = ''; seal(); addFolder(files); };
async function filesInEntry(entry) {
  if (entry.isFile) return [await new Promise((ok, no) => entry.file(ok, no))];
  const reader = entry.createReader(), inside = [];
  for (let part; (part = await new Promise((ok, no) => reader.readEntries(ok, no))).length;) inside.push(...part); // comes in portions of 100
  return (await Promise.all(inside.map(filesInEntry))).flat();
}
async function filesInHandle(handle) {
  if (handle.kind === 'file') return [await handle.getFile()];
  const files = [];
  for await (const h of handle.values()) files.push(...await filesInHandle(h));
  return files;
}
async function dropped(data) {
  seal();
  // Read everything now: the drop is empty after the first await. Chrome and Edge refuse entries on a page
  // opened from disk, so handles go first; Firefox and Safari only have entries.
  const plain = [...data.files], items = [...data.items].filter((i) => i.kind === 'file'), entries = items.map((i) => i.webkitGetAsEntry?.()).filter(Boolean);
  if (!entries.some((e) => e.isDirectory)) return plain.length && add(plain);
  const handles = items[0].getAsFileSystemHandle ? items.map((i) => i.getAsFileSystemHandle()) : null;
  addFolder((await (handles ? Promise.all(handles).then((all) => Promise.all(all.map(filesInHandle))) : Promise.all(entries.map(filesInEntry)))).flat());
}
$('files').onchange = async (e) => { const files = [...e.target.files]; e.target.value = ''; seal(); await add(files); };
$('lang').onclick = () => { lang = lang === 'nl' ? 'en' : 'nl'; remember('lang', lang); render(); };
addEventListener('dragover', (e) => { e.preventDefault(); if (e.dataTransfer.types.includes('Files')) $('hint').hidden = false; });
addEventListener('dragleave', (e) => { if (!e.relatedTarget) $('hint').hidden = true; });
addEventListener('drop', (e) => { e.preventDefault(); $('hint').hidden = true; dropped(e.dataTransfer).catch(() => setStatus(() => t('noFolder'))); });
render();
startUpdates();
