const test = require('node:test'), assert = require('node:assert'), fs = require('node:fs');
const { execFileSync } = require('node:child_process');
const TOOL = require('./tool.js'), read = (f) => fs.readFileSync(`${__dirname}/${f}`, 'utf8');
require('./kits.js'); require('./str.js'); require('./example.js'); require('./text.js');

const files = Example.run(), opened = files.map((f) => Str.open(f.bytes)), runs = opened.map((f) => Str.analyse(f, KITS, STANDARDS));
const [ladderRun, personRun, mixRun, negativeRun] = runs, ladder = Str.findLadder(ladderRun, KITS);
const names = (l) => l.called.map(Str.label);

test('reads the names and channels of an .fsa file', () => {
  assert.equal(opened[1].sample, 'Person 1');
  assert.equal(opened[1].well, 'B01');
  assert.deepEqual(Object.keys(opened[1].channels), ['1', '2', '3', '4', '5', '6']);
  assert.equal(opened[1].dyes[1], '6-FAM');
});

test('finds every fragment of the size standard', () => {
  for (const r of runs) { assert.equal(r.ils.found, 26); assert.ok(r.ils.worst < 0.1); }
  assert.equal(Str.sizeAt(ladderRun.ils.points, 0), null);
  assert.ok(Math.abs(Str.sizeAt(ladderRun.ils.points, Str.scanAt(ladderRun.ils.points, 217.3)) - 217.3) < 1e-6);
});

test('recognises the ladder and only the ladder', () => {
  assert.equal(ladder.kit.name, 'GlobalFiler');
  assert.equal(ladder.matched, ladder.total);
  assert.equal(Str.findLadder(personRun, KITS), null);
  assert.equal(Str.findLadder(negativeRun, KITS), null);
});

test('calls the alleles of one person', () => {
  for (const l of Str.call(personRun, ladder)) assert.deepEqual(names(l), [...new Set((Example.ONE[l.name] || []).map(String))], l.name);
});

test('calls the alleles of a mixture and marks loci with more than two', () => {
  for (const l of Str.call(mixRun, ladder)) {
    const want = [...new Set([...(Example.ONE[l.name] || []), ...(Example.TWO[l.name] || [])].map(String))].sort();
    assert.deepEqual(names(l).sort(), want, l.name);
    assert.equal(l.flags.includes('many'), want.length > 2, l.name);
  }
});

test('calls nothing in a negative control', () => assert.ok(Str.call(negativeRun, ladder).every((l) => !l.called.length)));

test('counts or drops a peak by hand', () => {
  const at = (loci) => loci.find((l) => l.name === 'D3S1358'), first = at(Str.call(personRun, ladder)), drop = first.called[0], stutter = first.peaks.find((p) => p.why === 'stutter');
  const l = at(Str.call(personRun, ladder, Str.DEFAULTS, { [`D3S1358@${drop.scan}`]: false, [`D3S1358@${stutter.scan}`]: true }));
  assert.equal(l.peaks.find((p) => p.scan === drop.scan).why, 'manual');
  assert.ok(l.called.some((p) => p.scan === stutter.scan));
});

test('the threshold removes low peaks', () => assert.ok(Str.call(personRun, ladder, { ...Str.DEFAULTS, threshold: 5000 }).every((l) => !l.called.length)));

test('names alleles that the ladder does not have', () => {
  const rungs = [9, 10, 11].map((n) => ({ name: String(n), bp: 100.2 + 4 * (n - 9), nominal: 100 + 4 * (n - 9) }));
  assert.equal(Str.label(Str.nameOf(104.3, rungs, 4)), '10');
  assert.equal(Str.label(Str.nameOf(106.2, rungs, 4)), '10.2*');
  assert.equal(Str.label(Str.nameOf(112.2, rungs, 4)), '12*');
  assert.equal(Str.label(Str.nameOf(130, rungs, 4)), 'OL');
});

test('a spike in all colours is not an allele', () => {
  const y = {};
  for (const [c, v] of Object.entries(opened[1].channels)) y[c] = v.slice();
  const at = Math.round(Str.scanAt(personRun.ils.points, 371)); // on TPOX, among others
  for (const c of [1, 2, 3, 4, 6]) for (let i = -9; i <= 9; i++) y[c][at + i] += 700 * Math.exp(-0.5 * (i / 2.5) ** 2);
  const loci = Str.call(Str.analyse({ ...opened[1], channels: y }, KITS, STANDARDS), ladder);
  assert.ok(loci.some((l) => l.peaks.some((p) => p.why === 'spike')));
  assert.deepEqual(names(loci.find((l) => l.name === 'D2S1338')), ['19', '25']);
});

test('says why a file cannot be read', () => {
  const code = (u8) => { try { Str.open(u8); } catch (e) { return e.code; } return ''; };
  assert.equal(code(new Uint8Array(500)), 'notabif');
  assert.equal(code(files[1].bytes.slice(0, 5000)), 'truncated');
  assert.equal(code(Example.write({ sample: 'x', well: 'A1', channels: { 1: new Float64Array(10) }, dyes: [], type: '' })), 'nodata');
});

test('both languages have the same words', () => {
  assert.deepEqual(Object.keys(TEXT.nl), Object.keys(TEXT.en));
  for (const k of ['limits', 'whys', 'keys', 'sources', 'csvHead']) assert.equal(TEXT.nl[k].length, TEXT.en[k].length, k);
  const holes = (s) => (typeof s === 'string' ? (s.match(/\{\w+\}/g) || []).sort().join() : '');
  for (const k of Object.keys(TEXT.nl)) assert.equal(holes(TEXT.nl[k]), holes(TEXT.en[k]), k);
  for (const code of ['notabif', 'truncated', 'encrypted', 'sanger', 'nodata']) assert.ok(TEXT.en[code]);
});

test('every element and every text that the code asks for exists', () => {
  const html = read('index.html'), code = read('app.js') + read('update.js');
  for (const [, id] of code.matchAll(/\$\('([\w-]+)'\)/g)) assert.ok(html.includes(`id="${id}"`), id);
  for (const [, k] of (html + code).matchAll(/(?:data-ta?="|\bt\(')(\w+)["'](?! \+)/g)) assert.ok(k in TEXT.nl, k);
});

test('the build is one file that only connects to its own updates', () => {
  execFileSync(process.execPath, [`${__dirname}/build.js`]);
  const html = read(`dist/${TOOL.file}`);
  assert.match(html, /Content-Security-Policy" content="default-src 'none'.*connect-src https:\/\/raw\.githubusercontent\.com\/svgbml\/str-profile-viewer\/program\/;/);
  assert.doesNotMatch(html, /<script[^>]+src=|<link[^>]+href="(?!data:)|@import/);
  assert.match(TOOL.version, /^\d+\.\d+\.\d+$/);
});
