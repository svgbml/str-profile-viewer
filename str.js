/* Reading, sizing and allele calling of STR fragment files (.fsa and .hid). No dependencies, no network.
   Loaded as a classic script so index.html also works when opened from disk (file://).

   Steps: remove the baseline, find peaks, recognise the size standard, turn scans into base pairs with the
   Local Southern method, recognise the allelic ladder of a kit, and name the peaks of a sample after the
   ladder alleles within half a base pair. */
globalThis.Str = (() => {
  'use strict';
  const BIN = 0.5; // a peak this close to a ladder allele, in base pairs, gets its name
  const DEFAULTS = { threshold: 100, stochastic: 300, stutter: 15, forward: 5, balance: 60, pullup: 5, relative: 5 };
  /* Loci that stutter more than most, in percent of the parent peak: one repeat shorter (back), one longer (forward),
     and two bases shorter (two). Set on the NIST single-source files; a laboratory uses its own validated values. */
  const STUTTER = { D22S1045: { back: 20, forward: 10 }, SE33: { back: 18, two: 9 }, D1S1656: { two: 4 }, D12S391: { back: 17 }, DYS19: { two: 15 }, DYS392: { forward: 9 },
    DYS481: { back: 28, two: 12 }, DYS449: { back: 23 }, DYS518: { back: 23 }, DYS389II: { back: 20 }, DYS627: { back: 20 }, DYS576: { back: 18 }, DYS570: { back: 18 } };
  const latin1 = (u8) => Array.from(u8, (c) => String.fromCharCode(c)).join('');
  // The code is what the interface translates; the message is for developers.
  const fail = (code, message) => Object.assign(new Error(message), { code });
  const median = (a) => { const s = Float64Array.from(a).sort(); return s.length ? (s[(s.length - 1) >> 1] + s[s.length >> 1]) / 2 : 0; };

  // ---------- ABIF file format (big-endian, 28-byte directory entries) ----------

  const entry = (dv, u8, at) => ({ name: latin1(u8.subarray(at, at + 4)), num: dv.getInt32(at + 4), type: dv.getInt16(at + 8),
    esize: dv.getInt16(at + 10), n: dv.getInt32(at + 12), size: dv.getInt32(at + 16), at: dv.getInt32(at + 20), where: at });

  /** Tags by name. A .hid file of a 3500 also lists an encrypted copy of its data; the readable copy has a directory
      of its own, further up in the same file. That one is used, so nothing is decrypted. */
  function readAbif(u8) {
    if (u8.length < 128 || latin1(u8.subarray(0, 4)) !== 'ABIF') throw fail('notabif', 'not an ABIF file');
    const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
    const count = dv.getInt32(18), dir = dv.getInt32(26);
    if (count < 0 || dir < 0 || dir + 28 * count > u8.length) throw fail('truncated', 'file is truncated');
    let list = Array.from({ length: count }, (_, i) => entry(dv, u8, dir + 28 * i));
    if (list.some((e) => e.name === 'DATA' && e.type === 28)) list = plainDirectory(dv, u8, dir);
    const tags = new Map();
    for (const e of list) {
      const from = e.size <= 4 ? e.where + 20 : e.at;
      if (e.size < 0 || from < 0 || from + e.size > u8.length) throw fail('truncated', 'file is truncated');
      tags.set(e.name + e.num, { ...e, data: u8.subarray(from, from + e.size) });
    }
    return tags;
  }
  function plainDirectory(dv, u8, end) {
    const valid = (e) => /^[\x20-\x7e]{4}$/.test(e.name) && e.n >= 0 && e.size >= 0 && e.size < u8.length && e.esize >= 0 && e.type > 0 && e.type <= 1024 && (e.size <= 4 || (e.at >= 128 && e.at + e.size <= u8.length));
    for (let at = Math.min(end, u8.length - 28); at >= 128; at--) { // the last one is the newest
      if (u8[at] !== 68 || u8[at + 1] !== 65 || u8[at + 2] !== 84 || u8[at + 3] !== 65) continue; // DATA
      const e = entry(dv, u8, at);
      if (e.num !== 1 || e.type !== 4 || e.size !== 2 * e.n || !valid(e)) continue;
      const out = [e];
      for (let a = at - 28; a >= 128; a -= 28) { const x = entry(dv, u8, a); if (!valid(x) || x.name > out[0].name) break; out.unshift(x); }
      for (let a = at + 28; a + 28 <= u8.length; a += 28) { const x = entry(dv, u8, a), last = out.at(-1); if (!valid(x) || x.name < last.name || (x.name === last.name && x.num <= last.num)) break; out.push(x); }
      return out;
    }
    throw fail('encrypted', 'no readable copy of the data');
  }

  const int16s = (t) => { const dv = new DataView(t.data.buffer, t.data.byteOffset, t.data.byteLength); return Float64Array.from({ length: t.data.length >> 1 }, (_, i) => dv.getInt16(2 * i)); };
  const int32s = (t) => { const dv = new DataView(t.data.buffer, t.data.byteOffset, t.data.byteLength); return Array.from({ length: t.data.length >> 2 }, (_, i) => dv.getInt32(4 * i)); };
  const words = (t) => (!t ? '' : latin1(t.type === 18 ? t.data.subarray(1, 1 + t.data[0]) : t.data).replace(/\0[\s\S]*$/, '').trim());

  /** {channels: {1: data}, dyes: {1: name}, sample, well, start, model, ladder, offscale} */
  function open(u8) {
    const tags = readAbif(u8), get = (k) => tags.get(k), channels = {}, dyes = {};
    // The 310 stores its raw data before the colours are separated; the processed traces are then the ones to use.
    const old = /^310/.test(words(get('MODL1'))) && get('DATA9');
    for (let c = 1; c <= 8; c++) {
      const t = get('DATA' + (c <= 4 ? c + (old ? 8 : 0) : 100 + c + (old ? 100 : 0)));
      if (t?.type === 4 && t.n > 1000) channels[c] = int16s(t);
      dyes[c] = words(get('DyeN' + c));
    }
    if (!channels[1] || !channels[4]) throw fail(get('PBAS1') || get('PBAS2') ? 'sanger' : 'nodata', 'no fragment data');
    if (get('PBAS1') || get('PBAS2') || (get('FWO_1') && !channels[5] && get('PLOC1'))) throw fail('sanger', 'a sequencing read');
    const date = get('RUND1')?.data, time = get('RUNT1')?.data;
    const sample = words(get('SpNm1')) || words(get('SMPL1'));
    return { channels, dyes, sample, well: words(get('TUBE1')), model: words(get('MODL1')).replace(/[^\x20-\x7e]/g, ''),
      start: date && time ? Date.UTC((date[0] << 8) | date[1], date[2] - 1, date[3], time[0], time[1], time[2]) : 0,
      run: words(get('RunN1')), polymer: words(get('GTyp1')), standard: words(get('StdF1')), type: words(get('STYP1')),
      offscale: get('OfSc1')?.type === 5 ? int32s(get('OfSc1')) : [] };
  }

  // ---------- signal ----------

  function gauss(x, sigma) {
    const r = Math.ceil(4 * sigma), n = x.length, out = new Float64Array(n), k = Array.from({ length: 2 * r + 1 }, (_, i) => Math.exp(-0.5 * ((i - r) / sigma) ** 2));
    const sum = k.reduce((a, b) => a + b);
    for (let i = 0; i < n; i++) {
      let s = 0;
      for (let j = -r; j <= r; j++) s += k[j + r] * x[Math.min(n - 1, Math.max(0, i + j))];
      out[i] = s / sum;
    }
    return out;
  }
  /** Lowest (sign 1) or highest (sign -1) value in a sliding window. */
  function extreme(x, h, sign) {
    const n = x.length, out = new Float64Array(n), q = [];
    let head = 0;
    for (let i = 0; i < n + h; i++) {
      if (i < n) { while (q.length > head && sign * x[q.at(-1)] >= sign * x[i]) q.pop(); q.push(i); }
      if (i - h >= 0) { while (q[head] < i - 2 * h) head++; out[i - h] = x[q[head]]; }
    }
    return out;
  }
  /** Smoothed signal on a flat baseline: peaks are narrower than the window, the baseline is not. */
  function flatten(y, h = 60) {
    const s = gauss(y, 1), base = gauss(extreme(extreme(s, h, 1), h, -1), h / 3);
    return s.map((v, i) => v - Math.min(base[i], v));
  }

  /** Tops with their height, position between scans and prominence (depth of the deepest valley beside it). */
  function peaks(y, min) {
    const out = [], n = y.length;
    for (let i = 1; i < n - 1; i++) {
      if (!(y[i] >= min && y[i] > y[i - 1] && y[i] >= y[i + 1])) continue;
      let l = i, r = i, lo = y[i], hi = y[i];
      while (l > 0 && y[l - 1] <= y[i] && i - l < 60) lo = Math.min(lo, y[--l]);
      while (r < n - 1 && y[r + 1] <= y[i] && r - i < 60) hi = Math.min(hi, y[++r]);
      const depth = y[i] - Math.max(lo, hi);
      if (depth < Math.max(min / 3, 0.06 * y[i])) continue;
      const d = y[i - 1] - 2 * y[i] + y[i + 1], half = y[i] / 2;
      let a = i, b = i;
      while (a > 0 && y[a] > half) a--;
      while (b < n - 1 && y[b] > half) b++;
      out.push({ at: d ? i + (0.5 * (y[i - 1] - y[i + 1])) / d : i, scan: i, h: y[i], width: b - a });
    }
    return out;
  }

  // ---------- size standard ----------

  /** Best chain of peaks for the fragments of a standard: steps change slowly along a run and heights are alike. */
  function matchStandard(found, sizes) {
    const p = [...found].sort((a, b) => b.h - a.h).slice(0, 70).sort((a, b) => a.at - b.at), n = p.length, m = sizes.length;
    if (n < 5) return null;
    const best = new Map(), key = (i, j, k) => (i * n + j) * n + k; // the last two fragments: peak k, then peak j on fragment i
    let top = null;
    const tall = (a, b) => { let c = 0; const lim = 0.5 * Math.min(p[a].h, p[b].h); for (let x = a + 1; x < b; x++) if (p[x].h > lim) c++; return c; };
    const skipped = Array.from({ length: n }, (_, a) => Array.from({ length: n }, (_, b) => (b > a ? tall(a, b) : 0)));
    const byEnd = Array.from({ length: m }, () => Array.from({ length: n }, () => []));
    for (let i = 1; i < m; i++) {
      for (let j = 1; j < n; j++) {
        for (let k = 0; k < j; k++) {
          for (const back of [1, 2]) {
            if (i < back) continue;
            const slope = (p[j].at - p[k].at) / (sizes[i] - sizes[i - back]);
            if (slope < 3 || slope > 45) continue;
            const own = 1 - (back - 1) * 1.2 - 0.6 * skipped[k][j] - 0.15 * Math.log(p[j].h / p[k].h) ** 2;
            let score = own - 0.02 * i, from = null; // fragments missing at the start cost a little
            for (const s of byEnd[i - back][k]) {
              const v = s.score + own - 40 * Math.log(slope / s.slope) ** 2;
              if (v > score) { score = v; from = s; }
            }
            const id = key(i, j, k), old = best.get(id);
            if (old && old.score >= score) continue;
            const s = old || {};
            Object.assign(s, { score, slope, i, j, k, back, from });
            if (!old) { best.set(id, s); byEnd[i][j].push(s); }
            if (!top || score > top.score) top = s;
          }
        }
      }
    }
    if (!top) return null;
    const points = [];
    for (let s = top; s; s = s.from) {
      points.unshift({ size: sizes[s.i], ...p[s.j] });
      if (!s.from) points.unshift({ size: sizes[s.i - s.back], ...p[s.k] });
    }
    return { score: top.score, points };
  }

  /** The curve through three points, L = c / (m - m0) + L0 (Elder and Southern, 1983). */
  function southern([a, b, c], at) {
    const x1 = a.at, x2 = b.at, x3 = c.at, y1 = a.size, y2 = b.size, y3 = c.size;
    const k = ((y1 - y2) * (x3 - x2)) / ((y2 - y3) * (x2 - x1)); // solve (y1-y2)/(y2-y3) for the pole m0
    if (Math.abs(k - 1) < 1e-9) return y2 + ((y3 - y1) * (at - x2)) / (x3 - x1);
    const m0 = (k * x1 - x3) / (k - 1), q = ((y1 - y2) * (x1 - m0) * (x2 - m0)) / (x2 - x1), l0 = y1 - q / (x1 - m0);
    return q / (at - m0) + l0;
  }
  /** Size in base pairs: the average of the curves through the points around the peak. Null outside the standard. */
  function sizeAt(points, at) {
    const n = points.length;
    if (at < points[0].at || at > points[n - 1].at) return null;
    let i = 0;
    while (i < n - 2 && points[i + 1].at <= at) i++; // the peak lies between i and i+1
    const v = [];
    if (i > 0) v.push(southern([points[i - 1], points[i], points[i + 1]], at));
    if (i + 2 < n) v.push(southern([points[i], points[i + 1], points[i + 2]], at));
    return v.reduce((a, b) => a + b, 0) / v.length;
  }
  function scanAt(points, size) {
    let lo = points[0].at, hi = points.at(-1).at;
    for (let k = 0; k < 40; k++) { const m = (lo + hi) / 2; if (sizeAt(points, m) < size) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }

  /** Try the standards; the result holds the points and how well each one agrees with its neighbours. */
  function sizeStandard(y, names, all) {
    // The first part of a run holds off-scale primer peaks; the second half shows how high the standard really is.
    const found = peaks(y, 30), late = found.filter((p) => p.at > y.length / 2), cap = median(late.map((p) => p.h).sort((a, b) => b - a).slice(0, 13));
    const use = found.filter((p) => p.h > 0.2 * cap && p.width < 40);
    let best = null;
    for (const name of names) {
      const m = matchStandard(use, all[name]);
      if (m && (!best || m.score > best.score)) best = { ...m, name, total: all[name].length };
    }
    if (!best || best.points.length < 8) return null;
    // The 250 bp fragment of GeneScan 500 runs at another size than its length, so it takes no part.
    const points = /500/.test(best.name) && /ABI/.test(best.name) ? best.points.filter((p) => p.size !== 250) : best.points;
    const off = points.slice(1, -1).map((p, i) => Math.abs(sizeAt(points.filter((q) => q !== p), p.at) - p.size));
    const range = all[best.name].filter((s) => s >= points[0].size && s <= points.at(-1).size).length;
    return { name: best.name, points, found: best.points.length, range, worst: Math.max(...off), score: best.score };
  }

  // ---------- whole file ----------

  const sizeChannel = (file) => (file.channels[5] ? 5 : 4);
  /** Baseline-corrected channels, size standard and sized peaks. The kit limits the standards to try. */
  function analyse(file, kits, standards) {
    const ch = Object.keys(file.channels).map(Number), size = sizeChannel(file);
    const names = [...new Set(kits.filter((k) => k.size === size).flatMap((k) => k.standards))];
    const flat = Object.fromEntries(ch.map((c) => [c, flatten(file.channels[c])]));
    const ils = sizeStandard(flat[size], names, standards);
    const list = {};
    for (const c of ch) {
      if (c === size) continue;
      list[c] = peaks(flat[c], 30).map((p) => ({ ...p, c, bp: ils && sizeAt(ils.points, p.at), sat: isSaturated(file, c, p) }));
    }
    return { flat, ils, peaks: list, size, dyes: ch.filter((c) => c !== size) };
  }
  function isSaturated(file, c, p) {
    const y = file.channels[c];
    for (let s = p.scan - 3; s <= p.scan + 3; s++) if (y[s] >= 32000) return true;
    return file.offscale.some((s) => Math.abs(s - p.scan) <= 2);
  }

  // ---------- allelic ladder ----------

  /** Lay the alleles of one colour on the peaks, in order. Distances within a locus count most; between loci and
      in absolute position a kit file can be a few base pairs off. */
  function layLadder(alleles, found) {
    const h = median(found.map((p) => p.h)), p = found, n = p.length, m = alleles.length;
    const rel = p.map((x) => Math.min(1, x.h / h)), cum = [0];
    rel.forEach((r) => cum.push(cum.at(-1) + r * r));
    const S = Array.from({ length: m }, () => new Float64Array(n).fill(-Infinity)), from = Array.from({ length: m }, () => Array(n).fill(null));
    let top = [-Infinity, -1, -1];
    for (let i = 0; i < m; i++) {
      for (let j = 0; j < n; j++) {
        const off = p[j].bp - alleles[i].bp;
        if (Math.abs(off) > 14) continue;
        const own = Math.min(1, rel[j] * 2) - 0.002 * off * off;
        let best = own - i - cum[j], src = null; // missing alleles and unexplained peaks before the first one
        for (let b = 1; b <= 3 && b <= i; b++) {
          const step = alleles[i].bp - alleles[i - b].bp, w = alleles[i].locus === alleles[i - b].locus ? 0.3 / (0.35 + 0.02 * step) ** 2 : 0.03;
          for (let k = j - 1; k >= 0 && p[j].bp - p[k].bp < step + 12; k--) {
            if (S[i - b][k] === -Infinity) continue;
            const v = S[i - b][k] + own - (b - 1) - (cum[j] - cum[k + 1]) - w * (p[j].bp - p[k].bp - step) ** 2;
            if (v > best) { best = v; src = [i - b, k]; }
          }
        }
        S[i][j] = best; from[i][j] = src;
        const total = best - (m - 1 - i) - (cum[n] - cum[j + 1]);
        if (total > top[0]) top = [total, i, j];
      }
    }
    const out = Array(m).fill(null);
    for (let s = [top[1], top[2]]; s && s[0] >= 0; s = from[s[0]][s[1]]) out[s[0]] = p[s[1]];
    return { score: top[0], out };
  }

  /** Sizes of all ladder alleles in this run, or null when this is not the ladder of that kit. */
  function matchLadder(run, kit) {
    if (!run.ils || kit.size !== run.size || run.dyes.some((c) => !kit.channels.includes(c))) return null;
    const lo = run.ils.points[0].size, hi = run.ils.points.at(-1).size, loci = {};
    let score = 0, total = 0, matched = 0;
    for (const c of run.dyes) {
      const own = kit.loci.filter((l) => l[1] === c);
      if (!own.length) continue;
      const alleles = own.flatMap((l) => l[4].map(([name, bp]) => ({ locus: l[0], name, bp }))).filter((a) => a.bp > lo - 5 && a.bp < hi + 5).sort((a, b) => a.bp - b.bp);
      const range = run.peaks[c].filter((p) => p.bp && p.bp > alleles[0].bp - 14 && p.bp < alleles.at(-1).bp + 14);
      const h = median(range.map((p) => p.h).sort((a, b) => b - a).slice(0, alleles.length));
      const strong = range.filter((p) => p.h > 0.12 * h);
      total += alleles.length;
      if (strong.length < alleles.length / 2) { score -= alleles.length; continue; }
      const m = layLadder(alleles, strong);
      score += m.score;
      alleles.forEach((a, i) => {
        if (!m.out[i]) return;
        matched++;
        (loci[a.locus] ??= []).push({ name: a.name, bp: m.out[i].bp, h: m.out[i].h, nominal: a.bp });
      });
    }
    return { kit, loci, matched, total, score, share: score / total };
  }
  /** The kit whose ladder fits this run best. */
  function findLadder(run, kits) {
    const all = kits.map((k) => matchLadder(run, k)).filter(Boolean).sort((a, b) => b.score / b.total - a.score / a.total || b.total - a.total);
    return all[0] && all[0].share > 0.6 && all[0].matched > 0.85 * all[0].total ? all[0] : null;
  }

  /** How well a ladder suits a sample: the mean distance of the main peaks to the nearest ladder allele, at most 1 each.
      Runs drift, so on a full plate one ladder can fit where another is a base pair off. */
  function ladderFit(run, ladder) {
    if (!run.ils) return Infinity;
    const off = ladder.kit.loci.flatMap(([name, c]) => {
      const rungs = ladder.loci[name];
      if (!rungs) return [];
      const main = run.peaks[c].filter((p) => p.bp > rungs[0].bp - 2 && p.bp < rungs.at(-1).bp + 2 && p.h >= 60).sort((a, b) => b.h - a.h);
      return main.slice(0, 2).filter((p) => p.h > main[0].h / 3).map((p) => Math.min(1, ...rungs.map((r) => Math.abs(r.bp - p.bp))));
    });
    return off.length < 4 ? 1 : off.reduce((a, b) => a + b, 0) / off.length;
  }

  // ---------- calling ----------

  /** Length of the repeat of a locus, from the distance between whole alleles. */
  function repeatOf(rungs) {
    const whole = rungs.filter((r) => /^\d+$/.test(r.name)), d = [];
    for (let i = 1; i < whole.length; i++) d.push((whole[i].nominal - whole[i - 1].nominal) / (whole[i].name - whole[i - 1].name));
    return d.length ? Math.round(median(d)) : 0;
  }
  /** The ladder allele within half a base pair, or else a name worked out from the distance to the ladder. */
  function nameOf(bp, rungs, repeat) {
    const near = rungs.reduce((a, b) => (Math.abs(b.bp - bp) < Math.abs(a.bp - bp) ? b : a)), off = bp - near.bp;
    if (Math.abs(off) <= BIN) return { name: near.name, off, known: true };
    const m = /^(\d+)(?:\.(\d))?$/.exec(near.name);
    if (!m || repeat < 2 || rungs.length < 2) return { name: '', off, known: false };
    // Fragments do not run exactly one base pair apart per base, so measure with the neighbouring ladder alleles.
    const i = rungs.indexOf(near), other = rungs[i + (off > 0 ? 1 : -1)] || rungs[i + (off > 0 ? -1 : 1)];
    const bases = (off * (other.nominal - near.nominal)) / (other.bp - near.bp), n = Math.round(bases);
    const outside = bp < rungs[0].bp || bp > rungs.at(-1).bp;
    if (Math.abs(bases - n) > 0.4 || !n || (outside && Math.abs(n) > 2 * repeat)) return { name: '', off, known: false };
    const total = m[1] * repeat + Number(m[2] || 0) + n, whole = Math.floor(total / repeat), rest = total - whole * repeat;
    return { name: total < repeat ? '' : rest ? `${whole}.${rest}` : String(whole), off: bases - n, known: false };
  }

  /** Name the peaks of a sample. Every peak in a locus is returned, with the reason when it is not called. */
  function call(run, ladder, set = DEFAULTS, manual = {}) {
    const out = [];
    for (const [name, c, from, to] of ladder.kit.loci) {
      const rungs = ladder.loci[name];
      if (!rungs?.length) { out.push({ name, c, from, to, rungs: [], peaks: [], called: [], flags: ['noladder'] }); continue; }
      const whole = ladder.kit.loci.find((l) => l[0] === name)[4].length;
      const repeat = repeatOf(rungs), first = rungs[0], last = rungs.at(-1), step = Math.max(repeat, 2);
      // Two loci in one colour can lie close together; the border is then halfway between their ladder alleles.
      const next = ladder.kit.loci.filter((l) => l[1] === c && l[0] !== name && ladder.loci[l[0]]).map((l) => ladder.loci[l[0]]);
      const below = Math.max(-Infinity, ...next.map((r) => r.at(-1).bp).filter((b) => b < first.bp)), above = Math.min(Infinity, ...next.map((r) => r[0].bp).filter((b) => b > last.bp));
      const lo = Math.max((below + first.bp) / 2, Math.min(from + first.bp - first.nominal, first.bp - step - 0.5));
      const hi = Math.min((above + last.bp) / 2, Math.max(to + last.bp - last.nominal, last.bp + step + 0.5));
      const all = run.peaks[c].filter((p) => p.bp && p.bp > lo && p.bp < hi && p.h >= set.threshold / 2);
      const list = all.filter((p) => p.h >= set.threshold).map((p) => ({ ...p, ...nameOf(p.bp, rungs, repeat), why: '', locus: name }));
      const top = Math.max(0, ...list.map((p) => p.h));
      for (const p of list) {
        if (isSpike(run, p)) { p.why = 'spike'; continue; }
        if (pulledUp(run, p, set)) { p.why = 'pullup'; continue; }
        if (repeat > 1) {
          const parent = (d) => Math.max(0, ...list.filter((q) => Math.abs(q.bp - p.bp - d) < 0.7).map((q) => q.h)), own = STUTTER[name] || {}, k = set.stutter / DEFAULTS.stutter;
          const back = ((own.back || 15) * k / 100) * parent(repeat), fwd = ((own.forward || 5) * (set.forward / DEFAULTS.forward) / 100) * parent(-repeat);
          const two = ((own.two || 0) * k / 100) * parent(2), twice = 0.05 * k * parent(2 * repeat);
          if (p.h < back + fwd + two + twice) p.why = back + two + twice > fwd ? 'stutter' : 'forward';
        }
        if (!p.why && p.h < (set.relative / 100) * top) p.why = 'low';
        if (!p.why && !p.known && list.some((q) => q.h > 5 * p.h && q.bp - p.bp > 0.5 && q.bp - p.bp < 1.5)) p.why = 'minusA';
      }
      for (const p of list) {
        const own = manual[`${name}@${p.scan}`];
        if (own !== undefined) { p.manual = true; p.why = own ? '' : 'manual'; }
      }
      const called = list.filter((p) => !p.why), flags = [];
      const most = /^(DYS|Y)/i.test(name) && !/385/.test(name) ? 1 : 2; // one copy on the Y chromosome, except DYS385 and DYF387S1
      if (called.length > most) flags.push('many');
      if (called.length === 1 && called[0].h < set.stochastic && most === 2 && !/^DX|^DYF/i.test(name)) flags.push('single');
      if (called.length === 2 && most === 2 && Math.min(called[0].h, called[1].h) < (set.balance / 100) * Math.max(called[0].h, called[1].h)) flags.push('balance');
      if (called.some((p) => !p.known)) flags.push('ol');
      if (called.some((p) => p.sat)) flags.push('sat');
      if (rungs.length < whole) flags.push('gaps');
      out.push({ name, c, from: lo, to: hi, rungs, repeat, peaks: list, called, flags });
    }
    return out;
  }
  /** Electrical spikes and air bubbles show in every colour at the same scan and about as high. */
  function isSpike(run, p) {
    return run.dyes.length > 3 && run.dyes.every((c) => c === p.c || run.peaks[c].some((q) => Math.abs(q.at - p.at) < 1.2 && q.h > 0.4 * p.h && q.h < 2.5 * p.h));
  }
  /** A much higher peak in another colour at the same scan bleeds through, more so when that peak is off scale. */
  function pulledUp(run, p, set) {
    return run.dyes.some((c) => c !== p.c && run.peaks[c].some((q) => Math.abs(q.at - p.at) < (q.sat ? 3 : 1.6) && p.h < ((q.sat ? 6 : 1) * set.pullup * q.h) / 100));
  }
  /** An asterisk marks a name that is worked out, because the ladder does not have that allele. */
  const label = (p) => (p.known ? p.name : p.name ? p.name + '*' : 'OL');

  return { DEFAULTS, BIN, open, readAbif, flatten, peaks, analyse, sizeStandard, sizeAt, scanAt, matchLadder, findLadder, ladderFit, call, label, repeatOf, nameOf, fail };
})();
