/* Reference profiles: reading them from text and comparing them with a trace, locus by locus.
   This only shows which alleles are there. It gives no weight to the result. */
globalThis.Compare = (() => {
  'use strict';
  // ---------- names of loci ----------

  const ALIAS = { AMELOGENIN: 'AMEL', AM: 'AMEL', THO1: 'TH01', HUMTH01: 'TH01', HUMTHO1: 'TH01', ACTBP2: 'SE33', DYS385: 'DYS385AB', GATAH4: 'YGATAH4', DYS3891: 'DYS389I', DYS3892: 'DYS389II' };
  const plain = (s) => s.toUpperCase().replace(/[^A-Z0-9]/g, '');
  const key = (s) => ALIAS[plain(s)] || plain(s);
  const known = new Set(KITS.flatMap((k) => k.loci.map((l) => key(l[0]))));
  const isLocus = (s) => known.has(key(s));

  // ---------- reading ----------

  /** The alleles in a cell, such as "6, 9.3" or "15/17"; unread holds what is not an allele. */
  function alleles(text) {
    let s = String(text).replace(/^\s*="(.*)"\s*$/, '$1').replace(/["'*]/g, ' ').trim();
    // "6 9,3" has a decimal comma; in "15,17" the comma stands between two alleles.
    if (/\d,[1-3](?!\d)/.test(s) && /[\s;/|]/.test(s)) s = s.replace(/(\d),([1-3])(?!\d)/g, '$1.$2');
    const found = [], unread = [];
    for (const w of s.split(/[\s,;/|]+/)) {
      if (/^([XY]|\d{1,2}(\.\d)?)$/i.test(w)) found.push(w.toUpperCase().replace(/^0+(?=\d)/, '').replace(/\.0$/, ''));
      else if (w && !/^(-+|–|ol|na|n\/a|\?)$/i.test(w)) unread.push(w);
    }
    return { found: [...new Set(found)], unread };
  }
  /** Lines of a table, with quoted cells. */
  function cells(line, sep) {
    const out = [''];
    let quoted = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (c === '"' && quoted && line[i + 1] === '"') { out[out.length - 1] += '"'; i++; } else if (c === '"') quoted = !quoted;
      else if (c === sep && !quoted) out.push('');
      else out[out.length - 1] += c;
    }
    return out.map((c) => c.trim());
  }

  /** Profiles in a text: a GeneMapper table or the CSV of this program (a row per sample and locus), a table with a
      column per person, a table with a row per person, or typed lines such as "D3S1358 15 17". */
  function read(text, unnamed = 'Reference') {
    const lines = String(text).replace(/^\ufeff/, '').split(/\r\n?|\n/).filter((l) => l.trim()), profiles = new Map();
    const put = (name, locus, value) => {
      const p = profiles.get(name) || { name, loci: {}, unread: [] }, a = alleles(value);
      profiles.set(name, p);
      p.unread.push(...a.unread.map((w) => `${locus}: ${w}`));
      if (!isLocus(locus)) { if (a.found.length) p.unread.push(locus); return; }
      if (a.found.length) p.loci[key(locus)] = [...new Set([...(p.loci[key(locus)] || []), ...a.found])];
    };
    if (!lines.length) return [];
    const sep = ['\t', ';', ','].map((s) => [cells(lines[0], s).length, s]).sort((a, b) => b[0] - a[0])[0][1], head = cells(lines[0], sep);
    const marker = head.findIndex((h) => /^(marker|locus|loci|systeem|system)$/i.test(h)), rows = () => lines.slice(1).map((l) => cells(l, sep));
    const allele = head.flatMap((h, i) => (/^all?el(e)?\s*\d+$/i.test(h) ? [i] : []));
    if (marker >= 0 && allele.length) {
      const by = head.findIndex((h) => /^sample( ?name)?$/i.test(h)), file = head.findIndex((h) => /^(sample ?file|bestand|file)$/i.test(h));
      for (const r of rows()) if (r[marker]) put(r[by] || r[file] || unnamed, r[marker], allele.map((i) => r[i] || '').join(' '));
    } else if (marker >= 0 && head.length > marker + 1) {
      for (const r of rows()) if (r[marker]) for (let i = marker + 1; i < head.length; i++) put(head[i] || `${unnamed} ${i - marker}`, r[marker], r[i] || '');
    } else if (head.filter(isLocus).length >= 3) {
      const by = isLocus(head[0]) ? -1 : 0;
      rows().forEach((r, n) => head.forEach((h, i) => { if (i !== by && r[i]) put(r[by] || (lines.length > 2 ? `${unnamed} ${n + 1}` : unnamed), h, r[i]); }));
    } else {
      let name = unnamed;
      for (const l of lines) {
        const line = l.trim(), ends = [...line.matchAll(/[^A-Za-z0-9]+|$/g)].map((m) => m.index).filter((i) => i && isLocus(line.slice(0, i)));
        if (ends.length) put(name, line.slice(0, ends.at(-1)), line.slice(ends.at(-1)).replace(/^[\s:=;,]+/, ''));
        else if (/^(D(\d+|X)S\d+|DY[SF]\d+)/i.test(line)) put(name, line.split(/[\s:=;,]/)[0], line.replace(/^[^\s:=;,]+/, ''));
        else name = line.replace(/[\s:;,]+$/, '') || unnamed;
      }
    }
    return [...profiles.values()].filter((p) => Object.keys(p.loci).length);
  }
  /** The alleles that are called in an open sample, in the same form. */
  const fromLoci = (name, loci) => ({ name, unread: [], loci: Object.fromEntries(loci.filter((l) => l.called.some((p) => p.name)).map((l) => [key(l.name), [...new Set(l.called.map((p) => p.name).filter(Boolean))]])) });

  // ---------- comparing ----------

  /** Where an allele should run, from the ladder; null when its name says nothing about its length. */
  function placeOf(name, l) {
    const own = l.rungs.find((r) => r.name === name);
    if (own) return own.bp;
    const bases = (n) => { const m = /^(\d+)(?:\.(\d))?$/.exec(n); return m && l.repeat > 1 ? m[1] * l.repeat + Number(m[2] || 0) : NaN; };
    const at = bases(name), near = l.rungs.map((r) => ({ bp: r.bp, n: bases(r.name) })).filter((r) => r.n >= 0).sort((a, b) => Math.abs(a.n - at) - Math.abs(b.n - at));
    if (Number.isNaN(at) || near.length < 2 || near[0].n === near[1].n) return null;
    return near[0].bp + ((at - near[0].n) * (near[1].bp - near[0].bp)) / (near[1].n - near[0].n);
  }

  /** What the trace shows for one reference allele: seen, filtered (a peak that does not count), low (a peak below the
      threshold) or absent. */
  function lookUp(name, l, run) {
    const bp = placeOf(name, l), of = (p, state) => ({ name, state, bp: p.bp, h: p.h, scan: p.scan, why: p.why || '' });
    const seen = l.called.find((p) => p.name === name);
    if (seen) return of(seen, 'seen');
    const out = l.peaks.filter((p) => p.why && p.name === name).sort((a, b) => b.h - a.h)[0];
    if (out) return of(out, 'filtered');
    const low = bp === null ? [] : run.peaks[l.c].filter((p) => p.bp && Math.abs(p.bp - bp) <= Str.BIN && !l.peaks.some((q) => q.scan === p.scan)).sort((a, b) => b.h - a.h);
    return low[0] ? of(low[0], 'low') : { name, state: 'absent', bp, h: 0, scan: -1, why: '' };
  }

  /** loci: the result of Str.call. A row per locus with a cell per reference, and a sum per reference. */
  function compare(loci, run, refs, set = Str.DEFAULTS) {
    const rows = loci.map((l) => {
      const cells = refs.map((r) => {
        const own = r.loci[key(l.name)];
        if (!own || !l.rungs.length) return null; // nothing to compare
        const list = own.map((a) => lookUp(a, l, run)), missing = list.filter((a) => a.state !== 'seen').length;
        return { list, missing };
      });
      const given = refs.flatMap((r) => r.loci[key(l.name)] || []);
      return { name: l.name, c: l.c, called: l.called, cells,
        extra: given.length ? l.called.filter((p) => !given.includes(p.name)) : [], // alleles that none of the references has
        // Below the stochastic threshold the second allele of a person can be missing by chance.
        dropout: cells.some((x) => x?.missing) && (!l.called.length || l.called.some((p) => p.h < set.stochastic)) };
    });
    const sums = refs.map((_, i) => {
      const own = rows.map((r) => r.cells[i]).filter(Boolean), all = own.flatMap((x) => x.list), count = (s) => all.filter((a) => a.state === s).length;
      return { loci: own.length, full: own.filter((x) => !x.missing).length, alleles: all.length, filtered: count('filtered'), low: count('low'), absent: count('absent') };
    });
    return { rows, sums };
  }

  return { read, alleles, fromLoci, compare, placeOf, key };
})();
