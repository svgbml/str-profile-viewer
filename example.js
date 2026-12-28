/* An invented GlobalFiler run: a ladder, one person, a mixture of two people and a negative control.
   Everything is calculated from the kit description with a fixed random seed; no real person or file is behind it. */
globalThis.Example = (() => {
  'use strict';
  const LIZ = 'ABI-LIZ-600', SCANS = 9000;
  const scanOf = (bp, shift) => 900 + 13.2 * bp + 0.0018 * bp * bp + shift;
  function random(seed) { let s = seed; return () => { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; return s / 4294967296; }; }

  // locus: [alleles]; heights follow from the amount of DNA and the length of the fragment
  const ONE = { D3S1358: [15, 17], vWA: [16, 18], D16S539: [11, 12], CSF1PO: [10, 12], TPOX: [8, 8], Yindel: [2], AMEL: ['X', 'Y'], D8S1179: [13, 14], D21S11: [29, '31.2'], D18S51: [14, 17], DYS391: [10],
    D2S441: [11, 14], D19S433: [13, 14], TH01: [6, '9.3'], FGA: [21, 24], D22S1045: [15, 16], D5S818: [11, 12], D13S317: [9, 12], D7S820: [10, 10], SE33: [18, '28.2'], D10S1248: [13, 15], D1S1656: [12, '17.3'], D12S391: [18, 22], D2S1338: [19, 25] };
  const TWO = { D3S1358: [14, 16], vWA: [17, 19], D16S539: [9, 13], CSF1PO: [11, 11], TPOX: [8, 11], AMEL: ['X', 'X'], D8S1179: [10, 12], D21S11: [28, 30], D18S51: [12, 19], D2S441: [10, '11.3'],
    D19S433: [12, '15.2'], TH01: [7, 8], FGA: [20, 25], D22S1045: [11, 17], D5S818: [9, 13], D13S317: [8, 11], D7S820: [8, 12], SE33: [15, '25.2'], D10S1248: [14, 16], D1S1656: [14, 16], D12S391: [17, 20], D2S1338: [17, 23] };

  const THREE = { D3S1358: [16, 18], vWA: [14, 17], D16S539: [10, 12], CSF1PO: [12, 13], TPOX: [8, 9], Yindel: [2], AMEL: ['X', 'Y'], D8S1179: [11, 15], D21S11: [30, '32.2'], D18S51: [13, 15], DYS391: [11],
    D2S441: [10, 12], D19S433: [14, 16], TH01: [7, 9], FGA: [22, 23], D22S1045: [14, 16], D5S818: [10, 13], D13S317: [10, 14], D7S820: [9, 11], SE33: [17, '27.2'], D10S1248: [12, 14], D1S1656: [11, 15], D12S391: [19, 23], D2S1338: [18, 20] };

  const kit = () => KITS.find((k) => k.name === 'GlobalFiler');
  function build(name, well, shift, seed, people, ladder) {
    const rnd = random(seed), y = {}, k = kit();
    const wave = (c, bp, h) => { const at = scanOf(bp, shift); for (let i = Math.floor(at - 16); i <= at + 16; i++) y[c][i] += h * Math.exp(-0.5 * ((i - at) / 3.7) ** 2); };
    for (const c of [...k.channels, k.size]) y[c] = Float64Array.from({ length: SCANS }, (_, i) => 60 + 25 * Math.sin(i / 1700 + c) + (rnd() + rnd() - 1) * 7 + 5000 * Math.exp(-(((i - 700) / 60) ** 2)));
    STANDARDS[LIZ].filter((s) => s >= 60 && s <= 460).forEach((s) => wave(k.size, s, 900 + 200 * rnd()));
    for (const [locus, c, , , rungs] of k.loci) {
      const at = (a) => rungs.find((r) => r[0] === String(a))?.[1], step = Str.repeatOf(rungs.map(([n, bp]) => ({ name: n, nominal: bp })));
      if (ladder) { rungs.forEach(([, bp]) => wave(c, bp, 1100 + 500 * rnd())); continue; }
      for (const { who, amount } of people) {
        for (const a of who[locus] || []) {
          const bp = at(a), h = (amount * Math.exp((100 - bp) / 420) * (0.82 + 0.36 * rnd())) * (who[locus].length === 1 ? 1 : 0.6);
          wave(c, bp, h);
          if (step > 2) { wave(c, bp - step, h * (locus === 'D22S1045' ? 0.12 : 0.05 + 0.04 * rnd())); if (locus === 'D22S1045') wave(c, bp + step, h * 0.05); }
          const next = k.channels[k.channels.indexOf(c) + 1];
          if (next) wave(next, bp, h * 0.012);
        }
      }
    }
    return { name: `${name}.fsa`, bytes: write({ sample: name, well, channels: y, dyes: k.dyes.map((d) => d[0]), type: ladder ? 'Allelic Ladder' : 'Sample' }) };
  }

  /** A minimal ABIF file. dyes in the order of the channels 1 to 6. */
  function write({ sample, well, channels, dyes, type }) {
    const text = (s) => Uint8Array.from(s, (c) => c.charCodeAt(0)), pstr = (s) => [18, s.length + 1, Uint8Array.of(s.length, ...text(s))];
    const tags = [];
    for (const [c, y] of Object.entries(channels)) {
      const dv = new DataView(new ArrayBuffer(2 * y.length));
      y.forEach((v, i) => dv.setInt16(2 * i, Math.min(32767, Math.round(v))));
      tags.push(['DATA', c <= 4 ? Number(c) : 100 + Number(c), 4, y.length, new Uint8Array(dv.buffer)]);
    }
    const add = (name, num, [t, n, data]) => tags.push([name, num, t, n, data]);
    dyes.forEach((d, i) => add('DyeN', i + 1, pstr(d)));
    add('SpNm', 1, pstr(sample)); add('TUBE', 1, pstr(well)); add('STYP', 1, pstr(type)); add('RunN', 1, pstr('Example'));
    tags.sort((a, b) => (a[0] < b[0] ? -1 : a[0] > b[0] ? 1 : a[1] - b[1]));
    const body = tags.reduce((n, t) => n + (t[4].length > 4 ? t[4].length : 0), 0), u8 = new Uint8Array(128 + body + 28 * tags.length), dv = new DataView(u8.buffer);
    const put = (at, [name, num, t, n, data], where) => { // name, number, type, item size, items, bytes, place
      u8.set(text(name), at); dv.setInt32(at + 4, num); dv.setInt16(at + 8, t); dv.setInt16(at + 10, t === 4 ? 2 : t === 1023 ? 28 : 1);
      dv.setInt32(at + 12, n); dv.setInt32(at + 16, data.length); if (data.length > 4) dv.setInt32(at + 20, where); else u8.set(data, at + 20);
    };
    u8.set(text('ABIF')); dv.setInt16(4, 101);
    put(6, ['tdir', 1, 1023, tags.length, { length: 28 * tags.length }], 128 + body);
    let at = 128;
    tags.forEach((t, i) => { put(128 + body + 28 * i, t, at); if (t[4].length > 4) { u8.set(t[4], at); at += t[4].length; } });
    return u8;
  }

  const run = () => [
    build('Ladder', 'A01', 0, 11, [], true),
    build('Person 1', 'B01', 3, 12, [{ who: ONE, amount: 3800 }]),
    build('Mixture', 'C01', -2, 13, [{ who: ONE, amount: 2600 }, { who: TWO, amount: 1300 }]),
    build('Negative', 'D01', 1, 14, []),
  ];
  /** A person as text, the way someone would type it. */
  const profile = (name, who) => [name, ...Object.entries(who).map(([l, a]) => `${l} ${a.join(' ')}`)].join('\n');
  return { run, write, profile, ONE, TWO, THREE };
})();
