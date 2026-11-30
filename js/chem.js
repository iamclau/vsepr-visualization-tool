// Chemistry engine for multi-atom (organic) molecules. No page/DOM code in this file.
// Sections: element data -> molecule model -> SMILES parser -> condensed-formula parser ->
// name library and formula lookup -> "most likely" helpers -> rings and functional groups ->
// 2D layout -> 3D geometry -> polarity.
(function (root) {
  "use strict";
  const VAL = { H: 1, B: 3, C: 4, N: 5, O: 6, F: 7, Si: 4, P: 5, S: 6, Cl: 7, Br: 7, I: 7 };
  const NORM = { H: [1], B: [3], C: [4], N: [3], O: [2], F: [1], Si: [4], P: [3, 5], S: [2, 4, 6], Cl: [1], Br: [1], I: [1] };
  const EN = { H: 2.20, B: 2.04, C: 2.55, N: 3.04, O: 3.44, F: 3.98, Si: 1.90, P: 2.19, S: 2.58, Cl: 3.16, Br: 2.96, I: 2.66 };
  const RAD = { H: 0.31, B: 0.84, C: 0.76, N: 0.71, O: 0.66, F: 0.57, Si: 1.11, P: 1.07, S: 1.05, Cl: 1.02, Br: 1.20, I: 1.39 };
  const PERIOD = { H: 1, B: 2, C: 2, N: 2, O: 2, F: 2, Si: 3, P: 3, S: 3, Cl: 3, Br: 4, I: 5 };
  const TERMINAL = new Set(["F", "Cl", "Br", "I"]);
  const SUBS = "₀₁₂₃₄₅₆₇₈₉";
  const sub = n => n > 1 ? String(n).split("").map(c => SUBS[c]).join("") : "";
  const fail = msg => { const e = new Error(msg); e.chem = true; throw e; };

  // ---------- Molecule model: atoms [{el, charge}], bonds [{a, b, order}], hydrogens explicit ----------
  function newMol() { return { atoms: [], bonds: [] }; }
  function addAtom(m, el, charge, extra) { m.atoms.push(Object.assign({ el, charge: charge || 0 }, extra || {})); return m.atoms.length - 1; }
  function finalize(m) {
    m.atoms.forEach(a => { a.nb = []; });
    m.bonds.forEach((b, bi) => { m.atoms[b.a].nb.push({ j: b.b, order: b.order, bi }); m.atoms[b.b].nb.push({ j: b.a, order: b.order, bi }); });
    for (let i = 0; i < m.atoms.length; i++) {
      const a = m.atoms[i], sum = a.nb.reduce((t, n) => t + n.order, 0);
      const lp2 = VAL[a.el] - a.charge - sum;
      if (lp2 < 0 || lp2 % 2) fail(`${a.el} has an impossible number of bonds`);
      a.lp = lp2 / 2; a.bondSum = sum; a.e = 2 * a.lp + 2 * sum;
      const okOct = a.el === "H" ? a.e === 2 : a.el === "B" ? (a.e === 6 || a.e === 8) : PERIOD[a.el] === 2 ? a.e === 8 : a.e >= 8;
      if (!okOct) fail(`${a.el} doesn't have a complete octet`);
    }
    // must be one connected piece
    const seen = new Set([0]), q = [0];
    while (q.length) { const u = q.pop(); m.atoms[u].nb.forEach(n => { if (!seen.has(n.j)) { seen.add(n.j); q.push(n.j); } }); }
    if (seen.size !== m.atoms.length) fail("the atoms aren't all connected");
    m.charge = m.atoms.reduce((t, a) => t + a.charge, 0);
    return m;
  }
  function addHydrogens(m, hcount) { hcount.forEach((h, i) => { for (let k = 0; k < h; k++) { const x = addAtom(m, "H"); m.bonds.push({ a: i, b: x, order: 1 }); } }); }
  function hill(m) {
    const c = {}; m.atoms.forEach(a => { c[a.el] = (c[a.el] || 0) + 1; });
    const keys = Object.keys(c).sort(); const order = [];
    if (c.C) { order.push("C"); if (c.H) order.push("H"); keys.forEach(k => { if (k !== "C" && k !== "H") order.push(k); }); } else keys.forEach(k => order.push(k));
    return { counts: c, text: order.map(k => k + (c[k] > 1 ? c[k] : "")).join(""), pretty: order.map(k => k + sub(c[k])).join("") };
  }
  function hashStr(s) { let h = 2166136261; for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); } return (h >>> 0).toString(36); }
  function molHash(m) {
    let inv = m.atoms.map(a => a.el + a.charge);
    for (let r = 0; r < 5; r++) inv = m.atoms.map((a, i) => hashStr(inv[i] + "|" + a.nb.map(n => n.order + inv[n.j]).sort().join(",")));
    return hashStr(inv.slice().sort().join("."));
  }

  // ---------- SMILES (the standard text code for structures; a practical subset) ----------
  function parseSmiles(s) {
    const m = newMol(), meta = [], stack = [], ringOpen = {};
    let prev = -1, order = 0, i = 0;
    const link = a => { if (prev >= 0) m.bonds.push({ a: prev, b: a, order: order || 1, ar: !order && meta[prev].arom && meta[a].arom }); order = 0; prev = a; };
    while (i < s.length) {
      const c = s[i];
      if (c === "(") { if (prev < 0) fail("bad SMILES"); stack.push(prev); i++; }
      else if (c === ")") { if (!stack.length) fail("bad SMILES"); prev = stack.pop(); i++; }
      else if (c === "-") { order = 1; i++; } else if (c === "=") { order = 2; i++; } else if (c === "#") { order = 3; i++; }
      else if (c === ":" || c === "/" || c === "\\") { i++; }
      else if (/\d/.test(c) || c === "%") {
        let n; if (c === "%") { n = s.substr(i + 1, 2); i += 3; } else { n = c; i++; }
        if (prev < 0) fail("bad SMILES");
        if (ringOpen[n]) { const r = ringOpen[n]; delete ringOpen[n]; const o = order || r.order; m.bonds.push({ a: r.atom, b: prev, order: o || 1, ar: !o && meta[r.atom].arom && meta[prev].arom }); order = 0; }
        else { ringOpen[n] = { atom: prev, order }; order = 0; }
      } else if (c === "[") {
        const j = s.indexOf("]", i); if (j < 0) fail("bad SMILES");
        const mm = s.slice(i + 1, j).match(/^\d*([A-Z][a-z]?|[bcnops])@{0,2}(H\d*)?(?:([+-]+)(\d*))?$/);
        if (!mm) fail("bad SMILES");
        const arom = /^[a-z]/.test(mm[1]), el = arom ? mm[1].toUpperCase() : mm[1];
        if (!(el in VAL)) fail(`${el} isn't supported`);
        const h = mm[2] ? (mm[2].length > 1 ? +mm[2].slice(1) : 1) : 0;
        const q = mm[3] ? (mm[3][0] === "+" ? 1 : -1) * (mm[4] ? +mm[4] : mm[3].length) : 0;
        const a = addAtom(m, el, q); meta[a] = { arom, bracket: true, h }; link(a); i = j + 1;
      } else {
        const two = s.substr(i, 2); let sym = null;
        if (two === "Cl" || two === "Br") sym = two; else if (/[BCNOPSFI]/.test(c)) sym = c; else if (/[bcnops]/.test(c)) sym = c; else fail("bad SMILES");
        const arom = /^[a-z]/.test(sym), el = arom ? sym.toUpperCase() : sym;
        const a = addAtom(m, el, 0); meta[a] = { arom, bracket: false, h: 0 }; link(a); i += sym.length;
      }
    }
    if (Object.keys(ringOpen).length || stack.length || !m.atoms.length) fail("bad SMILES");
    const n = m.atoms.length, sigma = new Array(n).fill(0);
    m.bonds.forEach(b => { sigma[b.a]++; sigma[b.b]++; });
    // aromatic rings: give alternating double bonds (Kekulé form)
    const wants = new Array(n).fill(false), optional = new Array(n).fill(false);
    for (let a = 0; a < n; a++) if (meta[a].arom) {
      const arN = m.bonds.filter(b => b.ar && (b.a === a || b.b === a)).length;
      if (arN < 2) fail("bad SMILES");
      const el = m.atoms[a].el, need = NORM[el][0] + (m.atoms[a].charge > 0 && el === "N" ? 1 : 0) - sigma[a] - meta[a].h;
      if (need >= 1) { wants[a] = true; if (!meta[a].bracket) { meta[a].h = need - 1; optional[a] = el === "N"; } }
    }
    const matched = new Array(n).fill(false);
    const solveK = () => {
      const a = wants.findIndex((w, k) => w && !matched[k]); if (a < 0) return true;
      for (const b of m.bonds) if (b.ar && (b.a === a || b.b === a)) {
        const o = b.a === a ? b.b : b.a;
        if (wants[o] && !matched[o]) { matched[a] = matched[o] = true; b.order = 2; if (solveK()) return true; b.order = 1; matched[a] = matched[o] = false; }
      }
      if (optional[a]) { matched[a] = true; meta[a].h += 1; if (solveK()) return true; meta[a].h -= 1; matched[a] = false; }
      return false;
    };
    if (!solveK()) fail("bad SMILES");
    const sum = new Array(n).fill(0); m.bonds.forEach(b => { sum[b.a] += b.order; sum[b.b] += b.order; });
    const hc = m.atoms.map((a, k) => {
      if (meta[k].bracket || meta[k].arom) return meta[k].h;
      const v = NORM[a.el].find(x => x >= sum[k]); if (v === undefined) fail(`${a.el} has too many bonds`);
      return v - sum[k];
    });
    m.atoms.forEach((a, k) => { if (meta[k].arom) a.arom = true; });
    m.bonds.forEach(b => { delete b.ar; });
    addHydrogens(m, hc);
    return finalize(m);
  }

  // ---------- Condensed formulas: CH3CH2OH, (CH3)2CHOH, CH2=CHCOOH, C6H5CH3 ----------
  function parseCondensed(input) {
    let s = input.replace(/\s+/g, "").replace(/[≡]/g, "#").replace(/[–—−]/g, "-").replace(/[₀-₉]/g, d => SUBS.indexOf(d));
    let charge = 0, mm;
    if ((mm = s.match(/\^(\d*)([+-])$/))) { charge = (mm[2] === "+" ? 1 : -1) * (mm[1] ? +mm[1] : 1); s = s.slice(0, mm.index); }
    else if ((mm = s.match(/([+-])$/))) { charge = mm[1] === "+" ? 1 : -1; s = s.slice(0, -1); }
    if (!s) fail("empty");
    s = s.replace(/C2H5/g, "CH3CH2").replace(/C3H7/g, "CH3CH2CH2").replace(/C4H9/g, "CH3CH2CH2CH2");
    if (!/^(CO2|NO2)$/.test(s)) s = s.replace(/HOOC|HO2C/g, "Ĉ").replace(/CO2H/g, "COOH").replace(/CO2(?=[A-Z(]|$)/g, "COO").replace(/C6H5|Ph/g, "Φ").replace(/(.)NO2/g, "$1Ñ");
    let pos = 0;
    const readInt = () => { const t = s.slice(pos).match(/^\d+/); if (!t) return 0; if (t[0][0] === "0") fail("bad number"); pos += t[0].length; return +t[0]; };
    const readEl = () => { const two = s.substr(pos, 2); if (two in VAL) { pos += 2; return two; } if (s[pos] in VAL) { return s[pos++]; } return null; };
    function seq() {
      const items = []; let leadH = 0;
      while (pos < s.length && s[pos] !== ")") {
        const c = s[pos];
        if (c === "(") { pos++; const inner = seq(); if (s[pos] !== ")") fail("missing )"); pos++; items.push({ t: "group", items: inner, n: readInt() || 1 }); }
        else if (c === "=") { items.push({ t: "bond", order: 2 }); pos++; } else if (c === "#") { items.push({ t: "bond", order: 3 }); pos++; } else if (c === "-") { pos++; }
        else if (c === "Φ") { items.push({ t: "ph" }); pos++; } else if (c === "Ĉ") { items.push({ t: "hooc" }); pos++; } else if (c === "Ñ") { items.push({ t: "nitro" }); pos++; }
        else {
          const el = readEl(); if (!el) fail("can't read");
          if (el === "H") { const n = readInt() || 1, last = items[items.length - 1]; if (last && last.t === "atom") last.h += n; else leadH += n; }
          else { const it = { t: "atom", el, h: leadH, n: 1, term: TERMINAL.has(el) }; leadH = 0; const n = readInt(); if (n) { if (!it.term) fail("count on a chain atom"); it.n = n; } items.push(it); }
        }
      }
      if (leadH) fail("stray H");
      return items;
    }
    const items = seq(); if (pos < s.length) fail("extra )");
    const m = newMol(), H = [], closed = new Set();
    const free = a => NORM[m.atoms[a].el][0] - H[a] - m.bonds.reduce((t, b) => t + (b.a === a || b.b === a ? b.order : 0), 0);
    const bond = (a, b, o) => { m.bonds.push({ a, b, order: o || 1 }); };
    function build(list) {
      const stack = [], pend = []; let pendOrder = 0, first = -1;
      const parentFor = need => { for (let k = stack.length - 1; k >= 0; k--) { const a = stack[k]; if (!closed.has(a) && free(a) >= need) return a; } return -1; };
      const attachPrefix = sb => { for (let k = sb.stack.length - 1; k >= 0; k--) if (!closed.has(sb.stack[k]) && free(sb.stack[k]) >= 1) return sb.stack[k]; return sb.first; };
      const settle = a => { pend.splice(0).forEach(x => { const t = x.atom !== undefined ? x.atom : attachPrefix(x.sub); if (free(a) < 1 || free(t) < 1) fail("too many bonds"); bond(a, t, 1); }); };
      list.forEach(it => {
        if (it.t === "bond") { pendOrder = it.order; return; }
        if (it.t === "group") {
          for (let k = 0; k < it.n; k++) {
            const sb = build(it.items);
            const inline = it.n > 1 && sb.stack.length === 1 && sb.count === 1 + 0 && free(sb.stack[0]) >= 2;
            if (inline) { const a = sb.stack[0], p = parentFor(1); if (p >= 0) bond(p, a, 1); if (first < 0) first = a; stack.push(a); settle(a); }
            else if (!stack.length) pend.push({ sub: sb });
            else { const host = parentFor(1); if (host < 0 || free(sb.first) < 1) fail("too many bonds"); bond(host, sb.first, 1); }
            if (first < 0) first = sb.first;
          }
          return;
        }
        if (it.t === "ph") {
          const ring = []; for (let k = 0; k < 6; k++) { const a = addAtom(m, "C", 0, { arom: true }); H[a] = k === 0 ? 0 : 1; ring.push(a); }
          for (let k = 0; k < 6; k++) bond(ring[k], ring[(k + 1) % 6], k % 2 ? 1 : 2);
          const a = ring[0], p = stack.length ? parentFor(1) : -1;
          if (stack.length && p < 0) fail("too many bonds");
          // a second attachment (as in C6H5...C6H5 or para positions) isn't supported: one open spot only
          H[a] = 0; if (p >= 0) bond(p, a, 1); else H[a] = 0;
          if (first < 0) first = a; stack.push(a); settle(a); pendOrder = 0; return;
        }
        if (it.t === "hooc") {
          const c = addAtom(m, "C"), o1 = addAtom(m, "O"), o2 = addAtom(m, "O"); H[c] = 0; H[o1] = 0; H[o2] = 1;
          const p = stack.length ? parentFor(1) : -1; if (stack.length && p < 0) fail("too many bonds");
          bond(c, o1, 2); bond(c, o2, 1); closed.add(o1); closed.add(o2); if (p >= 0) bond(p, c, 1);
          if (first < 0) first = c; stack.push(c); settle(c); pendOrder = 0; return;
        }
        if (it.t === "nitro") {
          const p = parentFor(1); if (p < 0) fail("nitro needs something to attach to");
          const N = addAtom(m, "N", 1), o1 = addAtom(m, "O", 0), o2 = addAtom(m, "O", -1); H[N] = H[o1] = H[o2] = 0;
          bond(p, N, 1); bond(N, o1, 2); bond(N, o2, 1); [N, o1, o2].forEach(x => closed.add(x)); m.atoms[N].fixed = m.atoms[o1].fixed = m.atoms[o2].fixed = true; return;
        }
        if (it.term) {
          for (let k = 0; k < it.n; k++) { const a = addAtom(m, it.el); H[a] = k === 0 ? it.h : 0; if (first < 0) first = a; const p = parentFor(1); if (p >= 0) bond(p, a, 1); else pend.push({ atom: a }); }
          pendOrder = 0; return;
        }
        const a = addAtom(m, it.el); H[a] = it.h; if (first < 0) first = a;
        const need = pendOrder || 1; let p = -1;
        if (stack.length) {
          if (pendOrder) { for (let k = stack.length - 1; k >= 0; k--) if (!closed.has(stack[k])) { p = stack[k]; break; } } else p = parentFor(1);
          if (p < 0) fail("too many bonds");
        }
        // C=O rule: an O right after a carbon with 3+ open spots is a carbonyl oxygen, so the chain continues from the carbon
        if (p >= 0 && (it.el === "O" || it.el === "S") && it.h === 0 && !pendOrder && free(p) >= 3) closed.add(a);
        if (p >= 0) bond(p, a, need);
        stack.push(a); pendOrder = 0; settle(a);
      });
      if (pend.length) { if (pend.length === 1 && pend[0].atom !== undefined && !stack.length) { /* lone terminal atom, e.g. HCl */ } else fail("nothing to attach to"); }
      return { stack, first, count: list.filter(x => x.t !== "bond").length };
    }
    build(items);
    if (!m.atoms.length) fail("empty");
    // fill in double and triple bonds where two bonded atoms are both short of bonds
    const def = a => m.atoms[a].fixed ? 0 : free(a);
    const chargeOK = () => {
      let q = 0;
      for (let a = 0; a < m.atoms.length; a++) { const d = def(a); if (!d) continue; const el = m.atoms[a].el;
        if (d === 1 && charge < 0 && ["O", "S", "N", "C"].includes(el)) q -= 1; else if (d === -1 && charge > 0 && ["N", "O", "S", "P"].includes(el)) q += 1; else return false; }
      return q === charge - m.atoms.reduce((t, a) => t + a.charge, 0);
    };
    const fix = () => {
      const cand = m.bonds.filter(b => b.order < 3 && def(b.a) > 0 && def(b.b) > 0);
      if (!cand.length) return chargeOK();
      cand.sort((x, y) => (closed.has(y.a) || closed.has(y.b) ? 1 : 0) - (closed.has(x.a) || closed.has(x.b) ? 1 : 0));
      for (const b of cand) { b.order++; if (fix()) return true; b.order--; }
      return false;
    };
    if (!fix()) fail("couldn't complete the structure");
    for (let a = 0; a < m.atoms.length; a++) { const d = def(a); if (d) m.atoms[a].charge = -d; delete m.atoms[a].fixed; }
    addHydrogens(m, H.slice());
    return finalize(m);
  }

  // ---------- Name library: names ; SMILES ; condensed formula shown to students ----------
  const LIBTXT = `
water;O;H2O
ammonia;N;NH3
hydrogen peroxide;OO;HOOH
hydrazine;NN;H2NNH2
methane;C;CH4
ethane;CC;CH3CH3
propane;CCC;CH3CH2CH3
butane|n-butane;CCCC;CH3CH2CH2CH3
isobutane|2-methylpropane|methylpropane;CC(C)C;(CH3)3CH
pentane|n-pentane;CCCCC;CH3(CH2)3CH3
isopentane|2-methylbutane;CC(C)CC;(CH3)2CHCH2CH3
neopentane|2,2-dimethylpropane|dimethylpropane;CC(C)(C)C;C(CH3)4
hexane|n-hexane;CCCCCC;CH3(CH2)4CH3
heptane;CCCCCCC;CH3(CH2)5CH3
octane;CCCCCCCC;CH3(CH2)6CH3
nonane;CCCCCCCCC;CH3(CH2)7CH3
decane;CCCCCCCCCC;CH3(CH2)8CH3
ethene|ethylene;C=C;CH2=CH2
propene|propylene;CC=C;CH3CH=CH2
1-butene|but-1-ene|butene;C=CCC;CH2=CHCH2CH3
2-butene|but-2-ene;CC=CC;CH3CH=CHCH3
isobutene|2-methylpropene|isobutylene;CC(C)=C;(CH3)2C=CH2
1-pentene|pentene;C=CCCC;CH2=CHCH2CH2CH3
1-hexene|hexene;C=CCCCC;CH2=CH(CH2)3CH3
1,3-butadiene|butadiene;C=CC=C;CH2=CHCH=CH2
ethyne|acetylene;C#C;HC≡CH
propyne;CC#C;CH3C≡CH
1-butyne|butyne;C#CCC;HC≡CCH2CH3
2-butyne;CC#CC;CH3C≡CCH3
cyclopropane;C1CC1;C3H6 ring
cyclobutane;C1CCC1;C4H8 ring
cyclopentane;C1CCCC1;C5H10 ring
cyclohexane;C1CCCCC1;C6H12 ring
cyclohexene;C1=CCCCC1;C6H10 ring
cyclopentene;C1=CCCC1;C5H8 ring
methylcyclohexane;CC1CCCCC1;C6H11CH3
benzene;c1ccccc1;C6H6
toluene|methylbenzene;Cc1ccccc1;C6H5CH3
phenol;Oc1ccccc1;C6H5OH
aniline;Nc1ccccc1;C6H5NH2
benzoic acid;OC(=O)c1ccccc1;C6H5COOH
benzaldehyde;O=Cc1ccccc1;C6H5CHO
styrene;C=Cc1ccccc1;C6H5CH=CH2
chlorobenzene;Clc1ccccc1;C6H5Cl
bromobenzene;Brc1ccccc1;C6H5Br
nitrobenzene;[O-][N+](=O)c1ccccc1;C6H5NO2
ethylbenzene;CCc1ccccc1;C6H5CH2CH3
p-xylene|para-xylene|1,4-dimethylbenzene|xylene;Cc1ccc(C)cc1;CH3C6H4CH3
p-dichlorobenzene|1,4-dichlorobenzene|para-dichlorobenzene;Clc1ccc(Cl)cc1;ClC6H4Cl
naphthalene;c1ccc2ccccc2c1;C10H8
pyridine;c1ccncc1;C5H5N
methanol|methyl alcohol;CO;CH3OH
ethanol|ethyl alcohol|alcohol;CCO;CH3CH2OH
1-propanol|propanol|propan-1-ol|n-propanol;CCCO;CH3CH2CH2OH
2-propanol|isopropanol|isopropyl alcohol|propan-2-ol|rubbing alcohol;CC(O)C;CH3CH(OH)CH3
1-butanol|butanol|butan-1-ol;CCCCO;CH3(CH2)3OH
2-butanol|butan-2-ol;CCC(C)O;CH3CH2CH(OH)CH3
tert-butanol|t-butanol|2-methyl-2-propanol|tert-butyl alcohol;CC(C)(C)O;(CH3)3COH
ethylene glycol|1,2-ethanediol|ethane-1,2-diol;OCCO;HOCH2CH2OH
glycerol|glycerin|glycerine|1,2,3-propanetriol;OCC(O)CO;HOCH2CH(OH)CH2OH
cyclohexanol;OC1CCCCC1;C6H11OH
dimethyl ether|methoxymethane;COC;CH3OCH3
ethyl methyl ether|methoxyethane;CCOC;CH3CH2OCH3
diethyl ether|ethoxyethane|ether;CCOCC;CH3CH2OCH2CH3
tetrahydrofuran|thf;C1CCOC1;C4H8O ring
formaldehyde|methanal;C=O;CH2O
acetaldehyde|ethanal;CC=O;CH3CHO
propanal|propionaldehyde;CCC=O;CH3CH2CHO
butanal;CCCC=O;CH3CH2CH2CHO
acetone|propanone|2-propanone;CC(=O)C;CH3COCH3
butanone|2-butanone|methyl ethyl ketone|mek;CCC(=O)C;CH3CH2COCH3
3-pentanone;CCC(=O)CC;CH3CH2COCH2CH3
cyclohexanone;O=C1CCCCC1;C6H10O ring
formic acid|methanoic acid;OC=O;HCOOH
acetic acid|ethanoic acid|vinegar;CC(=O)O;CH3COOH
propanoic acid|propionic acid;CCC(=O)O;CH3CH2COOH
butanoic acid|butyric acid;CCCC(=O)O;CH3CH2CH2COOH
oxalic acid|ethanedioic acid;OC(=O)C(=O)O;HOOCCOOH
lactic acid|2-hydroxypropanoic acid;CC(O)C(=O)O;CH3CH(OH)COOH
acrylic acid|propenoic acid;C=CC(=O)O;CH2=CHCOOH
carbonic acid;OC(=O)O;H2CO3
nitric acid;O[N+](=O)[O-];HNO3
nitrous acid;ON=O;HNO2
sulfuric acid;OS(=O)(=O)O;H2SO4
sulfurous acid;OS(=O)O;H2SO3
phosphoric acid;OP(=O)(O)O;H3PO4
hypochlorous acid;OCl;HOCl
hydroxylamine;NO;NH2OH
methyl formate|methyl methanoate;COC=O;HCOOCH3
methyl acetate|methyl ethanoate;CC(=O)OC;CH3COOCH3
ethyl acetate|ethyl ethanoate;CCOC(C)=O;CH3COOCH2CH3
methylamine|methanamine;CN;CH3NH2
ethylamine|ethanamine;CCN;CH3CH2NH2
dimethylamine;CNC;(CH3)2NH
trimethylamine;CN(C)C;(CH3)3N
propylamine|1-propanamine;CCCN;CH3CH2CH2NH2
formamide|methanamide;NC=O;HCONH2
acetamide|ethanamide;CC(N)=O;CH3CONH2
urea;NC(N)=O;(NH2)2CO
acetonitrile|ethanenitrile|methyl cyanide;CC#N;CH3CN
hydrogen cyanide;C#N;HCN
nitromethane;C[N+](=O)[O-];CH3NO2
chloromethane|methyl chloride;CCl;CH3Cl
dichloromethane|methylene chloride;ClCCl;CH2Cl2
chloroform|trichloromethane;ClC(Cl)Cl;CHCl3
carbon tetrachloride|tetrachloromethane;ClC(Cl)(Cl)Cl;CCl4
chloroethane|ethyl chloride;CCCl;CH3CH2Cl
bromoethane|ethyl bromide;CCBr;CH3CH2Br
bromomethane|methyl bromide;CBr;CH3Br
iodomethane|methyl iodide;CI;CH3I
fluoromethane|methyl fluoride;CF;CH3F
1,2-dichloroethane;ClCCCl;ClCH2CH2Cl
1,1-dichloroethane;CC(Cl)Cl;CH3CHCl2
vinyl chloride|chloroethene;C=CCl;CH2=CHCl
2-chloropropane|isopropyl chloride;CC(Cl)C;CH3CHClCH3
1-chloropropane|propyl chloride;CCCCl;CH3CH2CH2Cl
methanethiol|methyl mercaptan;CS;CH3SH
ethanethiol;CCS;CH3CH2SH
dimethyl sulfide;CSC;CH3SCH3
glycine;NCC(=O)O;H2NCH2COOH
alanine;CC(N)C(=O)O;CH3CH(NH2)COOH
acetate|acetate ion|ethanoate;CC(=O)[O-];CH3COO-
formate|formate ion|methanoate;[O-]C=O;HCOO-
methoxide;C[O-];CH3O-
methylammonium;C[NH3+];CH3NH3+
aspirin|acetylsalicylic acid;CC(=O)Oc1ccccc1C(=O)O;C9H8O4
`;
  const LIB = [], byName = {}, byHill = {}, byHash = {};
  LIBTXT.trim().split("\n").forEach(line => {
    const [names, smi, cond] = line.split(";"); const nm = names.split("|");
    const mol = parseSmiles(smi); const e = { names: nm, name: nm[0], smiles: smi, cond, mol, hill: hill(mol).text, hash: molHash(mol) };
    LIB.push(e); nm.forEach(x => { byName[x.toLowerCase()] = e; });
    (byHill[e.hill + "|" + mol.charge] = byHill[e.hill + "|" + mol.charge] || []).push(e);
    if (!byHash[e.hash]) byHash[e.hash] = e;
  });
  const ALK = ["", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
  // structures for a plain molecular formula like C3H8 or C2H6O, most common first
  function formulaCandidates(text) {
    const mm = text.match(/^((?:[A-Z][a-z]?\d*)+)(?:\^?(\d*)([+-]))?$/); if (!mm) return [];
    const counts = {}; let ok = true;
    mm[1].replace(/([A-Z][a-z]?)(\d*)/g, (_, el, n) => { if (!(el in VAL) || (n && (n[0] === "0"))) ok = false; counts[el] = (counts[el] || 0) + (n ? +n : 1); return ""; });
    if (!ok) return [];
    const q = mm[3] ? (mm[3] === "+" ? 1 : -1) * (mm[2] ? +mm[2] : 1) : 0;
    const keys = Object.keys(counts).sort(), order = [];
    if (counts.C) { order.push("C"); if (counts.H) order.push("H"); keys.forEach(k => { if (k !== "C" && k !== "H") order.push(k); }); } else keys.forEach(k => order.push(k));
    const h = order.map(k => k + (counts[k] > 1 ? counts[k] : "")).join("");
    const out = (byHill[h + "|" + q] || []).map(e => ({ mol: e.mol, cond: e.cond, name: e.name }));
    const c = counts.C || 0, H = counts.H || 0, only = keys.every(k => k === "C" || k === "H");
    if (!out.length && !q && only && c >= 2 && c <= 12) {
      const chain = n => n <= 0 ? "" : n === 1 ? "CH2" : `(CH2)${n}`;
      const add = (cond, name) => { try { out.push({ mol: parseCondensed(cond), cond, name }); } catch (e) { /* skip */ } };
      if (H === 2 * c + 2) add(`CH3${chain(c - 2)}CH3`, ALK[c] + "ane");
      else if (H === 2 * c && c >= 3) add(`CH2=CH${chain(c - 3)}CH3`, "1-" + ALK[c] + "ene");
      else if (H === 2 * c - 2 && c >= 3) add(`HC≡C${chain(c - 3)}CH3`, "1-" + ALK[c] + "yne");
    }
    return out;
  }

  // ---------- "Most likely" helpers: fix capitalization and a zero typed for the letter O ----------
  const TWO = ["Cl", "Br", "Si", "Be", "Al", "Xe", "Kr", "Se", "Te", "As"], ONE = "HBCNOFPSI";
  function caseFix(s) {
    let out = "", i = 0;
    while (i < s.length) {
      const c = s[i];
      if (/[A-Za-z]/.test(c)) {
        const two = s.substr(i, 2).toLowerCase(), t = TWO.find(x => x.toLowerCase() === two);
        if (t) { out += t; i += 2; } else if (ONE.includes(c.toUpperCase())) { out += c.toUpperCase(); i++; } else return null;
      } else { out += c; i++; }
    }
    return out;
  }
  const zeroFix = s => s.replace(/0/g, "O");

  // ---------- Rings ----------
  function findRings(m) {
    const res = [], seen = {};
    m.bonds.forEach((bd, bi) => {
      const prev = new Map([[bd.a, -1]]), q = [bd.a]; let hit = false;
      while (q.length && !hit) { const u = q.shift(); for (const nb of m.atoms[u].nb) { if (nb.bi === bi || prev.has(nb.j)) continue; prev.set(nb.j, u); if (nb.j === bd.b) { hit = true; break; } q.push(nb.j); } }
      if (!hit) return;
      const path = []; for (let u = bd.b; u !== -1; u = prev.get(u)) path.push(u);
      const key = path.slice().sort((x, y) => x - y).join(","); if (!seen[key]) { seen[key] = 1; res.push(path); }
    });
    return res;
  }

  // ---------- Functional groups ----------
  const GCOL = { acid: "#ff6b6b", ester: "#ff9f43", amide: "#c792ea", aldehyde: "#f6c453", ketone: "#f0a04e", alcohol: "#5fd38d", phenol: "#5fd38d", ether: "#4dd0e1", amine: "#6fa8ff", nitrile: "#b39ddb", nitro: "#e57373", alkene: "#ffd166", alkyne: "#ff8a65", aromatic: "#9575cd", halide: "#81c784", thiol: "#dce775", sulfide: "#dce775", acyl: "#ff8a80", carboxylate: "#ff6b6b", ion: "#90a4ae" };
  function functionalGroups(m) {
    const A = m.atoms, used = new Set(), out = [];
    const nbs = (i, f) => A[i].nb.filter(n => !f || f(A[n.j], n));
    const add = (key, name, formula, atoms, about) => { out.push({ key, name, formula, atoms, about, color: GCOL[key] }); };
    const rings = findRings(m);
    rings.forEach(r => { if (r.length === 6 && r.every(i => A[i].arom || (["C", "N"].includes(A[i].el) && A[i].nb.filter(n => n.order === 2 && r.includes(n.j)).length === 1))) { r.forEach(i => { A[i].arom = true; }); add("aromatic", "Aromatic ring", "benzene ring", r.slice(), "Six atoms in a ring sharing alternating double bonds. The electrons are spread around the whole ring."); } });
    for (let c = 0; c < A.length; c++) {
      if (A[c].el !== "C") continue;
      const dO = nbs(c, (x, n) => x.el === "O" && n.order === 2)[0]; if (!dO) continue;
      const sO = nbs(c, (x, n) => x.el === "O" && n.order === 1), sN = nbs(c, (x, n) => x.el === "N" && n.order === 1), sX = nbs(c, x => TERMINAL.has(x.el)), hs = nbs(c, x => x.el === "H");
      if (sO.length >= 1 && sO.length + 1 === A[c].nb.length - 0 && sO.length === 2 && false) continue;
      const o = sO[0];
      if (o) {
        const oH = A[o.j].nb.find(n => A[n.j].el === "H"), oC = A[o.j].nb.find(n => A[n.j].el === "C" && n.j !== c);
        if (oH) { add("acid", "Carboxylic acid", "–COOH", [c, dO.j, o.j, oH.j], "A C=O and an O–H on the same carbon. It can give away its H⁺, which makes it an acid."); [dO.j, o.j].forEach(x => used.add(x)); used.add("c" + c); continue; }
        if (A[o.j].charge === -1) { add("carboxylate", "Carboxylate ion", "–COO⁻", [c, dO.j, o.j], "A carboxylic acid that has lost its H⁺."); [dO.j, o.j].forEach(x => used.add(x)); used.add("c" + c); continue; }
        if (oC) { add("ester", "Ester", "–COO–", [c, dO.j, o.j, oC.j], "A C=O with an –O–C on the same carbon. Esters often smell fruity."); [dO.j, o.j].forEach(x => used.add(x)); used.add("c" + c); continue; }
      }
      if (sN.length) { add("amide", "Amide", "–CONH₂", [c, dO.j, sN[0].j], "A C=O bonded to a nitrogen. This is the link between amino acids in proteins."); used.add(dO.j); used.add(sN[0].j); used.add("c" + c); continue; }
      if (sX.length) { add("acyl", "Acyl halide", "–COX", [c, dO.j, sX[0].j], "A C=O bonded to a halogen."); used.add(dO.j); used.add(sX[0].j); used.add("c" + c); continue; }
      if (hs.length) { add("aldehyde", "Aldehyde", "–CHO", [c, dO.j, hs[0].j], "A C=O at the end of a chain: the carbon also holds an H."); used.add(dO.j); used.add("c" + c); continue; }
      add("ketone", "Ketone", "C–CO–C", [c, dO.j], "A C=O in the middle of a chain, between two carbons."); used.add(dO.j); used.add("c" + c);
    }
    for (let i = 0; i < A.length; i++) {
      const a = A[i];
      if (a.el === "O" && !used.has(i) && a.nb.every(n => n.order === 1)) {
        const h = nbs(i, x => x.el === "H"), cs = nbs(i, x => x.el === "C");
        if (h.length === 1 && cs.length === 1) { const ar = A[cs[0].j].arom; add(ar ? "phenol" : "alcohol", ar ? "Phenol (–OH on a ring)" : "Alcohol", "–OH", [i, h[0].j, cs[0].j], "An O–H bonded to a carbon. The O–H bond is very polar, so alcohols mix with water."); }
        else if (cs.length === 2) add("ether", "Ether", "C–O–C", [i, cs[0].j, cs[1].j], "An oxygen between two carbons.");
        else if (a.charge === -1 && cs.length === 1) add("ion", "Alkoxide ion", "–O⁻", [i, cs[0].j], "An alcohol that has lost its H⁺.");
      }
      if (a.el === "N" && !used.has(i)) {
        const cs = nbs(i, x => x.el === "C"), tri = a.nb.find(n => n.order === 3 && A[n.j].el === "C");
        if (tri) add("nitrile", "Nitrile", "–C≡N", [i, tri.j], "A carbon triple-bonded to nitrogen.");
        else if (a.charge === 1 && a.nb.some(n => A[n.j].el === "O" && A[n.j].charge === -1)) add("nitro", "Nitro group", "–NO₂", [i].concat(nbs(i, x => x.el === "O").map(n => n.j)), "A nitrogen bonded to two oxygens.");
        else if (a.nb.every(n => n.order === 1) && cs.length) add("amine", a.charge === 1 ? "Ammonium ion" : `Amine (${["", "primary", "secondary", "tertiary"][Math.min(3, cs.length)]})`, cs.length === 1 ? "–NH₂" : cs.length === 2 ? "–NH–" : "–N<", [i].concat(nbs(i, x => x.el === "H").map(n => n.j)), "A nitrogen with a lone pair, bonded to carbon. Amines are bases: the lone pair can pick up an H⁺.");
      }
      if (a.el === "S" && a.nb.every(n => n.order === 1)) { const h = nbs(i, x => x.el === "H"), cs = nbs(i, x => x.el === "C"); if (h.length && cs.length) add("thiol", "Thiol", "–SH", [i, h[0].j], "Like an alcohol, with sulfur in place of oxygen."); else if (cs.length === 2) add("sulfide", "Sulfide", "C–S–C", [i, cs[0].j, cs[1].j], "Like an ether, with sulfur in place of oxygen."); }
      if (TERMINAL.has(a.el) && !used.has(i) && a.nb.length === 1 && A[a.nb[0].j].el === "C") add("halide", "Halide (halo- group)", "C–" + a.el, [i, a.nb[0].j], "A halogen bonded to carbon. The C–" + a.el + " bond is polar.");
    }
    m.bonds.forEach(b => {
      if (A[b.a].el !== "C" || A[b.b].el !== "C" || (A[b.a].arom && A[b.b].arom)) return;
      if (b.order === 2) add("alkene", "Alkene (C=C double bond)", "C=C", [b.a, b.b], "A carbon–carbon double bond. Each of those carbons is trigonal planar.");
      if (b.order === 3) add("alkyne", "Alkyne (C≡C triple bond)", "C≡C", [b.a, b.b], "A carbon–carbon triple bond. Each of those carbons is linear.");
    });
    const onlyCH = A.every(a => a.el === "C" || a.el === "H");
    const ringNote = rings.length && !out.some(g => g.key === "aromatic");
    return { groups: out, rings, family: !out.length && onlyCH ? (rings.length ? "cycloalkane" : "alkane") : null, ringNote };
  }

  // ---------- 2D layout: straight chains with branches up and down; rings as regular polygons ----------
  const V = { add: (a, b) => [a[0] + b[0], a[1] + b[1]], sub: (a, b) => [a[0] - b[0], a[1] - b[1]], mul: (a, k) => [a[0] * k, a[1] * k], len: a => Math.hypot(a[0], a[1]), rot: (a, t) => [a[0] * Math.cos(t) - a[1] * Math.sin(t), a[0] * Math.sin(t) + a[1] * Math.cos(t)], norm: a => { const l = Math.hypot(a[0], a[1]) || 1; return [a[0] / l, a[1] / l]; } };
  function layout2D(m) {
    const A = m.atoms, n = A.length, P = new Array(n).fill(null), rings = findRings(m);
    const ringsOf = i => rings.filter(r => r.includes(i));
    const heavyNb = i => A[i].nb.filter(x => A[x.j].el !== "H");
    const clash = (p, skip) => { for (let k = 0; k < n; k++) if (P[k] && k !== skip && V.len(V.sub(P[k], p)) < 0.72) return true; return false; };
    // longest path below an atom (not crossing placed atoms)
    const depth = (u, from, seen) => { let best = 0; seen.add(u); for (const x of A[u].nb) if (x.j !== from && !P[x.j] && !seen.has(x.j)) best = Math.max(best, depth(x.j, u, seen)); seen.delete(u); return 1 + best; };
    const polygon = (ring, start, center, a0, dirSign) => { const k = ring.length, R = 0.5 / Math.sin(Math.PI / k); for (let t = 0; t < k; t++) { const idx = ring[(start + t) % k]; if (!P[idx]) P[idx] = V.add(center, [R * Math.cos(a0 + dirSign * t * 2 * Math.PI / k), R * Math.sin(a0 + dirSign * t * 2 * Math.PI / k)]); } };
    const centroid = r => V.mul(r.reduce((t, i) => V.add(t, P[i]), [0, 0]), 1 / r.length);
    const growRings = () => {
      let again = true;
      while (again) {
        again = false;
        for (const r of rings) {
          if (r.every(i => P[i])) continue;
          const k = r.length; let e = -1;
          for (let t = 0; t < k; t++) if (P[r[t]] && P[r[(t + 1) % k]]) { e = t; break; }
          if (e >= 0) {
            const p = r[e], q = r[(e + 1) % k], other = rings.find(o => o !== r && o.includes(p) && o.includes(q) && o.every(i => P[i]));
            const mid = V.mul(V.add(P[p], P[q]), 0.5), d = V.norm(V.sub(P[q], P[p])); let nrm = [-d[1], d[0]];
            const away = other ? centroid(other) : V.sub(mid, nrm);
            if (V.len(V.sub(V.add(mid, nrm), away)) < V.len(V.sub(V.sub(mid, nrm), away))) nrm = [-nrm[0], -nrm[1]];
            const c = V.add(mid, V.mul(nrm, 0.5 / Math.tan(Math.PI / k)));
            const aP = Math.atan2(P[p][1] - c[1], P[p][0] - c[0]), aQ = Math.atan2(P[q][1] - c[1], P[q][0] - c[0]);
            let dA = aQ - aP; while (dA > Math.PI) dA -= 2 * Math.PI; while (dA < -Math.PI) dA += 2 * Math.PI;
            polygon(r, e, c, aP, dA > 0 ? 1 : -1); again = true;
          } else { const t = r.findIndex(i => P[i]); if (t >= 0) { const i = r[t], out = V.norm(heavyNb(i).filter(x => P[x.j]).reduce((s, x) => V.sub(s, V.norm(V.sub(P[x.j], P[i]))), [0, 0])); const R = 0.5 / Math.sin(Math.PI / k), c = V.add(P[i], V.mul(V.len(out) ? out : [1, 0], R)); polygon(r, t, c, Math.atan2(P[i][1] - c[1], P[i][0] - c[0]), 1); again = true; } }
        }
      }
    };
    const rank = (u, x) => { const leaf = A[x.j].nb.length === 1; if (!leaf) return 0; if (A[x.j].el === "H") return 2; return x.order >= 2 ? 3 : 1; };
    function expand(u, inDir) {
      const kids = A[u].nb.filter(x => !P[x.j]); if (!kids.length) return;
      const myRings = ringsOf(u).filter(r => r.every(i => P[i]));
      let dirs;
      if (myRings.length) {
        const ringNb = A[u].nb.filter(x => P[x.j] && myRings.some(r => r.includes(x.j)));
        const out = V.norm(ringNb.reduce((s, x) => V.sub(s, V.norm(V.sub(P[x.j], P[u]))), [0, 0]));
        dirs = kids.length === 1 ? [out] : [V.rot(out, 0.72), V.rot(out, -0.72), out];
      } else if (!inDir) dirs = [[1, 0], [-1, 0], [0, 1], [0, -1]];
      else dirs = [inDir, [-inDir[1], inDir[0]], [inDir[1], -inDir[0]]];
      const scored = kids.map(x => ({ x, d: depth(x.j, u, new Set()), r: rank(u, x) })).sort((p, q) => p.r - q.r || q.d - p.d);
      if (!inDir && !myRings.length && scored.length > 1) { const hIdx = scored.findIndex(s => s.r === 2); if (hIdx > 1) scored.splice(1, 0, scored.splice(hIdx, 1)[0]); } // put an H behind the first chain atom
      const free = dirs.slice(), placed = [];
      scored.forEach((s, si) => {
        const ringAtom = rings.some(r => r.includes(s.x.j));
        const kidsOf = A[s.x.j].nb.length - 1;
        const tryDirs = s.r === 3 && free.length > 1 && inDir ? free.slice(1).concat(free[0]) : free.slice();
        let best = null;
        for (const len of (s.d > 1 || ringAtom ? [1, 2, 3] : [1, 1.6])) {
          for (const d of tryDirs) {
            const p = V.add(P[u], V.mul(d, len)); if (clash(p, -1)) continue;
            const foot = [d, [-d[1], d[0]], [d[1], -d[0]]].slice(0, Math.min(3, kidsOf)).map(f => V.add(p, f));
            if (!ringAtom && foot.some(f => clash(f, u))) continue;
            best = { p, d }; break;
          }
          if (best) break;
        }
        if (!best) { const d = tryDirs[0] || dirs[0]; best = { p: V.add(P[u], V.mul(d, 1.3 + 0.4 * si)), d }; }
        P[s.x.j] = best.p; const fi = free.indexOf(best.d); if (fi >= 0) free.splice(fi, 1);
        placed.push({ j: s.x.j, d: best.d });
      });
      placed.forEach(c => { if (rings.some(r => r.includes(c.j) && !r.every(i => P[i]))) { growRings(); } });
      placed.forEach(c => expand(c.j, c.d));
      if (myRings.length || rings.length) A.forEach((_, i) => { if (P[i] && rings.some(r => r.includes(i))) { if (A[i].nb.some(x => !P[x.j])) expand(i, null); } });
    }
    const heavy = A.map((a, i) => i).filter(i => A[i].el !== "H");
    if (rings.length) {
      const r0 = rings.slice().sort((x, y) => y.length - x.length)[0];
      polygon(r0, 0, [0, 0], Math.PI / 2, -1); growRings();
      r0.forEach(i => expand(i, null));
      A.forEach((_, i) => { if (P[i] && A[i].nb.some(x => !P[x.j])) expand(i, null); });
    } else {
      const far = s => { const dist = new Map([[s, 0]]), q = [s]; let last = s; while (q.length) { const u = q.shift(); if (dist.get(u) > dist.get(last) || (dist.get(u) === dist.get(last) && u < last)) last = u; heavyNb(u).forEach(x => { if (!dist.has(x.j)) { dist.set(x.j, dist.get(u) + 1); q.push(x.j); } }); } return last; };
      let rootA = heavy.length ? far(heavy[0]) : 0; const other = heavy.length ? far(rootA) : 0;
      if (other < rootA) rootA = other; // start from the atom written first, so the drawing reads like the formula
      P[rootA] = [0, 0]; expand(rootA, null);
    }
    for (let i = 0; i < n; i++) if (!P[i]) P[i] = [i * 0.7, 3];
    // nudge apart anything still overlapping
    let overlap = false; for (let i = 0; i < n && !overlap; i++) for (let j = i + 1; j < n; j++) if (V.len(V.sub(P[i], P[j])) < 0.55) { overlap = true; break; }
    if (overlap) for (let it = 0; it < 300; it++) {
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const d = V.sub(P[j], P[i]), l = V.len(d) || 0.01; if (l < 0.9) { const f = V.mul(d, (0.9 - l) / l * 0.25); P[i] = V.sub(P[i], f); P[j] = V.add(P[j], f); } }
      m.bonds.forEach(b => { const d = V.sub(P[b.b], P[b.a]), l = V.len(d) || 0.01, f = V.mul(d, (l - 1) / l * 0.2); P[b.a] = V.add(P[b.a], f); P[b.b] = V.sub(P[b.b], f); });
    }
    return P;
  }

  // ---------- 3D geometry: every atom takes its VSEPR arrangement (lone pairs included) ----------
  const UNIT = 1.25, LPD = 0.78;
  const v3 = { sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], mul: (a, k) => [a[0] * k, a[1] * k, a[2] * k], dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], len: a => Math.hypot(a[0], a[1], a[2]), norm: a => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; } };
  const perpTo = (u, hint) => { let t = v3.sub(hint, v3.mul(u, v3.dot(hint, u))); if (v3.len(t) < 0.05) { const h2 = Math.abs(u[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]; t = v3.sub(h2, v3.mul(u, v3.dot(h2, u))); } return v3.norm(t); };
  // directions of an atom's lone pairs, worked out from where its bonds point
  function loneDirs(m, pos, i) {
    const a = m.atoms[i], k = a.lp; if (!k) return [];
    const us = a.nb.map(x => v3.norm(v3.sub(pos[x.j], pos[i]))), sn = us.length + k;
    const sum = us.reduce((t, u) => v3.add(t, u), [0, 0, 0]);
    if (us.length >= 2 && k === 1) { const s = v3.len(sum) > 0.05 ? sum : v3.cross(us[0], perpTo(us[0], [0, 0, 1])); return [v3.norm(v3.mul(s, -1))]; }
    if (us.length === 2 && k === 2) { const b = v3.norm(v3.mul(sum, -1)), nrm = v3.norm(v3.cross(us[0], us[1])), c = Math.cos(0.9553), sn2 = Math.sin(0.9553); return [v3.add(v3.mul(b, c), v3.mul(nrm, sn2)), v3.sub(v3.mul(b, c), v3.mul(nrm, sn2))]; }
    if (us.length === 1) {
      const u = us[0], nbr = a.nb[0].j, other = m.atoms[nbr].nb.find(x => x.j !== i);
      const t = perpTo(u, other ? v3.sub(pos[other.j], pos[nbr]) : [0, 0, 1]), s2 = v3.cross(u, t);
      if (k === 1) return [v3.mul(u, -1)];
      if (k === 2 && sn === 3) return [1, -1].map(g => v3.add(v3.mul(u, -0.5), v3.mul(t, g * 0.866)));
      const th = 1.9106, n = k, off = n === 3 ? Math.PI / 3 : Math.PI / 2;
      return Array.from({ length: n }, (_, q) => { const ph = off + q * 2 * Math.PI / (n === 2 ? 3 : n); return v3.add(v3.mul(u, Math.cos(th)), v3.add(v3.mul(t, Math.sin(th) * Math.cos(ph)), v3.mul(s2, Math.sin(th) * Math.sin(ph)))); });
    }
    return [];
  }
  function embed3D(m, P2, seed0, rc) {
    const A = m.atoms, n = A.length, pos = [], rings = findRings(m);
    let seed = seed0 || 7; const rnd = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647 - 0.5; };
    const amp = seed0 ? 1.6 : 0.6; rc = rc || 3.4;
    for (let i = 0; i < n; i++) pos.push([P2[i][0] * 1.7 + (seed0 ? rnd() * 0.8 : 0), P2[i][1] * 1.7 + (seed0 ? rnd() * 0.8 : 0), rnd() * amp]);
    const blen = (i, x) => (RAD[A[i].el] + RAD[A[x.j].el]) * (x.order === 2 ? 0.9 : x.order === 3 ? 0.84 : 1) * UNIT;
    const cons = [], linked = new Set(), key = (a, b) => a < b ? a + "," + b : b + "," + a;
    const addC = (i, j, d, w) => { cons.push({ i, j, d, w }); linked.add(key(i, j)); };
    for (let i = 0; i < n; i++) {
      const nb = A[i].nb, sn = nb.length + A[i].lp;
      nb.forEach(x => { if (x.j > i) addC(i, x.j, blen(i, x), 1); });
      for (let p = 0; p < nb.length; p++) for (let q = p + 1; q < nb.length; q++) {
        let deg = sn <= 2 ? 180 : sn === 3 ? 120 : 109.47;
        const small = rings.find(r => r.length <= 5 && r.includes(i) && r.includes(nb[p].j) && r.includes(nb[q].j));
        if (small) deg = Math.min(deg, (small.length - 2) * 180 / small.length);
        const th = deg * Math.PI / 180, lx = blen(i, nb[p]), ly = blen(i, nb[q]);
        addC(nb[p].j, nb[q].j, Math.sqrt(lx * lx + ly * ly - 2 * lx * ly * Math.cos(th)), 0.6);
      }
    }
    // keep double bonds flat: fix the same-side / opposite-side distance for each pair of groups across the bond
    m.bonds.forEach(b => {
      if (b.order !== 2) return;
      const xs = A[b.a].nb.filter(x => x.j !== b.b), ys = A[b.b].nb.filter(y => y.j !== b.a); if (!xs.length || !ys.length) return;
      const ax = V.norm(V.sub(P2[b.b], P2[b.a])), side = (j, o) => ax[0] * (P2[j][1] - P2[o][1]) - ax[1] * (P2[j][0] - P2[o][0]);
      const L = blen(b.a, A[b.a].nb.find(x => x.j === b.b)), c60 = 0.5, s60 = 0.866;
      xs.forEach((x, xi) => ys.forEach((y, yi) => {
        const sx = side(x.j, b.a), sy = side(y.j, b.b), cis = Math.abs(sx) > 0.05 && Math.abs(sy) > 0.05 ? sx * sy > 0 : (xi + yi) % 2 === 0;
        const lx = blen(b.a, x), ly = blen(b.b, y), px = [-lx * c60, lx * s60], py = [L + ly * c60, (cis ? 1 : -1) * ly * s60];
        addC(x.j, y.j, Math.hypot(px[0] - py[0], px[1] - py[1]), 0.35);
      }));
    });
    for (let it = 0; it < 1500; it++) {
      for (const c of cons) {
        const a = pos[c.i], b = pos[c.j], d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], l = Math.hypot(d[0], d[1], d[2]) || 1e-6, k = (l - c.d) / l * 0.5 * c.w;
        for (let t = 0; t < 3; t++) { a[t] += d[t] * k; b[t] -= d[t] * k; }
      }
      if (it < 1150) for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        if (linked.has(key(i, j))) continue;
        const a = pos[i], b = pos[j], d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], l = Math.hypot(d[0], d[1], d[2]) || 1e-6;
        if (l < rc) { const k = (rc - l) / l * 0.04; for (let t = 0; t < 3; t++) { a[t] -= d[t] * k; b[t] += d[t] * k; } }
      }
    }
    const c = [0, 0, 0]; for (let i = 0; i < n; i++) for (let t = 0; t < 3; t++) c[t] += pos[i][t] / n;
    pos.forEach(p => { for (let t = 0; t < 3; t++) p[t] -= c[t]; });
    let err = 0; cons.forEach(k => { if (k.w >= 0.6) err = Math.max(err, Math.abs(v3.len(v3.sub(pos[k.j], pos[k.i])) - k.d)); });
    return { pos, lone: A.map((_, i) => loneDirs(m, pos, i).map(d => v3.add(pos[i], v3.mul(d, LPD)))), radius: Math.max(...pos.map(p => v3.len(p))), err };
  }
  // the shape used for drawing: if the first shape's pulls happen to cancel but a twisted one's don't, use the twisted one
  function geometry(m, P2) {
    const g = embed3D(m, P2), pol = molecularPolarity(m, g);
    if (pol.polar || !pol.anyPolar) return { geo: g, pol };
    for (const sd of [11, 23, 37, 51]) { const g2 = embed3D(m, P2, sd, 2.6), p2 = molecularPolarity(m, g2); if (g2.err < 0.2 && p2.mag > 0.45) { p2.twisted = true; return { geo: g2, pol: p2 }; } }
    return { geo: g, pol };
  }

  // ---------- Polarity ----------
  function bondPolarity(m) {
    return m.bonds.map(b => { const ea = m.atoms[b.a].el, eb = m.atoms[b.b].el, d = Math.round((EN[eb] - EN[ea]) * 100) / 100, a = Math.abs(d); return { a: b.a, b: b.b, d, abs: a, cls: a < 0.4 ? "non" : a <= 1.7 ? "polar" : "very", neg: d > 0 ? b.b : b.a, pos: d > 0 ? b.a : b.b }; });
  }
  function molecularPolarity(m, geo) {
    const bp = bondPolarity(m), net = [0, 0, 0];
    bp.forEach(b => { if (b.cls === "non") return; const p = geo.pos[b.pos], q = geo.pos[b.neg], d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]], l = Math.hypot(d[0], d[1], d[2]) || 1; for (let t = 0; t < 3; t++) net[t] += b.abs * d[t] / l; });
    const mag = Math.hypot(net[0], net[1], net[2]), polarBonds = bp.filter(b => b.cls !== "non");
    return { bonds: bp, net, mag, polar: mag > 0.3, anyPolar: polarBonds.length > 0 };
  }

  // check a molecule built elsewhere (the editor): fills in lone pairs and tests octets
  function finalizeMol(m) { return finalize(m); }
  root.CHEM = { finalizeMol, VAL, NORM, EN, RAD, PERIOD, TERMINAL, sub, parseSmiles, parseCondensed, hill, molHash, LIB, byName, byHash, formulaCandidates, caseFix, zeroFix, findRings, functionalGroups, layout2D, embed3D, geometry, loneDirs, bondPolarity, molecularPolarity, UNIT, LPD };
})(typeof window !== "undefined" ? window : globalThis);
