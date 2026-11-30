// Molecules with more than one central atom: reading what the student typed, the solving steps,
// the 2D Lewis drawing, the 3D ball-and-stick model, and the click-to-build editor.
// Uses the chemistry engine in chem.js. app.js calls ORG(app) once and passes in what this file needs from it.
window.ORG = function (app) {
  "use strict";
  const C = window.CHEM, { $, M, CPK, viewTitle, shapeInfo, titleCase, POLCOL, POLNAME, ELCOL, solveLewis } = app;
  const A_SUBS = "₀₁₂₃₄₅₆₇₈₉";
  const pl = (n, w) => `${n} ${w}${n === 1 ? "" : "s"}`;
  const esc = t => String(t).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  // CH3CH2OH -> CH₃CH₂OH, CH3COO- -> CH₃COO⁻
  function pretty(f) {
    return f.replace(/#/g, "≡").replace(/([A-Za-z)])(\d+)/g, (m, a, d) => a + d.split("").map(x => A_SUBS[x]).join("")).replace(/\^?(\d*)([+-])$/, (m, d, s) => (d ? d.split("").map(x => "⁰¹²³⁴⁵⁶⁷⁸⁹"[x]).join("") : "") + (s === "+" ? "⁺" : "⁻"));
  }
  const centersOf = mol => mol.atoms.map((a, i) => i).filter(i => mol.atoms[i].nb.length >= 2);

  // ---------- Reading the input ----------
  function fromMol(mol, meta) {
    const lib = C.byHash[C.molHash(mol)], name = (meta && meta.name) || (lib && lib.name) || null;
    if (centersOf(mol).length <= 1) {
      // one central atom: use the original 12-step solver when it can handle the formula
      const forms = [meta && meta.cond, lib && lib.cond, C.hill(mol).text + (mol.charge ? (mol.charge > 0 ? "+" : "-") : "")].filter(Boolean);
      for (const f of forms) { const s = solveLewis(f); if (!s.err) { s.name = name; return { kind: "single", sol: s }; } }
    }
    return { kind: "org", sol: makeSol(mol, { name, cond: (lib && lib.cond) || (meta && meta.cond) || null }) };
  }
  const looksSmiles = t => /^[A-Za-z0-9@+\-\[\]()=#%/\\.:]+$/.test(t) && (/[a-z]/.test(t.replace(/Cl|Br/g, "")) || /[=#()\[\]]/.test(t) || /^[CNOSPFIBrl]+\d?/.test(t));
  function tryExact(t) {
    const lib = C.byName[t.toLowerCase().replace(/\s+/g, " ")];
    if (lib) return fromMol(lib.mol, { name: lib.name, cond: lib.cond });
    let cond = null; try { cond = C.parseCondensed(t); } catch (e) { if (!e.chem) throw e; }
    if (cond && centersOf(cond).length >= 2) return fromMol(cond, { cond: t });
    // ring-closing SMILES such as C1CCCCC1 (no H written, a digit used twice)
    if (!/H/.test(t.replace(/\[[^\]]*\]/g, "")) && /(\d).*\1/.test(t) && /^[A-Za-z0-9()=#\[\]+\-@%]+$/.test(t)) { try { const m = C.parseSmiles(t); if (C.findRings(m).length) return fromMol(m, {}); } catch (e) { if (!e.chem) throw e; } }
    const s = solveLewis(t);
    // acids like HNO3: the H sits on an O, so use the known structure instead of one central atom
    if (!s.err && !cond) { const fc = C.formulaCandidates(t); if (fc.length === 1 && centersOf(fc[0].mol).length >= 2) return fromMol(fc[0].mol, { name: fc[0].name, cond: fc[0].cond }); }
    if (!s.err) return { kind: "single", sol: s };
    if (cond) return fromMol(cond, { cond: t });
    if (looksSmiles(t)) { try { const m = C.parseSmiles(t); return Object.assign(fromMol(m, {}), { smiles: true }); } catch (e) { if (!e.chem) throw e; } }
    return { err: s.err };
  }
  function editDistance(a, b) {
    const d = Array.from({ length: a.length + 1 }, (_, i) => [i]);
    for (let j = 1; j <= b.length; j++) d[0][j] = j;
    for (let i = 1; i <= a.length; i++) for (let j = 1; j <= b.length; j++) d[i][j] = Math.min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1));
    return d[a.length][b.length];
  }
  const optOf = r => r.kind === "org" ? { label: r.sol.prettyCond, sub: r.sol.name, key: "o" + C.molHash(r.sol.mol), run: r } : { label: r.sol.pretty, sub: r.sol.name || nameOfFormula(r.sol.pretty), key: "s" + r.sol.pretty, run: r };
  function nameOfFormula(p) { const e = C.LIB.find(x => pretty(x.cond) === p); return e ? e.name : null; }
  // Decide what the student most likely meant. Returns one of:
  //   { kind: "single" | "org", sol }   solved directly
  //   { kind: "ask", opts }             suggestions to click
  //   { kind: "err", msg }
  function interpret(raw) {
    const t = raw.trim().replace(/[₀-₉]/g, d => A_SUBS.indexOf(d));
    if (!t) return { kind: "err", msg: "Type a molecule first, like SF4 or CH3CH2OH." };
    const exact = tryExact(t);
    // a short all-letter SMILES like "CN" could mean something else, so ask instead of assuming
    if (exact.kind && !(exact.smiles && /^[A-Z][A-Za-z]{0,3}$/.test(t))) return exact;
    const opts = [], seen = new Set();
    const push = o => { if (o && !seen.has(o.key)) { seen.add(o.key); opts.push(o); } };
    const cands = f => C.formulaCandidates(f).forEach(c => push(optOf(fromMol(c.mol, { name: c.name, cond: c.cond }))));
    if (exact.kind) push(optOf(exact));
    cands(t);
    const cf = C.caseFix(t), variants = [cf, cf && C.zeroFix(cf), C.caseFix(C.zeroFix(t))].filter((v, i, a) => v && v !== t && a.indexOf(v) === i);
    variants.forEach(v => { const r = tryExact(v); if (r.kind) push(optOf(r)); else cands(v); });
    if (/^[a-z][a-z0-9 ,\-]{3,}$/i.test(t)) {
      const q = t.toLowerCase();
      Object.keys(C.byName).map(n => ({ n, d: n.startsWith(q) ? 0.5 : editDistance(q, n) })).filter(x => x.d <= (q.length >= 7 ? 2 : 1)).sort((x, y) => x.d - y.d).slice(0, 4)
        .forEach(x => { const e = C.byName[x.n]; push(optOf(fromMol(e.mol, { name: e.name, cond: e.cond }))); });
    }
    if (opts.length) return { kind: "ask", opts: opts.slice(0, 6) };
    return { kind: "err", msg: exact.err && !/single atom|Type a/.test(exact.err) && /^[A-Z]/.test(t) ? exact.err : `Couldn't read "${t}". Try a formula (SF4, CH3CH2OH), a name (ethanol), or build it with the Build button.` };
  }

  // ---------- The solution: structure, steps and summary ----------
  function atomShape(mol, i) {
    const a = mol.atoms[i], b = a.nb.length, e = a.lp, info = shapeInfo(b, e);
    const ring = C.findRings(mol).find(r => r.length <= 4 && r.includes(i));
    return { b, e, sn: b + e, title: b >= 2 ? viewTitle(b, e) : null, first: b >= 2 ? titleCase(app.EG[b + e]) : null, second: b >= 2 ? titleCase(info.name) : null, ang: ring ? (ring.length === 3 ? "60° in the ring" : "90° in the ring") : info.ang };
  }
  function makeSol(mol, meta) {
    const A = mol.atoms, P2 = C.layout2D(mol), G = C.geometry(mol, P2), fg = C.functionalGroups(mol), centers = centersOf(mol);
    const h = C.hill(mol), q = mol.charge, qs = q ? (Math.abs(q) > 1 ? Math.abs(q) : "") + (q > 0 ? "+" : "-") : "";
    const cond = meta.cond || h.text + (q ? "^" + qs : ""), prettyCond = pretty(cond), name = meta.name;
    // labels like C1, C2, O for the central atoms
    const lab = {}, perEl = {}; centers.forEach(i => { perEl[A[i].el] = (perEl[A[i].el] || 0) + 1; });
    const seenEl = {}; centers.forEach(i => { const el = A[i].el; seenEl[el] = (seenEl[el] || 0) + 1; lab[i] = perEl[el] > 1 ? el + seenEl[el] : el; });
    const sol = { org: true, mol, P2, geo: G.geo, pol: G.pol, fg, centers, lab, name, cond, prettyCond, pretty: prettyCond + (name ? ` (${name})` : ""), raw: "org:" + C.molHash(mol) + cond, sel: null };
    const order = Object.keys(h.counts).sort((x, y) => (x === "C" ? -2 : x === "H" && h.counts.C ? -1 : 0) - (y === "C" ? -2 : y === "H" && h.counts.C ? -1 : 0) || (x < y ? -1 : 1));
    const col = {}; order.forEach((el, k) => { col[el] = ELCOL[k % ELCOL.length]; });
    const total = A.reduce((t, a) => t + C.VAL[a.el], 0) - q, nB = mol.bonds.length, left = total - 2 * nB;
    // the stage before double bonds: each extra bond starts as a lone pair on one of its two atoms
    const inter = A.map(a => a.lp), multi = [];
    mol.bonds.forEach((b, bi) => {
      if (b.order < 2) return;
      const ea = C.EN[A[b.a].el], eb = C.EN[A[b.b].el];
      const donor = ea !== eb ? (ea > eb ? b.a : b.b) : (A[b.a].nb.length <= A[b.b].nb.length ? b.a : b.b), acc = donor === b.a ? b.b : b.a;
      inter[donor] += b.order - 1; multi.push({ bi, donor, acc, order: b.order });
    });
    const eOf = (i, lp) => 2 * A[i].nb.length + 2 * lp[i];
    const short = A.map((a, i) => i).filter(i => A[i].el !== "H" && eOf(i, inter) < (A[i].el === "B" ? 6 : 8));
    const steps = [], S = (name, draw, view, tally, text) => steps.push({ name, draw, view, tally, text });
    const colF = order.map(el => `<span style="color:${col[el]}">${el}${C.sub(h.counts[el])}</span>`).join("") + (q ? `<sup>${qs}</sup>` : "");

    // 1
    const rows = order.map(el => `<tr><td style="color:${col[el]};font-weight:700">${el}</td><td>${C.VAL[el]} valence × ${h.counts[el]}</td><td>= ${C.VAL[el] * h.counts[el]}</td></tr>`).join("");
    const qrow = q ? `<tr><td></td><td>${q > 0 ? `${qs} charge: remove` : `${qs} charge: add`}</td><td>${q > 0 ? "−" : "+"} ${Math.abs(q)}</td></tr>` : "";
    S("Count the valence electrons", { phase: "atoms", colors: col }, null, `${total} valence electrons`,
      `<div class="sv-formula">${colF}</div>${cond !== h.text ? `<p class="sv-note" style="margin:0 0 6px">${prettyCond} written as a count of atoms.</p>` : ""}<table>${rows}${qrow}<tr class="tot"><td></td><td>Total</td><td>= ${total}</td></tr></table>`);
    // 2
    const hasRing = fg.rings.length > 0, cl = centers.map(i => lab[i]);
    const makers = [["C", 4], ["N", 3], ["O", 2], ["S", 2], ["P", 3]].filter(([el]) => h.counts[el]).map(([el, n]) => `${el} makes ${n}`).join(", ");
    const ends = ["H", "F", "Cl", "Br", "I"].filter(el => h.counts[el]);
    S("Connect the atoms", { phase: "skeleton", centers: true }, null, `${pl(centers.length, "central atom")}: ${cl.join(", ")}`,
      `There is more than one central atom, so build a backbone first.<br><br>${makers ? `<b>${makers}</b> bonds, so ${order.filter(e => !ends.includes(e)).length > 1 ? "these atoms link" : "it links"} into the ${hasRing ? "ring" : "chain"}.<br>` : ""}${ends.length ? `<b>${ends.join(", ")}</b> make${ends.length === 1 ? "s" : ""} only 1 bond, so ${ends.length === 1 ? "it goes" : "they go"} on the outside.<br>` : ""}${/^[A-Z(]/.test(cond) && cond !== h.text && !/ring/.test(cond) ? `<br>The formula <b>${prettyCond}</b> gives the order: each carbon is written with the atoms attached to it.` : ""}<br><br>Central atoms (circled): <b>${cl.join(", ")}</b>.`);
    // 3
    S("Draw single bonds", { phase: "skeleton" }, null, `${total} − ${2 * nB} = ${left} electrons left`,
      `Each line is one bond = 2 shared electrons.<br><br>${nB} bonds × 2 = <b>${2 * nB}</b> electrons used.<br>${total} − ${2 * nB} = <b>${left}</b> left to place.`);
    // 4
    const lpEls = {}; A.forEach((a, i) => { if (inter[i]) (lpEls[a.el] = lpEls[a.el] || []).push(inter[i]); });
    const lpList = Object.keys(lpEls).sort((x, y) => C.EN[y] - C.EN[x]).map(el => { const u = [...new Set(lpEls[el])]; return `<tr><td><b>${el}</b></td><td>${u.length === 1 ? pl(u[0], "lone pair") + (lpEls[el].length > 1 ? " each" : "") : u.sort().join(" or ") + " lone pairs"}</td></tr>`; }).join("");
    S("Fill the octets with lone pairs", { phase: "inter", inter, short }, null, left ? `${left} electrons placed as ${pl(left / 2, "lone pair")}` : "0 electrons left",
      left ? `Place the ${left} leftover electrons as lone pairs until each atom has 8. Start with the most electronegative atoms. H is full with 2.<table>${lpList}</table>${short.length ? `<span class="warn">Still short of 8:</span> ${[...new Set(short.map(i => lab[i] || A[i].el))].join(", ")} (dashed circle).` : `<span class="ok">Every atom is full.</span>`}`
        : `No electrons are left over, and none are needed: every C already has 8 from its four bonds, and every H has 2.`);
    // 5
    let t5;
    if (!multi.length) t5 = `Every atom has a full octet (H has 2), so no double or triple bonds are needed.`;
    else {
      const kinds = {}; multi.forEach(mb => {
        const d = A[mb.donor].el, a = A[mb.acc].el, expanded = C.PERIOD[a] >= 3 && eOf(mb.acc, inter) >= 8;
        const k = `${a}|${d}|${mb.order}|${expanded}`; kinds[k] = kinds[k] || { a, d, order: mb.order, expanded, n: 0 }; kinds[k].n++;
      });
      t5 = Object.values(kinds).map(k => k.expanded
        ? `<b>${k.a}</b> is in period 3, so it can hold more than 8. A lone pair from ${k.d} moves in to make a <b>${k.a}=${k.d}</b> double bond, which brings the formal charges to 0.`
        : `<b>${k.a}</b> has only ${8 - 2 * (k.order - 1)} electrons. ${k.order === 2 ? "A lone pair" : "Two lone pairs"} from the neighboring ${k.d} ${k.order === 2 ? "moves" : "move"} in between them: a <b>${k.a}${k.order === 2 ? "=" : "≡"}${k.d}</b> ${k.order === 2 ? "double" : "triple"} bond${k.n > 1 ? ` (${k.n} of these)` : ""}.`).join("<br><br>")
        + (fg.groups.some(g => g.key === "aromatic") ? `<br><br>In the ring the double bonds alternate: single, double, single, double.` : "") + `<br><br>The new bonds are highlighted.`;
    }
    S(multi.length ? "Short of 8? Make double or triple bonds" : "Check for double or triple bonds", { phase: "final", hlBonds: multi.map(m => m.bi) }, null, multi.length ? pl(multi.length, "multiple bond") + " made" : "All single bonds", t5);
    // 6
    const drawn = 2 * A.reduce((t, a) => t + a.lp, 0) + 2 * mol.bonds.reduce((t, b) => t + b.order, 0);
    const big = A.filter(a => a.e > 8), bshort = A.filter(a => a.el === "B" && a.e === 6), fcs = A.map((a, i) => ({ a, i })).filter(x => x.a.charge);
    S("Check the structure", { phase: "final", fc: true }, null, fcs.length ? `Formal charges: ${fcs.map(x => `${x.a.el} ${x.a.charge > 0 ? "+" : "−"}${Math.abs(x.a.charge)}`).join(", ")}` : "All formal charges are 0",
      `<b>1. Total electrons.</b> Count every dot and line: ${drawn}. Needed: ${total}. <span class="ok">✓</span><br><br><b>2. Octets.</b> ${big.length ? `Every atom has 8 except ${[...new Set(big.map(a => a.el))].join(", ")}, which holds ${big[0].e} (allowed in period 3 and below).` : bshort.length ? "Every atom has 8 except B, which is stable with 6." : "Every atom has 8"}${h.counts.H ? (big.length || bshort.length ? " H has 2." : "; every H has 2.") : big.length || bshort.length ? "" : "."} <span class="ok">✓</span><br><br><b>3. Formal charges.</b> valence − dots − lines.<br>${fcs.length ? fcs.map(x => `${x.a.el}: ${C.VAL[x.a.el]} − ${2 * x.a.lp} − ${x.a.bondSum} = <b>${x.a.charge > 0 ? "+" : "−"}${Math.abs(x.a.charge)}</b>`).join("<br>") + `<br>Every other atom is 0. ${q ? `They add up to the ion's charge, ${qs}.` : "They add up to 0."}` : "Every atom works out to 0."} <span class="ok">✓</span>`);
    // 7 (carbon compounds only)
    const fgHtml = () => {
      const by = {}; fg.groups.forEach(g => { by[g.key] = by[g.key] || { g, n: 0 }; by[g.key].n++; });
      return Object.values(by).map(x => `<div class="fg"><span class="fgdot" style="background:${x.g.color}"></span><div><b>${x.g.name}</b>${x.n > 1 ? ` ×${x.n}` : ""} <code>${x.g.formula}</code><br><span>${x.g.about}</span></div></div>`).join("");
    };
    const fgNames = [...new Set(fg.groups.map(g => g.name.replace(/ \(.*/, "").toLowerCase()))];
    if (h.counts.C) {
      const none = fg.family === "alkane" ? `Only C–C single bonds and C–H bonds. That makes this an <b>alkane</b>: a hydrocarbon with no functional group.` : fg.family === "cycloalkane" ? `Only C–C single bonds and C–H bonds, joined in a ring. That makes this a <b>cycloalkane</b>, with no functional group.` : `No common functional group here.`;
      S("Name the functional groups", { phase: "final", groups: true }, "groups", fg.groups.length ? titleCase(fgNames.join(", ")) : fg.family ? titleCase(fg.family) : "No functional group",
        fg.groups.length ? `A functional group is a small cluster of atoms that gives the molecule its chemical behavior.${fgHtml()}${fg.ringNote ? `<p class="sv-note">The atoms also form a ring.</p>` : ""}` : none);
    }
    // 8-9
    const sig = {}; centers.forEach(i => { const s = atomShape(mol, i), k = `${A[i].el}|${s.b}|${s.e}|${s.ang}`; (sig[k] = sig[k] || { s, el: A[i].el, labs: [] }).labs.push(lab[i]); });
    const squash = labs => { if (labs.length <= 3) return labs.join(", "); const m = labs.map(l => l.match(/^([A-Za-z]+)(\d+)$/)); if (m.every(Boolean) && m.every((x, k) => !k || +x[2] === +m[k - 1][2] + 1)) return `${labs[0]}–${labs[labs.length - 1]}`; return labs.join(", "); };
    const groups = Object.values(sig), anyMulti = multi.length > 0;
    S("Count the domains on each central atom", { phase: "final", centers: true, labels: true }, "shape", groups.map(g => `${squash(g.labs)}: ${g.s.sn}`).join(" · "),
      `Do the domain count once for <b>each</b> central atom. A bonded atom is one domain${anyMulti ? " (a double or triple bond still counts as one)" : ""}. A lone pair on that atom is one domain.<table class="grid"><tr><th>Atom</th><th>Bonded atoms</th><th>Lone pairs</th><th>Domains</th></tr>${groups.map(g => `<tr><td><b>${squash(g.labs)}</b></td><td>${g.s.b}</td><td>${g.s.e}</td><td><b>${g.s.sn}</b></td></tr>`).join("")}</table>`);
    S("Name the shape at each central atom", { phase: "final", centers: true, labels: true }, "shape", groups.map(g => `${squash(g.labs)}: ${g.s.second}`).join(" · "),
      `A molecule with several central atoms has no single shape name. Each central atom gets its own: domains give the first name, bonded atoms vs. lone pairs give the second.<table class="grid"><tr><th>Atom</th><th>First name</th><th>Second name</th><th>Angle</th></tr>${groups.map(g => `<tr><td><b>${squash(g.labs)}</b></td><td>${g.s.first}</td><td><b>${g.s.second}</b></td><td>${g.s.ang}</td></tr>`).join("")}</table><p class="sv-note">Click any atom in the 3D model or the drawing to see its shape.</p>`);
    // 10-11
    const types = {}; G.pol.bonds.forEach(b => { const x = A[b.pos].el, y = A[b.neg].el, k = x + "–" + y; types[k] = types[k] || { k, x, y, abs: b.abs, cls: b.cls }; });
    const tl = Object.values(types).sort((x, y) => y.abs - x.abs), polar = tl.filter(t => t.cls !== "non");
    S("Bond polarity (electronegativity)", { phase: "final", pol: true }, "bonds", tl.map(t => `${t.k}: ${POLNAME[t.cls]}`).join(" · "),
      `In each bond, the atom with the higher <b>electronegativity (EN)</b> pulls the shared electrons toward itself (δ−). The other atom becomes δ+.<table>${tl.map(t => `<tr><td><b>${t.k}</b></td><td>${C.EN[t.x].toFixed(2)} vs ${C.EN[t.y].toFixed(2)}</td><td>ΔEN = ${t.abs.toFixed(2)}</td><td style="color:${POLCOL[t.cls]};font-weight:700">${POLNAME[t.cls]}</td></tr>`).join("")}</table><p class="sv-note">ΔEN under 0.4: nonpolar bond · 0.4 to 1.7: polar bond · over 1.7: very polar.</p>${polar.length ? "The arrows point toward the atom that pulls harder (δ−)." : "No bond has a big enough difference to be polar."}`);
    const P = G.pol, pb = polar.map(t => t.k).join(", "), negEls = [...new Set(polar.map(t => t.y))].join(" and ");
    const chainC = A.filter(a => a.el === "C" && a.nb.every(n => A[n.j].el === "C" || A[n.j].el === "H")).length;
    let why;
    if (!P.anyPolar) why = `Every bond is nonpolar (${tl.map(t => t.k).join(", ")}). Nothing pulls the electrons to one side.`;
    else if (P.polar) why = `The polar bonds (${pb}) pull electrons toward ${negEls}. The pulls point in different directions and don't cancel, so one side of the molecule is slightly negative and the other slightly positive.${chainC >= 3 ? `<br><br>The carbon–hydrogen part of the molecule is nonpolar. Only the end with ${negEls} is polar.` : ""}${P.twisted ? `<p class="sv-note">This molecule can twist around its single bonds. In almost every position the pulls don't cancel.</p>` : ""}`;
    else why = `It has polar bonds (${pb}), but they are arranged symmetrically and pull in opposite directions. The pulls cancel.`;
    S("Molecular polarity: do the pulls cancel?", { phase: "final", pol: true }, "polar", `${prettyCond} is ${P.polar ? "POLAR" : "NONPOLAR"}`,
      `<div class="pol ${P.polar ? "pol-yes" : "pol-no"}">${P.polar ? "POLAR" : "NONPOLAR"}</div>${why}${q ? `<p class="sv-note">This is an ion, so it also carries a full ${qs} charge.</p>` : ""}`);
    sol.steps = steps;
    // finished-structure view: everything on one screen
    sol.finalSteps = [{ name: name ? titleCase(name) : prettyCond, final: true, draw: { phase: "final", fc: true, groups: true, centers: false, labels: true }, view: "final", tally: `${h.pretty}${q ? qs : ""} · ${total} valence electrons`,
      text: `<div class="sv-formula">${prettyCond}</div>${h.counts.C ? (fg.groups.length ? fgHtml() : `<p style="margin:0 0 6px">${fg.family ? titleCase(fg.family) + " (no functional group)" : "No functional group"}</p>`) : ""}<table class="grid"><tr><th>Atom</th><th>Domains</th><th>Shape</th><th>Angle</th></tr>${groups.map(g => `<tr><td><b>${squash(g.labs)}</b></td><td>${g.s.sn} (${g.s.b} + ${g.s.e} LP)</td><td>${g.s.title}</td><td>${g.s.ang}</td></tr>`).join("")}</table><div class="pol ${P.polar ? "pol-yes" : "pol-no"}" style="margin-top:8px">${P.polar ? "POLAR" : "NONPOLAR"}</div>` }];
    return sol;
  }

  // ---------- 2D Lewis drawing ----------
  const S2 = 46, TAU = Math.PI * 2;
  function gapAngles(used, k) {
    if (!k) return [];
    if (!used.length) return Array.from({ length: k }, (_, q) => -Math.PI / 2 + q * TAU / k);
    const u = used.map(a => ((a % TAU) + TAU) % TAU).sort((x, y) => x - y);
    const gaps = u.map((a, i) => ({ start: a, size: (i + 1 < u.length ? u[i + 1] : u[0] + TAU) - a, n: 0 }));
    for (let q = 0; q < k; q++) gaps.reduce((b, g) => g.size / (g.n + 1) > b.size / (b.n + 1) + 1e-6 ? g : b).n++;
    const out = []; gaps.forEach(g => { for (let j = 1; j <= g.n; j++) out.push(g.start + g.size * j / (g.n + 1)); });
    return out;
  }
  function draw(sol, d) {
    const svg = $("svSvg"), mol = sol.mol, A = mol.atoms, X = sol.P2.map(p => [p[0] * S2, -p[1] * S2]);
    const xs = X.map(p => p[0]), ys = X.map(p => p[1]);
    const w = Math.max(380, Math.max(...xs) - Math.min(...xs) + 90), hh = Math.max(300, Math.max(...ys) - Math.min(...ys) + 90);
    svg.setAttribute("viewBox", `${((Math.max(...xs) + Math.min(...xs)) / 2 - w / 2).toFixed(0)} ${((Math.max(...ys) + Math.min(...ys)) / 2 - hh / 2).toFixed(0)} ${w.toFixed(0)} ${hh.toFixed(0)}`);
    const f = v => v.toFixed(1); let g = "";
    const final = d.phase === "final", lp = d.phase === "inter" ? d.inter : final ? A.map(a => a.lp) : A.map(() => 0);
    if (d.groups) sol.fg.groups.forEach(gr => {
      const set = new Set(gr.atoms);
      mol.bonds.forEach(b => { if (set.has(b.a) && set.has(b.b)) g += `<line x1="${f(X[b.a][0])}" y1="${f(X[b.a][1])}" x2="${f(X[b.b][0])}" y2="${f(X[b.b][1])}" stroke="${gr.color}" stroke-width="24" stroke-linecap="round" opacity="0.28"/>`; });
      gr.atoms.forEach(i => { g += `<circle cx="${f(X[i][0])}" cy="${f(X[i][1])}" r="12" fill="${gr.color}" opacity="0.28"/>`; });
    });
    if (d.phase !== "atoms") mol.bonds.forEach((b, bi) => {
      const p = X[b.a], q = X[b.b], dx = q[0] - p[0], dy = q[1] - p[1], L = Math.hypot(dx, dy) || 1, ux = dx / L, uy = dy / L;
      const ra = A[b.a].el.length > 1 ? 13 : 10, rb = A[b.b].el.length > 1 ? 13 : 10, o = final ? b.order : 1, hl = d.hlBonds && d.hlBonds.includes(bi);
      (o === 1 ? [0] : o === 2 ? [-3, 3] : [-5, 0, 5]).forEach(off => { g += `<line x1="${f(p[0] + ux * ra - uy * off)}" y1="${f(p[1] + uy * ra + ux * off)}" x2="${f(q[0] - ux * rb - uy * off)}" y2="${f(q[1] - uy * rb + ux * off)}" stroke="${hl ? "#ffd166" : "#c9d3e3"}" stroke-width="${hl ? 2.6 : 2}" stroke-linecap="round"/>`; });
      if (d.pol && final) {
        const bp = sol.pol.bonds[bi]; if (bp.cls !== "non") {
          const s = X[bp.pos], e = X[bp.neg], vx = (e[0] - s[0]) / L, vy = (e[1] - s[1]) / L, nx = -vy, ny = vx, off = 9, a0 = [s[0] + vx * 11 + nx * off, s[1] + vy * 11 + ny * off], a1 = [e[0] - vx * 11 + nx * off, e[1] - vy * 11 + ny * off], c = POLCOL[bp.cls];
          g += `<line x1="${f(a0[0])}" y1="${f(a0[1])}" x2="${f(a1[0])}" y2="${f(a1[1])}" stroke="${c}" stroke-width="1.8"/><path d="M${f(a1[0])} ${f(a1[1])} L${f(a1[0] - vx * 6 + nx * 3.5)} ${f(a1[1] - vy * 6 + ny * 3.5)} L${f(a1[0] - vx * 6 - nx * 3.5)} ${f(a1[1] - vy * 6 - ny * 3.5)}Z" fill="${c}"/><line x1="${f(a0[0] + vx * 3 + nx * 3.5)}" y1="${f(a0[1] + vy * 3 + ny * 3.5)}" x2="${f(a0[0] + vx * 3 - nx * 3.5)}" y2="${f(a0[1] + vy * 3 - ny * 3.5)}" stroke="${c}" stroke-width="1.8"/>`;
        }
      }
    });
    A.forEach((a, i) => {
      const [x, y] = X[i], used = d.phase === "atoms" ? [] : a.nb.map(n => Math.atan2(X[n.j][1] - y, X[n.j][0] - x));
      const central = sol.centers.includes(i), sel = sol.sel === i;
      if (d.centers && central) g += `<circle cx="${f(x)}" cy="${f(y)}" r="13" fill="none" stroke="#6d95ff" stroke-width="1.6"/>`;
      if (sel) g += `<circle cx="${f(x)}" cy="${f(y)}" r="15" fill="none" stroke="#ffd166" stroke-width="2.4"/>`;
      if (d.short && d.short.includes(i)) g += `<circle cx="${f(x)}" cy="${f(y)}" r="16" fill="none" stroke="#ff7b72" stroke-width="1.6" stroke-dasharray="4 3"/>`;
      g += `<text x="${f(x)}" y="${f(y + 6)}" text-anchor="middle" font-size="17" font-weight="700" fill="${d.colors ? d.colors[a.el] : a.el === "H" ? "#aeb8c8" : "#f1f4f9"}">${a.el}</text>`;
      const lpA = gapAngles(used, lp[i]);
      lpA.forEach(t => { const cx = x + 15 * Math.cos(t), cy = y + 15 * Math.sin(t), px = -Math.sin(t) * 3.6, py = Math.cos(t) * 3.6; g += `<circle cx="${f(cx + px)}" cy="${f(cy + py)}" r="2" fill="#ffd166"/><circle cx="${f(cx - px)}" cy="${f(cy - py)}" r="2" fill="#ffd166"/>`; });
      const extra = [];
      if (d.fc && a.charge) extra.push({ t: (Math.abs(a.charge) > 1 ? Math.abs(a.charge) : "") + (a.charge > 0 ? "+" : "−"), fc: true });
      if (d.labels && central && sol.lab[i] !== a.el) extra.push({ t: sol.lab[i].replace(/^[A-Za-z]+/, "") });
      const exA = gapAngles(used.concat(lpA), extra.length);
      extra.forEach((e, k) => {
        const r = e.fc ? 21 : 15, ex = x + r * Math.cos(exA[k]), ey = y + r * Math.sin(exA[k]);
        g += e.fc ? `<circle cx="${f(ex)}" cy="${f(ey)}" r="7" fill="#0e1117" stroke="#ff9f43" stroke-width="1.3"/><text x="${f(ex)}" y="${f(ey + 4)}" text-anchor="middle" font-size="11" font-weight="700" fill="#ff9f43">${e.t}</text>`
          : `<text x="${f(ex)}" y="${f(ey + 4)}" text-anchor="middle" font-size="11" font-weight="700" fill="#8fb0ff" stroke="#0e1117" stroke-width="3" paint-order="stroke">${e.t}</text>`;
      });
      if (d.phase !== "atoms") g += `<circle class="hit" data-i="${i}" cx="${f(x)}" cy="${f(y)}" r="13" fill="transparent"/>`;
    });
    svg.innerHTML = g;
  }
  $("svSvg").addEventListener("click", ev => { const t = ev.target.closest && ev.target.closest(".hit"); if (t) app.pick(+t.dataset.i); });

  // ---------- 3D ball-and-stick model ----------
  const T3 = window.THREE;
  const V3 = p => new T3.Vector3(p[0], p[2], p[1]); // the flat drawing stands upright, so turning the model shows its front
  function selInfo(sol) {
    if (sol.sel === null) return "";
    const a = sol.mol.atoms[sol.sel], s = atomShape(sol.mol, sol.sel), nm = sol.lab[sol.sel] || a.el;
    return s.title ? `<b style="color:#ffd166">${nm}: ${s.title}</b><span>${pl(s.sn, "domain")} (${pl(s.b, "bonded atom")}, ${pl(s.e, "lone pair")}) · ${s.ang}</span>` : `<b style="color:#ffd166">${nm}: end atom</b><span>Bonded to one atom, so it has no shape of its own.</span>`;
  }
  function overlay(sol, view) {
    if (sol.sel !== null) return selInfo(sol);
    const title = sol.name ? titleCase(sol.name) : sol.prettyCond;
    const pol = `<b style="color:${sol.pol.polar ? "#ff6b6b" : "#4cc472"}">${sol.pol.polar ? "Polar" : "Nonpolar"}</b> · `;
    return (view === "polar" || view === "final" ? pol : "") + title + `<span>${sol.name ? sol.prettyCond + " · " : ""}Click an atom to see its shape</span>`;
  }
  function build3D(sol, view) {
    if (!M.ok) return;
    while (M.g.children.length) M.g.remove(M.g.children[0]);
    M.labels = []; M.pickable = [];
    const A = sol.mol.atoms, pos = sol.geo.pos.map(V3), UP = new T3.Vector3(0, 1, 0), big = A.length > 16;
    M.dist = Math.max(7.6, sol.geo.radius * 2.3 + 3.2);
    A.forEach((a, i) => {
      const r = a.el === "H" ? 0.2 : 0.3 + (C.PERIOD[a.el] - 2) * 0.05;
      const mesh = new T3.Mesh(new T3.SphereGeometry(r, 28, 20), new T3.MeshPhongMaterial({ color: CPK[a.el] ?? 0x9aa4b5, shininess: 60 }));
      mesh.position.copy(pos[i]); mesh.userData.i = i; M.g.add(mesh); M.pickable.push(mesh);
      if (a.el !== "H" || !big) M.labels.push({ p: pos[i].clone(), t: a.el, cls: a.el === "H" ? "hl" : "" });
    });
    sol.mol.bonds.forEach(b => {
      const p = pos[b.a], q = pos[b.b], d = q.clone().sub(p), L = d.length(); d.normalize();
      // double bonds lie flat in the plane of the atoms around them
      const other = A[b.a].nb.find(n => n.j !== b.b) || A[b.b].nb.find(n => n.j !== b.a);
      let perp = other ? pos[other.j].clone().sub(A[b.a].nb.includes(other) ? p : q) : new T3.Vector3(0, 0, 1);
      perp.addScaledVector(d, -perp.dot(d)); if (perp.length() < 0.05) { perp.set(0, 0, 1).addScaledVector(d, -d.z); if (perp.length() < 0.05) perp.set(1, 0, 0); } perp.normalize();
      (b.order === 1 ? [0] : b.order === 2 ? [-0.075, 0.075] : [-0.115, 0, 0.115]).forEach(o => {
        const cyl = new T3.Mesh(new T3.CylinderGeometry(b.order === 1 ? 0.07 : 0.042, b.order === 1 ? 0.07 : 0.042, L, 12), new T3.MeshPhongMaterial({ color: 0x8fa0b8 }));
        cyl.position.copy(p).addScaledVector(d, L / 2).addScaledVector(perp, o); cyl.quaternion.setFromUnitVectors(UP, d); M.g.add(cyl);
      });
    });
    sol.geo.lone.forEach((list, i) => list.forEach(lpP => {
      const d = V3(lpP).sub(pos[i]).normalize();
      const lobe = new T3.Mesh(app.geo.lobe, new T3.MeshPhongMaterial({ color: 0xffcf5a, transparent: true, opacity: 0.4, depthWrite: false }));
      lobe.position.copy(pos[i]).addScaledVector(d, 0.52); lobe.quaternion.setFromUnitVectors(UP, d); lobe.scale.set(0.24, 0.4, 0.24); M.g.add(lobe);
      const pp = new T3.Vector3(0, 0, 1); if (Math.abs(d.z) > 0.9) pp.set(1, 0, 0); pp.cross(d).normalize().multiplyScalar(0.075);
      [1, -1].forEach(sg => { const dot = new T3.Mesh(app.geo.dot, new T3.MeshBasicMaterial({ color: 0xfff1c4 })); dot.scale.setScalar(0.8); dot.position.copy(pos[i]).addScaledVector(d, 0.62).addScaledVector(pp, sg); M.g.add(dot); });
    }));
    const halo = (i, color, r) => { const h = new T3.Mesh(new T3.SphereGeometry(r, 24, 18), new T3.MeshBasicMaterial({ color, transparent: true, opacity: 0.26, depthWrite: false })); h.position.copy(pos[i]); M.g.add(h); };
    if (view === "groups" || view === "final") sol.fg.groups.forEach(gr => {
      gr.atoms.forEach(i => halo(i, gr.color, A[i].el === "H" ? 0.36 : 0.52));
      if (view === "groups") { const c = new T3.Vector3(); gr.atoms.forEach(i => c.add(pos[i])); c.multiplyScalar(1 / gr.atoms.length); c.z += 0.95; M.labels.push({ p: c, t: gr.name.replace(/ \(.*/, ""), cls: "grp", color: gr.color }); }
    });
    if (view === "shape" && sol.sel === null && sol.centers.length <= 8) sol.centers.forEach(i => { const s = atomShape(sol.mol, i); M.labels.push({ p: pos[i].clone().add(new T3.Vector3(0, 0, 0.62)), t: s.second.toLowerCase(), cls: "ang" }); });
    if (view === "bonds" || view === "polar") {
      const P = sol.pol, sign = {};
      P.bonds.forEach(b => {
        if (b.cls === "non") return;
        [[b.neg, -1], [b.pos, 1]].forEach(([i, s]) => { sign[i] = sign[i] === undefined || sign[i] === s ? s : 0; });
        const p = pos[b.pos], q = pos[b.neg], d = q.clone().sub(p), L = d.length(); d.normalize();
        const ref = Math.abs(d.z) > 0.9 ? new T3.Vector3(1, 0, 0) : new T3.Vector3(0, 0, 1), perp = ref.addScaledVector(d, -ref.dot(d)).normalize().multiplyScalar(0.3);
        app.arrow3(p.clone().addScaledVector(d, 0.38).add(perp), p.clone().addScaledVector(d, L - 0.38).add(perp), POLCOL[b.cls], 0.03 + 0.025 * Math.min(2, b.abs));
      });
      if (!big) Object.keys(sign).forEach(i => { if (sign[i]) { const out = pos[i].clone(); const n = out.length() > 0.2 ? out.clone().normalize() : new T3.Vector3(0, 0, 1); M.labels.push({ p: pos[i].clone().addScaledVector(n, 0.5), t: "δ" + (sign[i] < 0 ? "−" : "+"), cls: "dl" }); } });
      if (view === "polar") {
        if (P.polar) { const v = V3(P.net).normalize(), len = Math.min(3, sol.geo.radius + 0.6); app.arrow3(v.clone().multiplyScalar(-len * 0.5), v.clone().multiplyScalar(len * 0.9), "#c792ea", 0.07); M.labels.push({ p: v.clone().multiplyScalar(len * 0.9 + 0.35), t: "net dipole", cls: "net" }); }
        else if (P.anyPolar) M.labels.push({ p: new T3.Vector3(0, 0, -(sol.geo.radius * 0.6 + 1.2)), t: "pulls cancel", cls: "cancel" });
      }
    }
    if (sol.sel !== null) {
      const i = sol.sel, s = atomShape(sol.mol, i); halo(i, 0xffd166, A[i].el === "H" ? 0.4 : 0.62);
      if (s.title) {
        A[i].nb.forEach(n => halo(n.j, 0xffffff, A[n.j].el === "H" ? 0.3 : 0.42));
        // one bond-angle arc
        if (A[i].nb.length >= 2) {
          const a = pos[A[i].nb[0].j].clone().sub(pos[i]).normalize(), c = pos[A[i].nb[1].j].clone().sub(pos[i]).normalize(), ang = a.angleTo(c), arc = [];
          if (ang < 3.05) { for (let k = 0; k <= 20; k++) { const t = k / 20; arc.push(a.clone().multiplyScalar(Math.sin((1 - t) * ang)).add(c.clone().multiplyScalar(Math.sin(t * ang))).divideScalar(Math.sin(ang)).normalize().multiplyScalar(0.72).add(pos[i])); }
            M.g.add(new T3.Line(new T3.BufferGeometry().setFromPoints(arc), new T3.LineBasicMaterial({ color: 0x9fe3ff }))); M.labels.push({ p: arc[10].clone().sub(pos[i]).multiplyScalar(1.5).add(pos[i]), t: s.ang.replace(/ in the ring/, ""), cls: "ang" }); }
        }
      }
    }
  }
  // click (not drag) an atom in the 3D view to select it
  if (M.ok) {
    const cv = $("sv3"), ray = new T3.Raycaster(); let down = null;
    cv.addEventListener("pointerdown", e => { down = { x: e.clientX, y: e.clientY }; });
    cv.addEventListener("pointerup", e => {
      if (!down || Math.hypot(e.clientX - down.x, e.clientY - down.y) > 5 || !M.pickable || !M.pickable.length || !app.isOrg()) { down = null; return; }
      down = null; const r = cv.getBoundingClientRect();
      ray.setFromCamera(new T3.Vector2((e.clientX - r.left) / r.width * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1), M.c);
      const hit = ray.intersectObjects(M.pickable)[0]; app.pick(hit ? hit.object.userData.i : null);
    });
  }

  // ---------- Click-to-build editor ----------
  const ED = { atoms: [], bonds: [], el: "C", tool: "add", hist: [], drag: null, W: 640, H: 300 };
  const edSvg = $("edSvg");
  const edSum = i => ED.bonds.reduce((t, b) => t + (b.a === i || b.b === i ? b.o : 0), 0);
  const edH = i => { const v = C.NORM[ED.atoms[i].el].find(x => x >= edSum(i)); return v === undefined ? -1 : v - edSum(i); };
  const edSave = () => { ED.hist.push(JSON.stringify({ a: ED.atoms, b: ED.bonds })); if (ED.hist.length > 60) ED.hist.shift(); };
  function edMol() {
    if (!ED.atoms.length) throw Object.assign(new Error("Add some atoms first."), { chem: true });
    const m = { atoms: ED.atoms.map(a => ({ el: a.el, charge: 0 })), bonds: ED.bonds.map(b => ({ a: b.a, b: b.b, order: b.o })) };
    const hc = ED.atoms.map((a, i) => { const h = edH(i); if (h < 0) throw Object.assign(new Error(`${a.el} has too many bonds.`), { chem: true }); return h; });
    hc.forEach((h, i) => { for (let k = 0; k < h; k++) { m.atoms.push({ el: "H", charge: 0 }); m.bonds.push({ a: i, b: m.atoms.length - 1, order: 1 }); } });
    // run it through the SMILES-free path: finalize by re-parsing through the engine's checker
    return C.finalizeMol(m);
  }
  function edRender() {
    let g = "";
    ED.bonds.forEach((b, bi) => {
      const p = ED.atoms[b.a], q = ED.atoms[b.b], dx = q.x - p.x, dy = q.y - p.y, L = Math.hypot(dx, dy) || 1, nx = -dy / L, ny = dx / L;
      (b.o === 1 ? [0] : b.o === 2 ? [-3, 3] : [-5, 0, 5]).forEach(o => { g += `<line x1="${p.x + nx * o}" y1="${p.y + ny * o}" x2="${q.x + nx * o}" y2="${q.y + ny * o}" stroke="#c9d3e3" stroke-width="2"/>`; });
      g += `<line data-b="${bi}" x1="${p.x}" y1="${p.y}" x2="${q.x}" y2="${q.y}" stroke="transparent" stroke-width="16"/>`;
    });
    if (ED.drag && ED.drag.to) { const p = ED.atoms[ED.drag.from]; g += `<line x1="${p.x}" y1="${p.y}" x2="${ED.drag.to.x}" y2="${ED.drag.to.y}" stroke="#6d95ff" stroke-width="2" stroke-dasharray="5 4"/>`; }
    ED.atoms.forEach((a, i) => {
      const h = edH(i), txt = a.el + (h > 0 ? "H" + (h > 1 ? A_SUBS[h] : "") : ""), wdt = txt.length * 9 + 8;
      g += `<rect x="${a.x - wdt / 2}" y="${a.y - 11}" width="${wdt}" height="22" rx="6" fill="#0e1117"/><text x="${a.x}" y="${a.y + 5.5}" text-anchor="middle" font-size="15" font-weight="700" fill="${h < 0 ? "#ff7b72" : "#f1f4f9"}">${txt}</text><circle data-a="${i}" cx="${a.x}" cy="${a.y}" r="15" fill="transparent"/>`;
    });
    if (!ED.atoms.length) g += `<text x="${ED.W / 2}" y="${ED.H / 2}" text-anchor="middle" font-size="15" fill="#9aa3b3">Click here to place the first atom</text>`;
    edSvg.innerHTML = g;
    let info = "";
    try { const m = edMol(), lib = C.byHash[C.molHash(m)]; info = `<b>${C.hill(m).pretty}</b>${lib ? " · " + lib.name : ""}`; $("edGo").disabled = false; }
    catch (e) { info = ED.atoms.length ? `<span class="warn">${e.chem ? (/connected/.test(e.message) ? "Connect all the atoms into one molecule." : /octet|impossible/.test(e.message) ? "One atom has the wrong number of bonds." : e.message) : "Not a valid structure yet."}</span>` : ""; $("edGo").disabled = true; }
    $("edInfo").innerHTML = info;
  }
  const edPt = ev => { const r = edSvg.getBoundingClientRect(); return { x: (ev.clientX - r.left) / r.width * ED.W, y: (ev.clientY - r.top) / r.height * ED.H }; };
  const edHit = p => ED.atoms.findIndex(a => Math.hypot(a.x - p.x, a.y - p.y) < 16);
  const edClash = (p, skip) => ED.atoms.some((a, i) => i !== skip && Math.hypot(a.x - p.x, a.y - p.y) < 24);
  const edIn = p => p.x > 16 && p.x < ED.W - 16 && p.y > 16 && p.y < ED.H - 16;
  function edSprout(i) {
    const a = ED.atoms[i], used = ED.bonds.filter(b => b.a === i || b.b === i).map(b => { const o = ED.atoms[b.a === i ? b.b : b.a]; return Math.atan2(o.y - a.y, o.x - a.x); });
    let cands = [];
    if (!used.length) cands = [0, Math.PI, -Math.PI / 6, Math.PI / 6];
    else if (used.length === 1) cands = [used[0] + TAU / 3, used[0] - TAU / 3, used[0] + Math.PI].sort((x, y) => Math.abs(a.y + 40 * Math.sin(x) - ED.H / 2) - Math.abs(a.y + 40 * Math.sin(y) - ED.H / 2));
    for (let k = 0; k < 12; k++) cands.push(k * TAU / 12);
    const score = t => Math.min(...used.map(u => { let d = Math.abs(((t - u) % TAU + TAU) % TAU); return d > Math.PI ? TAU - d : d; }), 9);
    const ok = cands.map(t => ({ t, p: { x: a.x + 40 * Math.cos(t), y: a.y + 40 * Math.sin(t) } })).filter(c => edIn(c.p) && !edClash(c.p, -1) && score(c.t) > 0.9);
    const pick = used.length >= 2 ? ok.sort((x, y) => score(y.t) - score(x.t))[0] : ok[0];
    if (!pick) return;
    edSave(); ED.atoms.push({ x: Math.round(pick.p.x), y: Math.round(pick.p.y), el: ED.el }); ED.bonds.push({ a: i, b: ED.atoms.length - 1, o: 1 });
  }
  function edRemoveAtom(i) { edSave(); ED.atoms.splice(i, 1); ED.bonds = ED.bonds.filter(b => b.a !== i && b.b !== i).map(b => ({ a: b.a > i ? b.a - 1 : b.a, b: b.b > i ? b.b - 1 : b.b, o: b.o })); }
  edSvg.addEventListener("pointerdown", ev => {
    ev.preventDefault(); const p = edPt(ev), hit = edHit(p), bEl = ev.target.dataset && ev.target.dataset.b;
    if (hit >= 0) { ED.drag = { from: hit, start: p, to: null, moved: false }; edSvg.setPointerCapture(ev.pointerId); return; }
    if (bEl !== undefined) { edSave(); const b = ED.bonds[+bEl]; if (ED.tool === "erase") ED.bonds.splice(+bEl, 1); else b.o = b.o % 3 + 1; edRender(); return; }
    if (ED.tool === "add" && edIn(p) && !edClash(p, -1)) { edSave(); ED.atoms.push({ x: Math.round(p.x), y: Math.round(p.y), el: ED.el }); edRender(); }
  });
  edSvg.addEventListener("pointermove", ev => {
    if (!ED.drag) return; const p = edPt(ev);
    if (Math.hypot(p.x - ED.drag.start.x, p.y - ED.drag.start.y) > 12) ED.drag.moved = true;
    if (!ED.drag.moved) return;
    const over = edHit(p), a = ED.atoms[ED.drag.from];
    if (over >= 0 && over !== ED.drag.from) ED.drag.to = { x: ED.atoms[over].x, y: ED.atoms[over].y, atom: over };
    else { const t = Math.round(Math.atan2(p.y - a.y, p.x - a.x) / (TAU / 12)) * (TAU / 12); ED.drag.to = { x: Math.round(a.x + 40 * Math.cos(t)), y: Math.round(a.y + 40 * Math.sin(t)) }; }
    edRender();
  });
  edSvg.addEventListener("pointerup", () => {
    const d = ED.drag; if (!d) return; ED.drag = null;
    if (!d.moved) { if (ED.tool === "erase") edRemoveAtom(d.from); else edSprout(d.from); }
    else if (d.to && ED.tool === "add") {
      if (d.to.atom !== undefined) { const ex = ED.bonds.find(b => (b.a === d.from && b.b === d.to.atom) || (b.b === d.from && b.a === d.to.atom)); edSave(); if (ex) ex.o = ex.o % 3 + 1; else ED.bonds.push({ a: d.from, b: d.to.atom, o: 1 }); }
      else if (edIn(d.to) && !edClash(d.to, -1)) { edSave(); ED.atoms.push({ x: d.to.x, y: d.to.y, el: ED.el }); ED.bonds.push({ a: d.from, b: ED.atoms.length - 1, o: 1 }); }
    }
    edRender();
  });
  function edRing(arom) {
    edSave(); let cx = ED.W / 2, cy = ED.H / 2;
    for (let k = 0; k < 8 && ED.atoms.some(a => Math.hypot(a.x - cx, a.y - cy) < 70); k++) cx = 70 + ((k * 137) % (ED.W - 140));
    const n0 = ED.atoms.length;
    for (let k = 0; k < 6; k++) ED.atoms.push({ x: Math.round(cx + 40 * Math.cos(Math.PI / 2 + k * TAU / 6)), y: Math.round(cy + 40 * Math.sin(Math.PI / 2 + k * TAU / 6)), el: "C" });
    for (let k = 0; k < 6; k++) ED.bonds.push({ a: n0 + k, b: n0 + (k + 1) % 6, o: arom && k % 2 === 0 ? 2 : 1 });
    edRender();
  }
  const edEls = ["C", "O", "N", "S", "P", "F", "Cl", "Br", "I"];
  $("edEls").innerHTML = edEls.map(el => `<button type="button" data-el="${el}"${el === "C" ? ' class="on"' : ""}>${el}</button>`).join("");
  const edMark = () => { $("edEls").querySelectorAll("button").forEach(b => b.classList.toggle("on", ED.tool === "add" && b.dataset.el === ED.el)); $("edErase").classList.toggle("on", ED.tool === "erase"); };
  $("edEls").addEventListener("click", ev => { const b = ev.target.closest("button"); if (!b) return; ED.el = b.dataset.el; ED.tool = "add"; edMark(); });
  $("edErase").addEventListener("click", () => { ED.tool = ED.tool === "erase" ? "add" : "erase"; edMark(); });
  $("edUndo").addEventListener("click", () => { const s = ED.hist.pop(); if (!s) return; const o = JSON.parse(s); ED.atoms = o.a; ED.bonds = o.b; edRender(); });
  $("edClear").addEventListener("click", () => { if (ED.atoms.length) edSave(); ED.atoms = []; ED.bonds = []; edRender(); });
  $("edBenz").addEventListener("click", () => edRing(true));
  $("edHex").addEventListener("click", () => edRing(false));
  $("edGo").addEventListener("click", () => { try { app.run(fromMol(edMol(), {}), "(built)"); } catch (e) { if (!e.chem) throw e; $("edInfo").innerHTML = `<span class="warn">${esc(e.message)}</span>`; } });
  edRender();

  return { interpret, draw, build3D, overlay, atomShape, pretty, fromMol, ED, edRender, edMol };
};
