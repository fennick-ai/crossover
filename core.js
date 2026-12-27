// Crossover core: meiosis with interference, testcrosses, map analysis.
(function (root) {
  const C = {};
  // seeded RNG (mulberry32)
  C.rng = function (seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  };
  // Real Drosophila loci. chr X / 2
  C.GENES = {
    y:  { id: 'y',  name: 'yellow body',      mut: 'yellow',    wt: 'grey',     trait: 'body',    chr: 'X', pos: 0.0 },
    w:  { id: 'w',  name: 'white eyes',       mut: 'white',     wt: 'red',      trait: 'eyes',    chr: 'X', pos: 1.5 },
    v:  { id: 'v',  name: 'vermilion eyes',   mut: 'vermilion', wt: 'red',      trait: 'eyes2',   chr: 'X', pos: 33.0 },
    m:  { id: 'm',  name: 'miniature wings',  mut: 'miniature', wt: 'long',     trait: 'wings',   chr: 'X', pos: 36.1 },
    f:  { id: 'f',  name: 'forked bristles',  mut: 'forked',    wt: 'straight', trait: 'bristle', chr: 'X', pos: 56.7 },
    b:  { id: 'b',  name: 'black body',       mut: 'black',     wt: 'grey',     trait: 'body',    chr: '2', pos: 48.5 },
    pr: { id: 'pr', name: 'purple eyes',      mut: 'purple',    wt: 'red',      trait: 'eyes',    chr: '2', pos: 54.5 },
    vg: { id: 'vg', name: 'vestigial wings',  mut: 'vestigial', wt: 'long',     trait: 'wings',   chr: '2', pos: 67.0 },
    c:  { id: 'c',  name: 'curved wings',     mut: 'curved',    wt: 'straight', trait: 'wings2',  chr: '2', pos: 75.5 },
    sp: { id: 'sp', name: 'speck',            mut: 'speck',     wt: 'plain',    trait: 'thorax',  chr: '2', pos: 107.0 },
    e:  { id: 'e',  name: 'ebony body',       mut: 'ebony',     wt: 'grey',     trait: 'body',    chr: '3', pos: 70.7 },
    ss: { id: 'ss', name: 'spineless',        mut: 'spineless', wt: 'bristled', trait: 'aristae', chr: '3', pos: 58.5 },
    bx: { id: 'bx', name: 'bithorax',         mut: 'bithorax',  wt: 'normal',   trait: 'halteres',chr: '3', pos: 58.8 },
    ca: { id: 'ca', name: 'claret eyes',      mut: 'claret',    wt: 'red',      trait: 'eyes3',   chr: '3', pos: 100.7 },
    ru: { id: 'ru', name: 'roughoid eyes',    mut: 'roughoid',  wt: 'smooth',   trait: 'eyeshape',chr: '3', pos: 0.0 },
    h:  { id: 'h',  name: 'hairy',            mut: 'hairy',     wt: 'smooth',   trait: 'hair',    chr: '3', pos: 26.5 },
  };
  // Erlang(k, mean) via sum of exponentials
  function erlang(rnd, k, mean) {
    let s = 0;
    for (let i = 0; i < k; i++) s += -Math.log(1 - rnd());
    return s * mean / k;
  }
  // Chiasma positions (cM along bivalent, mean spacing 50 cM) as stationary renewal process with gamma shape nu.
  C.chiasmata = function (rnd, L, nu) {
    nu = Math.max(1, Math.round(nu || 1));
    const out = []; let x = -400 * 0 - 600; // burn-in
    x = -600;
    while (true) {
      x += erlang(rnd, nu, 50);
      if (x > L) break;
      if (x >= 0) out.push(x);
    }
    return out;
  };
  // A meiosis: returns, for the chromatid chosen, the strand (0/1) for each locus position (sorted ascending)
  // start strand 0 = homolog A, 1 = homolog B
  C.gamete = function (rnd, positions, nu, lo) {
    const L = Math.max(...positions) + 1;
    const offs = lo || 0;
    // chiasmata sampled over [0, L - offs] shifted
    const ch = C.chiasmata(rnd, L - offs, nu).map(x => x + offs);
    const used = ch.filter(() => rnd() < 0.5);
    let s = rnd() < 0.5 ? 0 : 1;
    return positions.map(p => {
      let k = 0;
      for (const c of used) if (c < p) k++;
      return (s + k) & 1;
    });
  };
  // Cross: F1 trihybrid carrying homolog A alleles (aA[i] 0/1: 1 = mutant) and homolog B alleles bB[i].
  // Testcross to homozygous recessive: offspring phenotype = gamete haplotype bits (1 = mutant)
  // geno = { genes:[ids sorted by true pos], homA:[0/1...], homB:[...]}  where order is the true order
  C.testcross = function (rnd, geno, n, nu) {
    const pos = geno.pos || geno.genes.map(g => C.GENES[g].pos);
    const counts = {};
    const ind = geno.indep; // indices of unlinked groups handled by 'chrs'
    for (let i = 0; i < n; i++) {
      const bits = new Array(geno.genes.length);
      // genes on different chromosomes assort independently: group by chr
      const groups = {};
      geno.genes.forEach((g, j) => { const c = geno.chr ? geno.chr[j] : C.GENES[g].chr; (groups[c] = groups[c] || []).push(j); });
      for (const c in groups) {
        const idx = groups[c];
        const ps = idx.map(j => pos[j]);
        const lo = Math.min(...ps);
        const strands = C.gamete(rnd, ps.map(p => p - lo + 0.0001), nu, 0);
        idx.forEach((j, k) => { bits[j] = strands[k] ? geno.homB[j] : geno.homA[j]; });
      }
      const key = bits.join('');
      counts[key] = (counts[key] || 0) + 1;
    }
    return counts;
  };
  C.mapFns = {
    haldane: r => r >= 0.5 ? Infinity : -50 * Math.log(1 - 2 * r),
    kosambi: r => r >= 0.5 ? Infinity : 25 * Math.log((1 + 2 * r) / (1 - 2 * r)),
    raw: r => 100 * r,
  };
  C.rfFromCounts = function (counts, i, j) {
    // counts: key -> n; haplotype in the (A,B) strand; parental = those equal homA or homB pattern at (i,j)
    // We treat 'recombinant at i,j' as bits[i]!=bits[j] relative to parental phase given by caller
    return null;
  };
  // Given counts and the F1 parental classes (strings), compute RF between loci i and j.
  C.rf = function (counts, geno, i, j) {
    let rec = 0, tot = 0;
    for (const k in counts) {
      const n = counts[k];
      tot += n;
      const b = k.split('').map(Number);
      const parA = geno.homA[i] === b[i] && geno.homA[j] === b[j];
      const parB = geno.homB[i] === b[i] && geno.homB[j] === b[j];
      if (!(parA || parB)) rec += n;
    }
    return tot ? rec / tot : 0;
  };
  // Analyse a 3-point testcross table without knowing the order. classes: [{bits:'abc'string of 0/1, n}]
  // Parental = two most common; DCO = two least common; middle gene = the one that differs between DCO and parental pairing.
  C.analyse3 = function (counts) {
    const cl = Object.entries(counts).map(([k, n]) => ({ k, n })).sort((a, b) => b.n - a.n);
    const comp = k => k.split('').map(x => 1 - x).join('');
    // group into complementary pairs
    const pairs = []; const seen = new Set();
    for (const c of cl) {
      if (seen.has(c.k)) continue;
      const q = comp(c.k); seen.add(c.k); seen.add(q);
      pairs.push({ a: c.k, b: q, n: c.n + (counts[q] || 0) });
    }
    pairs.sort((a, b) => b.n - a.n);
    const P = pairs[0], D = pairs[pairs.length - 1];
    let mid = -1;
    for (let i = 0; i < 3; i++) {
      // gene i is middle if DCO differs from parental only at i
      let diff = 0, which = -1;
      for (let j = 0; j < 3; j++) if (P.a[j] !== D.a[j]) { diff++; which = j; }
      // among the two complement orientations, one of them differs at exactly 1 position
      const dcA = D.a, dcB = D.b;
      const d1 = [0, 1, 2].filter(j => P.a[j] !== dcA[j]);
      const d2 = [0, 1, 2].filter(j => P.a[j] !== dcB[j]);
      const one = d1.length === 1 ? d1 : d2;
      mid = one[0]; break;
    }
    return { pairs, parental: P, dco: D, middle: mid };
  };
  C.chi2 = function (obs, exp) {
    let s = 0; for (let i = 0; i < obs.length; i++) s += (obs[i] - exp[i]) ** 2 / exp[i]; return s;
  };
  // chi-square survival for df 1..8 (series via incomplete gamma)
  C.chiP = function (x, df) {
    function gser(a, x) { let sum = 1 / a, del = sum, ap = a; for (let n = 0; n < 200; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-12) break; } return sum * Math.exp(-x + a * Math.log(x) - lgamma(a)); }
    function lgamma(z) { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5]; let y = z, t = z + 5.5; t -= (z + 0.5) * Math.log(t); let s = 1.000000000190015; for (const cc of c) s += cc / ++y; return -t + Math.log(2.5066282746310005 * s / z); }
    if (x <= 0) return 1;
    return 1 - gser(df / 2, x / 2);
  };
  if (typeof module !== 'undefined') module.exports = C; else root.Cx = C;
})(typeof window !== 'undefined' ? window : globalThis);

// ---- map estimation from testcross counts ----
(function (root) {
  const C = root.Cx || (typeof module !== 'undefined' ? module.exports : null);
  C.pairRF = function (counts, geno) {
    const n = geno.genes.length, R = [];
    for (let i = 0; i < n; i++) { R.push([]); for (let j = 0; j < n; j++) R[i].push(i === j ? 0 : C.rf(counts, geno, i, j)); }
    return R;
  };
  C.total = counts => Object.values(counts).reduce((a, b) => a + b, 0);
  C.addCounts = function (a, b) { const o = Object.assign({}, a); for (const k in b) o[k] = (o[k] || 0) + b[k]; return o; };
  // Estimate: linked groups (rf < thr), order, positions. Returns {groups:[{order:[idx], pos:[cM]}], unlinked:[idx]}
  C.estimate = function (counts, geno, fn) {
    fn = fn || 'haldane';
    const n = geno.genes.length, N = C.total(counts), R = C.pairRF(counts, geno);
    if (!N) return { groups: [], unlinked: [] };
    const se = 0.5 / Math.sqrt(N);
    const thr = 0.5 - 2.5 * se; // significantly below 0.5
    const linked = (i, j) => R[i][j] < thr;
    // connected components
    const comp = new Array(n).fill(-1); let nc = 0;
    for (let i = 0; i < n; i++) if (comp[i] < 0) {
      const st = [i]; comp[i] = nc;
      while (st.length) { const a = st.pop(); for (let b = 0; b < n; b++) if (comp[b] < 0 && linked(a, b)) { comp[b] = nc; st.push(b); } }
      nc++;
    }
    const groups = [], unlinked = [];
    for (let c = 0; c < nc; c++) {
      const idx = []; for (let i = 0; i < n; i++) if (comp[i] === c) idx.push(i);
      if (idx.length === 1) { unlinked.push(idx[0]); continue; }
      // end: pair with max RF within group; if all pairs unsaturated this is the extremes
      let bi = idx[0], bj = idx[1], br = -1;
      for (const i of idx) for (const j of idx) if (i < j && R[i][j] > br) { br = R[i][j]; bi = i; bj = j; }
      // order by "distance" from bi using a saturation-robust measure: use RF to bi when < thr, else compare via bj
      const key = i => { const a = R[bi][i]; const b = R[bj][i]; return (a + (0.5 - b)) / 2 + (i === bi ? -1 : 0) + (i === bj ? 1 : 0); };
      const order = idx.slice().sort((x, y) => key(x) - key(y));
      // adjacent distances using Haldane-corrected RF
      const h = r => r >= 0.5 ? 75 : C.mapFns[fn](r);
      const pos = [0];
      for (let k = 1; k < order.length; k++) pos.push(pos[k - 1] + (R[order[k - 1]][order[k]] < 0.12 ? 100 * R[order[k - 1]][order[k]] : h(R[order[k - 1]][order[k]])));
      groups.push({ order, pos });
    }
    return { groups, unlinked, R, N };
  };
  // Compare an answer layout to truth. answer: {pos:{id:cM}, unlinked:[id]}  truth: geno.genes ordered w/ GENES pos & chr
  C.grade = function (geno, ans, tolFn) {
    const ids = geno.genes;
    const main = geno.mainChr;
    const tr = ids.filter(g => C.GENES[g].chr === main);
    const tu = ids.filter(g => C.GENES[g].chr !== main);
    const au = new Set(ans.unlinked || []);
    const errs = [];
    let ok = true; const msg = [];
    for (const g of tu) if (!au.has(g)) { ok = false; msg.push(g + ' is on another chromosome'); }
    for (const g of tr) if (au.has(g)) { ok = false; msg.push(g + ' is linked to the others'); }
    const placed = tr.filter(g => !au.has(g) && ans.pos[g] != null);
    if (placed.length !== tr.length) { return { ok: false, msg: ['place every linked gene on the ruler'], err: Infinity }; }
    const T = tr.map(g => C.GENES[g].pos), A = tr.map(g => ans.pos[g]);
    function fit(sign) {
      const a = A.map(x => sign * x);
      const sh = (T.reduce((s, t, i) => s + t - a[i], 0)) / T.length; // best shift for mean abs ~ OK
      return a.map(x => x + sh);
    }
    let best = null;
    for (const s of [1, -1]) {
      const f = fit(s); const e = f.map((x, i) => Math.abs(x - T[i]));
      const mx = Math.max(...e);
      // order check
      const ordT = tr.map((g, i) => i).sort((a, b) => T[a] - T[b]).join();
      const ordA = tr.map((g, i) => i).sort((a, b) => f[a] - f[b]).join();
      if (!best || mx < best.mx) best = { mx, e, orderOK: ordT === ordA, f };
    }
    if (!best.orderOK) { ok = false; msg.push('gene order is not right'); }
    const tol = tolFn(geno);
    if (best.mx > tol) { ok = false; msg.push('some distances are off by ' + best.mx.toFixed(1) + ' cM (allowed ' + tol.toFixed(1) + ')'); }
    return { ok, msg, err: best.mx, order: best.orderOK, tol, f: best.f, tr, T };
  };
})(typeof window !== 'undefined' ? window : globalThis);

// ---- four-strand picture of one meiosis ----
(function (root) {
  const C = root.Cx || module.exports;
  // returns 4 chromatids, each = array of {x0,x1,h} (h = homolog 0/1 source), and chiasma list [{x,a,b}]
  C.tetrad = function (rnd, L, nu) {
    const ch = C.chiasmata(rnd, L, nu);
    const T = [0, 1, 2, 3].map(i => [{ x0: 0, x1: L, h: i < 2 ? 0 : 1 }]);
    const info = [];
    const cut = (t, x) => { for (let k = 0; k < t.length; k++) if (x > t[k].x0 && x < t[k].x1) { const s = t[k]; t.splice(k, 1, { x0: s.x0, x1: x, h: s.h }, { x0: x, x1: s.x1, h: s.h }); return; } };
    for (const x of ch) {
      const a = rnd() < 0.5 ? 0 : 1, b = rnd() < 0.5 ? 2 : 3;
      cut(T[a], x); cut(T[b], x);
      const ta = T[a].filter(s => s.x0 >= x), tb = T[b].filter(s => s.x0 >= x);
      T[a] = T[a].filter(s => s.x0 < x).concat(tb); T[b] = T[b].filter(s => s.x0 < x).concat(ta);
      info.push({ x, a, b });
    }
    return { T, info };
  };
  C.hAt = (t, x) => { for (const s of t) if (x >= s.x0 && x <= s.x1) return s.h; return t[t.length - 1].h; };
})(typeof window !== 'undefined' ? window : globalThis);
