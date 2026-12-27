(function () {
  const $ = (s, r) => (r || document).querySelector(s);
  const el = (t, a, h) => { const e = document.createElement(t); if (a) for (const k in a) k === 'class' ? e.className = a[k] : e.setAttribute(k, a[k]); if (h != null) e.innerHTML = h; return e; };
  const main = $('#main');
  const G = Cx.GENES;
  let tab = 'cases';
  const store = { get(k, d) { try { return JSON.parse(localStorage.getItem('cx_' + k)) ?? d; } catch (e) { return d; } }, set(k, v) { try { localStorage.setItem('cx_' + k, JSON.stringify(v)); } catch (e) {} } };
  let prog = store.get('prog', {});
  const stars = n => '★'.repeat(n) + '☆'.repeat(3 - n);
  const shuffled = (arr, seed) => { const r = Cx.rng(seed), a = arr.map((x, i) => i); for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };
  const gl = g => `<i>${g}</i>`;
  const chip = (g, mut, big) => `<span class="chip ${mut ? 'm' : 'w'}">${mut ? g : g + '<sup>+</sup>'}</span>`;

  // ---------- tetrad drawing ----------
  function drawTetrad(cv, geno, nu, rnd, opts) {
    opts = opts || {};
    const pos = geno.pos || geno.genes.map(g => G[g].pos);
    const lo = Math.min(...pos), hi = Math.max(...pos), pad = 30;
    const L = Math.max(hi - lo + 20, 40), x0 = lo - 10;
    const W = cv.width = cv.clientWidth * (window.devicePixelRatio || 1) || 800, H = cv.height = (opts.h || 190) * (window.devicePixelRatio || 1);
    const k = window.devicePixelRatio || 1;
    const ctx = cv.getContext('2d'); ctx.scale(k, k);
    const w = W / k, h = H / k;
    const X = c => pad + (c - x0) / L * (w - 2 * pad);
    ctx.clearRect(0, 0, w, h);
    const tet = Cx.tetrad(rnd, L, nu);
    const ys = [58, 78, 108, 128];
    const colH = ['#2a6f6a', '#c9602b'];
    ctx.lineCap = 'round';
    tet.T.forEach((t, i) => { for (const s of t) { ctx.strokeStyle = colH[s.h]; ctx.lineWidth = 5; ctx.beginPath(); ctx.moveTo(X(s.x0 + x0), ys[i]); ctx.lineTo(X(s.x1 + x0), ys[i]); ctx.stroke(); } });
    // chiasmata
    for (const c of tet.info) { ctx.strokeStyle = '#1f2a2c'; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(X(c.x + x0), ys[c.a]); ctx.lineTo(X(c.x + x0), ys[c.b]); ctx.stroke(); ctx.fillStyle = '#1f2a2c'; ctx.beginPath(); ctx.arc(X(c.x + x0), (ys[c.a] + ys[c.b]) / 2, 3, 0, 7); ctx.fill(); }
    // genes
    const bits = [];
    geno.genes.forEach((g, j) => {
      const gx = X(pos[j]);
      ctx.fillStyle = '#17302e'; ctx.font = 'italic 700 13px Georgia'; ctx.textAlign = 'center';
      ctx.fillText(opts.hide ? '?' : g, gx, 24);
      ctx.strokeStyle = '#9a9380'; ctx.lineWidth = 1; ctx.setLineDash([2, 3]); ctx.beginPath(); ctx.moveTo(gx, 30); ctx.lineTo(gx, h - 18); ctx.stroke(); ctx.setLineDash([]);
      const row = [];
      tet.T.forEach((t, i) => {
        const hh = Cx.hAt(t, pos[j] - x0), bit = hh === 0 ? geno.homA[j] : geno.homB[j];
        row.push(bit);
        ctx.fillStyle = bit ? '#c9602b' : '#fffdf6'; ctx.strokeStyle = '#17302e'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.rect(gx - 6, ys[i] - 6, 12, 12); ctx.fill(); ctx.stroke();
        if (bit) { ctx.fillStyle = '#fff'; ctx.font = '700 9px system-ui'; ctx.fillText('m', gx, ys[i] + 3); }
      });
      bits.push(row);
    });
    ctx.fillStyle = '#6c7a78'; ctx.font = '12px system-ui'; ctx.textAlign = 'left';
    ctx.fillText('mother\'s homologs: teal & orange · dots = chiasmata · filled square = mutant allele', 8, h - 4);
    return tet;
  }

  // ---------- fly table ----------
  function classTable(counts, geno, order, opts) {
    opts = opts || {};
    const rows = Object.entries(counts).map(([k, n]) => ({ k, n })).sort((a, b) => b.n - a.n);
    const N = Cx.total(counts), mx = rows.length ? rows[0].n : 1;
    let h = `<table class="t"><tr><th></th><th>phenotype</th><th class="n">count</th><th></th></tr>`;
    const maxRows = opts.max || 40;
    rows.slice(0, maxRows).forEach(r => {
      const bits = r.k.split('').map(Number);
      const mut = geno.genes.filter((g, j) => bits[j]);
      h += `<tr><td>${flySVG(mut, 42)}</td><td>${order.map(j => chip(geno.genes[j], bits[j])).join(' ')}</td><td class="n">${r.n}<br><span class="small">${(r.n / N * 100).toFixed(1)}%</span></td><td style="width:35%"><div class="bar" style="width:${Math.max(1, r.n / mx * 100)}%"></div></td></tr>`;
    });
    return h + '</table>';
  }
  function heatMatrix(counts, geno, order, fn, asMap) {
    const R = Cx.pairRF(counts, geno), n = order.length, N = Cx.total(counts);
    let h = `<div class="heat" style="grid-template-columns:34px repeat(${n},1fr)"><div></div>` + order.map(j => `<div><b>${geno.genes[j]}</b></div>`).join('');
    order.forEach(i => {
      h += `<div><b>${geno.genes[i]}</b></div>`;
      order.forEach(j => {
        if (i === j) { h += `<div style="background:#eee">·</div>`; return; }
        const r = R[i][j], v = asMap ? (r >= 0.5 ? '∞' : Cx.mapFns[fn](r).toFixed(1)) : (r * 100).toFixed(1);
        const t = Math.min(1, r / 0.5);
        h += `<div style="background:rgb(${255 - t * 60 | 0},${236 - t * 40 | 0},${200 - t * 10 | 0})" title="n=${N}">${v}</div>`;
      });
    });
    return h + '</div>';
  }

  // ---------- CASES ----------
  let cur = store.get('cur', 0), run = null;
  function newRun(i) {
    const lv = Cx.LEVELS[i], geno = Cx.makeGeno(lv);
    const order = shuffled(lv.genes, lv.seed * 7 + 3);
    const ans = { pos: {}, unlinked: [] };
    order.forEach((j, k) => { ans.pos[lv.genes[j]] = 12 + k * 22; });
    return { lv, geno, order, counts: {}, flies: 0, ans, tries: 0, assist: false, done: false, fn: lv.nu > 1 ? 'kosambi' : 'haldane', heatMode: 'rf', msg: null, result: null, tet: null, seq: 0 };
  }
  function casesView() {
    if (!run || run.lv.id !== Cx.LEVELS[cur].id) run = newRun(cur);
    const r = run, lv = r.lv;
    main.innerHTML = '';
    const g = el('div', { class: 'grid' }); main.appendChild(g);
    const side = el('div'); g.appendChild(side);
    Cx.LEVELS.forEach((l, i) => {
      const b = el('button', { class: 'lvl' + (i === cur ? ' on' : '') }, `<b>${l.id}</b> ${l.title}<span class="st">${stars(prog['L' + l.id] || 0)}</span>`);
      b.onclick = () => { cur = i; store.set('cur', i); run = null; casesView(); };
      side.appendChild(b);
    });
    side.appendChild(el('p', { class: 'small' }, 'One vial = 50 flies. Fewer flies means more stars. Stars: ★★★ within par, ★★ within double, ★ solved.'));
    const mid = el('div'); g.appendChild(mid);
    const best = prog['L' + lv.id] || 0;
    mid.appendChild(el('div', { class: 'card' }, `<h2>${lv.id}. ${lv.title}</h2><p>${lv.brief}</p><p class="small">Par ${lv.par} vials (${lv.par * 50} flies). ${lv.genes.length} genes. Best ${stars(best)}</p>`));
    // F1
    const f1 = el('div', { class: 'card' });
    const o = r.order;
    f1.innerHTML = `<h3>The F1 mother (heterozygous at every locus)</h3><div class="homs">
      <div class="hom"><span class="lab">1st</span>${o.map(j => chip(lv.genes[j], r.geno.homA[j])).join(' ')}</div>
      <div class="hom"><span class="lab">2nd</span>${o.map(j => chip(lv.genes[j], r.geno.homB[j])).join(' ')}</div></div>
      <p class="small">Her two homologs, genes listed in no particular order. She is crossed to a mutant-for-everything tester male, so every offspring's phenotype shows exactly which alleles she passed on.</p>`;
    mid.appendChild(f1);
    // breed
    const br = el('div', { class: 'card' });
    br.innerHTML = `<div class="row"><h3 style="margin:0">Breed</h3><button class="b" data-n="50">+50 flies</button><button class="b" data-n="200">+200</button><button class="b ghost" data-n="reset">new stock</button><span class="small">flies counted so far: <b id="nflies">${r.flies}</b></span></div><div id="res"></div>`;
    mid.appendChild(br);
    br.querySelectorAll('button').forEach(b => b.onclick = () => {
      if (b.dataset.n === 'reset') { run = newRun(cur); casesView(); return; }
      const n = +b.dataset.n;
      const c = Cx.testcross(Cx.rng((Math.random() * 2 ** 31) | 0), r.geno, n, lv.nu);
      r.counts = Cx.addCounts(r.counts, c); r.flies += n; refreshResults(); sfx('pop');
      if (!r.tet) r.tet = 1;
    });
    const resBox = $('#res', br);
    // analysis
    const an = el('div', { class: 'card' });
    an.innerHTML = `<div class="row"><h3 style="margin:0">Pairwise recombinants</h3>
      <select id="hm"><option value="rf">recombination % </option><option value="map">map distance (cM)</option></select>
      <select id="fn"><option value="haldane">Haldane</option><option value="kosambi">Kosambi</option><option value="raw">raw (RF×100)</option></select></div><div id="heat"></div><p class="small">Recombinant = this pair of alleles was not in the same parental combination. 50% means the pair assorts independently.</p>`;
    mid.appendChild(an);
    $('#hm', an).value = r.heatMode; $('#fn', an).value = r.fn;
    $('#hm', an).onchange = e => { r.heatMode = e.target.value; refreshHeat(); };
    $('#fn', an).onchange = e => { r.fn = e.target.value; refreshHeat(); };
    function refreshHeat() { $('#heat', an).innerHTML = Cx.total(r.counts) ? heatMatrix(r.counts, r.geno, r.order, r.fn, r.heatMode === 'map') : '<span class="small">breed some flies first</span>'; }
    function refreshResults() {
      $('#nflies').textContent = r.flies;
      resBox.innerHTML = r.flies ? classTable(r.counts, r.geno, r.order) : '<p class="small">No flies yet.</p>';
      refreshHeat();
    }
    refreshResults();
    // map
    const mp = el('div', { class: 'card' });
    mp.innerHTML = `<h3>Your map</h3><p class="small">Drag each gene to its place on the chromosome (cM scale). Drop genes that do not belong to this chromosome into the tray below.</p><div class="ruler" id="ruler"></div><div class="tray" id="tray">other chromosome</div>
      <div class="row" style="margin-top:8px"><button class="b" id="sub">Submit map</button><button class="b ghost" id="asst" title="caps this level at one star">Lab assistant: draft a map</button><button class="b ghost" id="hint">Hint</button></div><div id="out"></div>`;
    mid.appendChild(mp);
    const ruler = $('#ruler', mp), tray = $('#tray', mp), SPAN = 140;
    function drawRuler() {
      ruler.innerHTML = '<div class="axis"></div>';
      for (let c = 0; c <= SPAN; c += 10) { ruler.appendChild(el('div', { class: 'tick', style: `left:${c / SPAN * 100}%` })); ruler.appendChild(el('div', { class: 'tk', style: `left:${c / SPAN * 100}%` }, c)); }
      tray.innerHTML = '<span>other chromosome:</span>';
      for (const j of r.order) {
        const id = lv.genes[j], p = r.ans.pos[id];
        const c = el('div', { class: 'gchip' }, id);
        c.dataset.id = id;
        if (p == null) tray.appendChild(c); else { c.style.left = (p / SPAN * 100) + '%'; ruler.appendChild(c); }
        if (!r.done) c.onpointerdown = e => dragStart(e, id, c);
      }
      if (r.result && r.result.T) {
        r.result.tr.forEach((id, i) => { const c = el('div', { class: 'gchip tru' }, id); c.style.left = (r.result.T[i] / SPAN * 100) + '%'; ruler.appendChild(c); });
        ruler.appendChild(el('div', { class: 'small', style: 'position:absolute;right:8px;top:6px' }, 'orange = the real map'));
      }
    }
    function dragStart(e, id, c) {
      e.preventDefault();
      const gh = c.cloneNode(true); gh.classList.add('drag'); gh.style.cssText = `position:fixed;z-index:50;left:${e.clientX}px;top:${e.clientY - 14}px;transform:translateX(-50%);pointer-events:none`; document.body.appendChild(gh);
      c.style.opacity = .3;
      const mv = ev => { gh.style.left = ev.clientX + 'px'; gh.style.top = (ev.clientY - 14) + 'px'; };
      const up = ev => {
        document.removeEventListener('pointermove', mv); document.removeEventListener('pointerup', up); gh.remove();
        const tr = tray.getBoundingClientRect(), rr = ruler.getBoundingClientRect();
        if (ev.clientY >= tr.top - 4 && ev.clientY <= tr.bottom + 4 && ev.clientX >= tr.left && ev.clientX <= tr.right) r.ans.pos[id] = null;
        else if (ev.clientX >= rr.left - 10 && ev.clientX <= rr.right + 10) r.ans.pos[id] = Math.max(-5, Math.min(SPAN, Math.round((ev.clientX - rr.left) / rr.width * SPAN * 2) / 2));
        drawRuler(); sfx('tick');
      };
      document.addEventListener('pointermove', mv); document.addEventListener('pointerup', up);
    }
    drawRuler();
    $('#hint', mp).onclick = () => { $('#out', mp).innerHTML = `<div class="msg ok">${lv.hint}</div>`; };
    $('#asst', mp).onclick = () => {
      if (!Cx.total(r.counts)) { $('#out', mp).innerHTML = '<div class="msg bad">Nothing to analyse yet. Breed some flies.</div>'; return; }
      const est = Cx.estimate(r.counts, r.geno, r.fn);
      const grp = est.groups.sort((a, b) => b.order.length - a.order.length)[0];
      for (const id of lv.genes) r.ans.pos[id] = null;
      if (grp) grp.order.forEach((i, k) => { r.ans.pos[lv.genes[i]] = grp.pos[k] + 5; });
      r.assist = true; drawRuler();
      $('#out', mp).innerHTML = `<div class="msg ok">Drafted from ${est.N} flies. It is only as good as the counts: check it, then submit. (This level now tops out at one star.)</div>`;
    };
    $('#sub', mp).onclick = () => {
      if (r.done) return;
      const ans = { pos: {}, unlinked: [] };
      for (const id of lv.genes) { if (r.ans.pos[id] == null) ans.unlinked.push(id); else ans.pos[id] = r.ans.pos[id]; }
      const res = Cx.grade(r.geno, ans, Cx.tolFor);
      r.tries++;
      if (res.ok) {
        r.done = true; r.result = res;
        const par = lv.par * 50;
        let s = r.flies <= par ? 3 : r.flies <= 2 * par ? 2 : 1;
        if (r.tries > 3) s = Math.min(s, 2);
        if (r.assist) s = 1;
        if (s > (prog['L' + lv.id] || 0)) { prog['L' + lv.id] = s; store.set('prog', prog); }
        res.f.forEach((p, i) => { r.ans.pos[res.tr[i]] = p; });
        drawRuler();
        $('#out', mp).innerHTML = `<div class="msg ok"><b>Mapped.</b> ${stars(s)} with ${r.flies} flies (par ${par}). Worst error ${res.err.toFixed(1)} cM. The real map: ${res.tr.map((g2, i) => `<i>${g2}</i> ${res.T[i]}`).join(' · ')}.${Cx.LEVELS[cur + 1] ? ' <button class="b" id="nx">Next case</button>' : ''}</div>`;
        const nx = $('#nx', mp); if (nx) nx.onclick = () => { cur++; store.set('cur', cur); run = null; casesView(); };
        sfx('win');
      } else {
        $('#out', mp).innerHTML = `<div class="msg bad"><b>Not yet.</b> ${res.msg.join('; ')}.</div>`; sfx('no');
      }
    };
    window.__cx = { run: () => run, setAnswer: (a) => { run.ans = a; drawRuler(); }, submit: () => $('#sub', mp).click(), breed: n => { const c = Cx.testcross(Cx.rng(7 + run.flies), run.geno, n, run.lv.nu); run.counts = Cx.addCounts(run.counts, c); run.flies += n; refreshResults(); } };
  }

  // ---------- audio ----------
  let ac = null;
  function sfx(k) {
    try {
      ac = ac || new (window.AudioContext || window.webkitAudioContext)();
      const t = ac.currentTime, o = ac.createOscillator(), gn = ac.createGain();
      const tab = { pop: [520, .06], tick: [880, .03], win: [660, .25], no: [180, .18] }[k];
      o.frequency.setValueAtTime(tab[0], t); if (k === 'win') o.frequency.linearRampToValueAtTime(990, t + .2);
      o.type = k === 'no' ? 'sawtooth' : 'sine'; gn.gain.setValueAtTime(.06, t); gn.gain.exponentialRampToValueAtTime(.0001, t + tab[1] + .1);
      o.connect(gn); gn.connect(ac.destination); o.start(t); o.stop(t + tab[1] + .12);
    } catch (e) {}
  }

  // ---------- BENCH ----------
  let bench = { chr: 'X', sel: { y: 1, w: 1, v: 1 }, bit: {}, nu: 1, n: 1000, counts: null, geno: null, fn: 'haldane' };
  function benchView() {
    main.innerHTML = '';
    const b = bench;
    const genes = Object.values(G).filter(g => g.chr === b.chr).sort((a, c) => a.pos - c.pos);
    const wrap = el('div', { class: 'grid' }); main.appendChild(wrap);
    const side = el('div', { class: 'card' }); wrap.appendChild(side);
    side.innerHTML = `<h3>Chromosome</h3><div class="row" id="chr"></div><h3 style="margin-top:12px">Loci on the mother's chromosome</h3><div id="gl"></div>
      <p class="small">Tick genes to include. The button beside each one picks whether her first homolog carries the mutant (M) or the normal allele (+).</p>
      <h3>Interference ν <span class="small" id="nuv">${b.nu}</span></h3><input type="range" min="1" max="6" value="${b.nu}" id="nu" style="width:100%"><p class="small">1 = crossovers fall independently. Higher = a crossover makes a second one nearby less likely.</p>
      <h3>Flies</h3><select id="nn">${[200, 1000, 5000, 20000].map(x => `<option ${x === b.n ? 'selected' : ''}>${x}</option>`).join('')}</select>`;
    ['X', '2', '3'].forEach(c => { const x = el('button', { class: 'b ' + (c === b.chr ? '' : 'ghost') }, 'chr ' + c); x.onclick = () => { b.chr = c; b.sel = {}; genes.length = 0; b.counts = null; benchView(); }; $('#chr', side).appendChild(x); });
    genes.forEach(g => {
      const row = el('div', { class: 'row', style: 'margin:3px 0;flex-wrap:nowrap' });
      const cb = el('input', { type: 'checkbox' }); cb.checked = !!b.sel[g.id]; cb.onchange = () => { b.sel[g.id] = cb.checked; b.counts = null; };
      const bt = el('button', { class: 'b ghost', style: 'padding:2px 8px' }, b.bit[g.id] === 0 ? '+' : 'M'); bt.onclick = () => { b.bit[g.id] = b.bit[g.id] === 0 ? 1 : 0; bt.textContent = b.bit[g.id] === 0 ? '+' : 'M'; b.counts = null; };
      row.appendChild(cb); row.appendChild(bt); row.appendChild(el('span', null, `<i>${g.id}</i> ${g.name} <span class="small">${g.pos} cM</span>`)); $('#gl', side).appendChild(row);
    });
    $('#nu', side).oninput = e => { b.nu = +e.target.value; $('#nuv', side).textContent = b.nu; };
    $('#nn', side).onchange = e => { b.n = +e.target.value; };
    const right = el('div'); wrap.appendChild(right);
    right.innerHTML = `<div class="card"><div class="row"><h2 style="margin:0">One meiosis</h2><button class="b" id="mei">Run a meiosis</button><button class="b alt" id="brd">Breed flies</button></div><canvas id="tt" style="width:100%;height:190px"></canvas><p class="small">Four chromatids pair up. At each chiasma two non-sister chromatids swap their tails. One of the four goes into the egg.</p></div><div class="card" id="out"><p class="small">Breed flies to see the testcross.</p></div>`;
    const mk = () => {
      const ids = genes.filter(g => b.sel[g.id]).map(g => g.id);
      if (ids.length < 2) { $('#out').innerHTML = '<p class="small">Tick at least two genes.</p>'; return null; }
      return { genes: ids, homA: ids.map(i => b.bit[i] === 0 ? 0 : 1), homB: ids.map(i => b.bit[i] === 0 ? 1 : 0), nu: b.nu };
    };
    const mei = () => { const g = mk(); if (!g) return; drawTetrad($('#tt', right), g, b.nu, Cx.rng((Math.random() * 2 ** 31) | 0)); sfx('tick'); };
    $('#mei', right).onclick = mei;
    $('#brd', right).onclick = () => {
      const g = mk(); if (!g) return; b.geno = g;
      b.counts = Cx.testcross(Cx.rng((Math.random() * 2 ** 31) | 0), g, b.n, b.nu);
      const order = g.genes.map((x, i) => i);
      let h = `<h3>Counts (${b.n} offspring)</h3><div class="row"><span class="small">Distance function:</span><select id="bfn"><option value="haldane">Haldane</option><option value="kosambi">Kosambi</option><option value="raw">raw</option></select></div>`;
      h += `<div class="grid" style="grid-template-columns:1fr 1fr;gap:12px"><div>${classTable(b.counts, g, order, { max: 16 })}</div><div><h3>Recombination vs. real map</h3><div id="cmp"></div></div></div>`;
      $('#out').innerHTML = h;
      const fill = () => {
        const R = Cx.pairRF(b.counts, g); let t = `<table class="t"><tr><th>pair</th><th class="n">RF %</th><th class="n">est. cM</th><th class="n">true cM</th></tr>`;
        const fn = $('#bfn').value;
        for (let i = 0; i < g.genes.length; i++) for (let j = i + 1; j < g.genes.length; j++) { const tc = Math.abs(G[g.genes[j]].pos - G[g.genes[i]].pos); t += `<tr><td><i>${g.genes[i]}–${g.genes[j]}</i></td><td class="n">${(R[i][j] * 100).toFixed(1)}</td><td class="n">${R[i][j] >= .5 ? '∞' : Cx.mapFns[fn](R[i][j]).toFixed(1)}</td><td class="n">${tc.toFixed(1)}</td></tr>`; }
        $('#cmp').innerHTML = t + '</table>';
      };
      $('#bfn').onchange = fill; fill();
      if (g.genes.length >= 3) {
        const A = Cx.analyse3(Cx.testcross(Cx.rng(5), { genes: g.genes.slice(0, 3), homA: g.homA.slice(0, 3), homB: g.homB.slice(0, 3) }, 1, 1)); // dummy to keep API warm
      }
      sfx('pop'); mei();
    };
    setTimeout(mei, 30);
  }

  // ---------- CURVE ----------
  let cvState = { nu: 1, pts: [] };
  function curveView() {
    main.innerHTML = `<div class="card"><h2>Why map distance isn't recombination</h2>
      <p>Distance is the average number of crossovers (×100 per meiosis, in centimorgans). But two crossovers between the same genes undo each other, so recombinants plateau at 50%. Run simulated testcrosses at known distances and see where the dots fall.</p>
      <div class="row"><label>Interference ν <b id="cnu">${cvState.nu}</b></label><input type="range" min="1" max="6" value="${cvState.nu}" id="cnr"><button class="b" id="crun">Simulate (600 flies per dot)</button><button class="b ghost" id="cclr">Clear</button></div>
      <canvas id="cc" style="width:100%;height:420px"></canvas><p class="small"><span style="color:#2a6f6a">■</span> Haldane (no interference) <span style="color:#c9602b">■</span> Kosambi (partial interference) <span style="color:#999">■</span> raw RF=d. Dots: your simulation.</p></div>`;
    $('#cnr').oninput = e => { cvState.nu = +e.target.value; $('#cnu').textContent = cvState.nu; };
    const draw = () => {
      const cv = $('#cc'), k = window.devicePixelRatio || 1; cv.width = cv.clientWidth * k; cv.height = 420 * k; const ctx = cv.getContext('2d'); ctx.scale(k, k);
      const w = cv.clientWidth, h = 420, pl = 46, pb = 36, pt = 12, pr = 12;
      const X = d => pl + d / 150 * (w - pl - pr), Y = r => h - pb - r / .55 * (h - pb - pt);
      ctx.strokeStyle = '#d8cfba'; ctx.fillStyle = '#6c7a78'; ctx.font = '11px system-ui'; ctx.textAlign = 'center';
      for (let d = 0; d <= 150; d += 25) { ctx.beginPath(); ctx.moveTo(X(d), pt); ctx.lineTo(X(d), h - pb); ctx.stroke(); ctx.fillText(d, X(d), h - pb + 14); }
      ctx.textAlign = 'right'; for (let r = 0; r <= .5; r += .1) { ctx.beginPath(); ctx.moveTo(pl, Y(r)); ctx.lineTo(w - pr, Y(r)); ctx.stroke(); ctx.fillText((r * 100).toFixed(0) + '%', pl - 5, Y(r) + 4); }
      ctx.strokeStyle = '#17302e'; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(pl, Y(.5)); ctx.lineTo(w - pr, Y(.5)); ctx.stroke(); ctx.setLineDash([]);
      ctx.textAlign = 'center'; ctx.fillText('map distance (cM)', w / 2, h - 4);
      const fnc = (f, col) => { ctx.strokeStyle = col; ctx.lineWidth = 2; ctx.beginPath(); for (let d = 0; d <= 150; d += 1) { const r = f(d); d ? ctx.lineTo(X(d), Y(r)) : ctx.moveTo(X(d), Y(r)); } ctx.stroke(); };
      fnc(d => d / 100 > .5 ? .5 : d / 100, '#999'); fnc(d => .5 * (1 - Math.exp(-2 * d / 100)), '#2a6f6a'); fnc(d => .5 * Math.tanh(2 * d / 100), '#c9602b');
      cvState.pts.forEach(p => { ctx.fillStyle = ['#1f2a2c', '#2b4c8a', '#6a2f8a', '#1f7a4a', '#a0261e', '#555'][p.nu - 1]; ctx.beginPath(); ctx.arc(X(p.d), Y(p.r), 3.2, 0, 7); ctx.fill(); });
      ctx.fillStyle = '#17302e'; ctx.textAlign = 'left'; ctx.fillText('dot colour = ν (1 black, 2 blue, 3 purple, 4 green, 5 red)', pl + 8, pt + 12);
    };
    $('#crun').onclick = () => {
      const rnd = Cx.rng((Math.random() * 2 ** 31) | 0);
      for (let d = 3; d <= 150; d += 4) {
        const g = { genes: ['a', 'b'], pos: [0, d], chr: ['X', 'X'], homA: [1, 1], homB: [0, 0] };
        const c = Cx.testcross(rnd, g, 600, cvState.nu); cvState.pts.push({ d, r: Cx.rf(c, g, 0, 1), nu: cvState.nu });
      }
      draw(); sfx('pop');
    };
    $('#cclr').onclick = () => { cvState.pts = []; draw(); };
    draw();
  }

  // ---------- DATA DESK ----------
  const DESK = [
    { genes: ['v', 'm', 'f'], seed: 101, nu: 1, N: 1000, homA: [1, 1, 1], label: 'Three X-linked mutants' },
    { genes: ['y', 'w', 'v'], seed: 102, nu: 1, N: 2000, homA: [1, 0, 1], label: 'A close pair' },
    { genes: ['b', 'pr', 'vg'], seed: 103, nu: 3, N: 1500, homA: [1, 1, 1], label: 'Interference on 2' },
    { genes: ['pr', 'vg', 'c'], seed: 104, nu: 2, N: 1200, homA: [1, 0, 1], label: 'Repulsion on 2' },
    { genes: ['ru', 'h', 'e'], seed: 105, nu: 1, N: 1800, homA: [0, 1, 1], label: 'The long arm of 3' },
  ];
  let deskI = 0;
  function deskView() {
    main.innerHTML = '';
    const d = DESK[deskI];
    const geno = { genes: d.genes, homA: d.homA, homB: d.homA.map(x => 1 - x), nu: d.nu };
    const counts = Cx.testcross(Cx.rng(d.seed), geno, d.N, d.nu);
    const order = shuffled(d.genes, d.seed);
    const an = Cx.analyse3(counts); // an.middle is index in geno order bits (0..2)
    const outerIdx = [0, 1, 2].filter(i => i !== an.middle);
    // true values from the counts
    const N = d.N, cn = k => counts[k] || 0;
    const rfp = (i, j) => Cx.rf(counts, geno, i, j);
    const m = an.middle, a = outerIdx[0], c = outerIdx[1];
    // distance includes double crossovers
    const dco = an.dco.n;
    const dist = (x, y) => rfp(x, y) * 100;
    const d1 = dist(a, m), d2 = dist(m, c);
    const coinc = (dco / N) / ((d1 / 100) * (d2 / 100));
    const w = el('div', { class: 'grid' }); main.appendChild(w);
    const side = el('div'); w.appendChild(side);
    DESK.forEach((p, i) => { const b = el('button', { class: 'lvl' + (i === deskI ? ' on' : '') }, `<b>${i + 1}</b> ${p.label}<span class="st">${prog['D' + i] ? '✓' : ''}</span>`); b.onclick = () => { deskI = i; deskView(); }; side.appendChild(b); });
    const right = el('div'); w.appendChild(right);
    const solved = {};
    let h = `<div class="card"><h2>${d.label}</h2><p>A female heterozygous for <i>${d.genes.slice().sort().join(', ')}</i> was testcrossed. ${N} offspring were classified. Genes below are listed alphabetically, not in chromosome order.</p>`;
    const alpha = d.genes.map((g, i) => i).sort((x, y) => d.genes[x] < d.genes[y] ? -1 : 1);
    h += classTable(counts, geno, alpha);
    h += `</div><div class="card"><div class="q"><b>1.</b> Which gene lies in the middle? <span id="q1"></span><span id="q1m"></span></div><div class="q"><b>2.</b> Distance from <i>${d.genes[a]}</i> to <i>${d.genes[m]}</i> in cM (count the double crossovers too): <input type="number" step="0.1" id="a2" style="width:90px"> <button class="b ghost" id="c2">check</button> <span id="r2"></span></div>
      <div class="q"><b>3.</b> Distance from <i>${d.genes[m]}</i> to <i>${d.genes[c]}</i>: <input type="number" step="0.1" id="a3" style="width:90px"> <button class="b ghost" id="c3">check</button> <span id="r3"></span></div>
      <div class="q"><b>4.</b> Coefficient of coincidence (observed double crossovers ÷ expected if independent): <input type="number" step="0.01" id="a4" style="width:90px"> <button class="b ghost" id="c4">check</button> <span id="r4"></span></div>
      <p class="small">Method: parental classes are the two commonest; double crossovers the two rarest. The gene whose allele is swapped in the double-crossover class is the middle one. Distance = (single + double crossovers) ÷ total.</p><button class="b ghost" id="rv">Show worked answers</button><div id="wk"></div></div>`;
    right.innerHTML = h;
    const q1 = $('#q1', right);
    d.genes.slice().sort().forEach(g => { const bt = el('button', { class: 'b ghost', style: 'margin-left:6px' }, `<i>${g}</i>`); bt.onclick = () => { if (g === d.genes[m]) { $('#q1m', right).innerHTML = ' <b style="color:#1c7a4a">✓ yes</b>'; sfx('win'); done(1); } else { $('#q1m', right).innerHTML = ' <b style="color:#a0261e">no — which allele flips in the rarest class?</b>'; sfx('no'); } }; q1.insertBefore(bt, null); });
    const chk = (id, val, tol) => { $('#c' + id, right).onclick = () => { const v = parseFloat($('#a' + id, right).value); const ok = Math.abs(v - val) <= tol; $('#r' + id, right).innerHTML = ok ? `<b style="color:#1c7a4a">✓ ${val.toFixed(id === 4 ? 2 : 1)}</b>` : `<b style="color:#a0261e">${isFinite(v) ? (v > val ? 'too high' : 'too low') : 'enter a number'}</b>`; if (ok) { sfx('win'); done(id); } else sfx('no'); }; };
    chk(2, d1, 1.2); chk(3, d2, 1.2); chk(4, coinc, 0.08);
    $('#rv', right).onclick = () => { $('#wk', right).innerHTML = `<p>Parental: ${an.parental.n} flies. Rarest (double crossover): ${dco}. Middle gene: <i>${d.genes[m]}</i>.<br>${d.genes[a]}–${d.genes[m]}: ${(rfp(a, m) * N).toFixed(0)} recombinants (singles + doubles) ÷ ${N} = ${d1.toFixed(1)} cM (in this pair, the double crossovers count as recombinants too).<br>${d.genes[m]}–${d.genes[c]}: ${d2.toFixed(1)} cM.<br>Expected doubles = ${(d1 / 100 * d2 / 100 * N).toFixed(1)}; observed ${dco}; coincidence ${coinc.toFixed(2)}; interference = ${(1 - coinc).toFixed(2)}.</p>`; };
    const need = new Set(); function done(i) { need.add(i); if (need.size === 4) { prog['D' + deskI] = 1; store.set('prog', prog); } }
  }


  // ---------- TETRADS ----------
  const TT = { d: 20, nu: 1, asci: [], hidden: null, seed: 0 };
  function ascus(rnd, d, nu) {
    const t = Cx.tetrad(rnd, d + 0.001, nu);
    const al = t.T.map(c => Cx.hAt(c, d) === 0 ? 'M' : 'p');
    const sh = a => rnd() < 0.5 ? a : [a[1], a[0]];
    const top = sh([al[0], al[1]]), bot = sh([al[2], al[3]]);
    const half = rnd() < 0.5;
    const order = (half ? top.concat(bot) : bot.concat(top));
    const sp = []; order.forEach(a => { sp.push(a, a); });
    const mi = al[0] === al[1];
    return { sp, mi };
  }
  function ascusSVG(a) { return `<svg width="104" height="14" viewBox="0 0 104 14">${a.sp.map((x, i) => `<ellipse cx="${7 + i * 12.8}" cy="7" rx="5.6" ry="5.6" fill="${x === 'M' ? '#1b1b1b' : '#e8d9a8'}" stroke="#555" stroke-width=".8"/>`).join('')}</svg>`; }
  function tetradView() {
    main.innerHTML = '';
    if (!TT.hidden) { const r = Cx.rng(Date.now() & 0xffff); TT.hidden = ['A', 'B', 'C'].map((n, i) => ({ n, d: Math.round(6 + r() * 16), nu: 1 })); }
    const w = el('div', { class: 'grid' }); main.appendChild(w);
    const side = el('div', { class: 'card' }); w.appendChild(side);
    side.innerHTML = `<h3>Linear asci</h3><p class="small">In <i>Neurospora</i> the four meiotic products divide once more and stay lined up in the ascus in the order they were made. Spores: black = mutant, tan = normal.</p>
      <p class="small"><b>First-division pattern</b> (4 + 4): no crossover between the gene and the centromere. <b>Second-division</b> (2+2+2+2 or 2+4+2): a crossover separated the alleles only at the second division.</p>
      <p><b>Gene–centromere distance = ½ × (% second-division asci)</b>, because each such ascus has only half of its chromatids recombinant.</p>
      <h3>Lab</h3><label>distance from centromere <b id="td">${TT.d}</b> cM</label><input type="range" min="2" max="90" value="${TT.d}" id="tr" style="width:100%"><label>interference ν <b id="tn">${TT.nu}</b></label><input type="range" min="1" max="4" value="${TT.nu}" id="tnr" style="width:100%">
      <div class="row"><button class="b" data-n="20">Dissect 20</button><button class="b" data-n="200">Dissect 200</button><button class="b ghost" data-n="0">Clear</button></div>`;
    const right = el('div'); w.appendChild(right);
    right.innerHTML = `<div class="card"><h2>Dissection table</h2><div id="tout"></div></div><div class="card"><h2>Unknown genes</h2><p class="small">Three mutants with hidden distances from the centromere. Dissect asci from each, estimate the distance, and check (a generous window: halving the second-division % slightly underestimates the real distance, because double crossovers hide).</p><div id="unk"></div></div>`;
    const ref = () => {
      const n = TT.asci.length, m2 = TT.asci.filter(a => !a.mi).length;
      $('#tout', right).innerHTML = n ? `<p>${n} asci: first-division ${n - m2}, second-division <b>${m2}</b> (${(m2 / n * 100).toFixed(1)}%). Estimated distance <b>${(m2 / n * 50).toFixed(1)} cM</b>; true distance ${TT.d} cM. <span class="small">(Second-division asci top out near 67%, so this method can never read more than about 33 cM, and it already runs a little low before that.)</span></p><div style="display:flex;flex-wrap:wrap;gap:4px 14px">${TT.asci.slice(-60).map(a => ascusSVG(a)).join('')}</div>` : '<p class="small">No asci yet.</p>';
    };
    side.querySelectorAll('button').forEach(b => b.onclick = () => { const n = +b.dataset.n; if (!n) TT.asci = []; else { const rnd = Cx.rng((Math.random() * 2 ** 31) | 0); for (let i = 0; i < n; i++) TT.asci.push(ascus(rnd, TT.d, TT.nu)); sfx('pop'); } ref(); });
    $('#tr', side).oninput = e => { TT.d = +e.target.value; $('#td', side).textContent = TT.d; TT.asci = []; ref(); };
    $('#tnr', side).oninput = e => { TT.nu = +e.target.value; $('#tn', side).textContent = TT.nu; TT.asci = []; ref(); };
    ref();
    const unk = $('#unk', right);
    TT.hidden.forEach(g => {
      g.cnt = g.cnt || { n: 0, m2: 0 };
      const row = el('div', { class: 'q' }, `<b>${g.n}</b> &nbsp; <button class="b ghost" data-k="25">dissect 25</button> <button class="b ghost" data-k="100">100</button> <span class="small" id="s${g.n}"></span> &nbsp; estimate <input type="number" step="1" style="width:70px" id="e${g.n}"> cM <button class="b ghost" id="k${g.n}">check</button> <span id="v${g.n}"></span>`);
      unk.appendChild(row);
      const upd = () => { $('#s' + g.n, row).textContent = g.cnt.n ? `${g.cnt.n} asci, ${g.cnt.m2} second-division` : ''; };
      row.querySelectorAll('[data-k]').forEach(b => b.onclick = () => { const rnd = Cx.rng((Math.random() * 2 ** 31) | 0); for (let i = 0; i < +b.dataset.k; i++) { const a = ascus(rnd, g.d, g.nu); g.cnt.n++; if (!a.mi) g.cnt.m2++; } upd(); sfx('pop'); });
      $('#k' + g.n, row).onclick = () => { const v = parseFloat($('#e' + g.n, row).value); const ok = Math.abs(v - g.d) <= 4 + 0.2 * g.d; $('#v' + g.n, row).innerHTML = ok ? `<b style="color:#1c7a4a">✓ ${g.d} cM</b>` : `<b style="color:#a0261e">${isFinite(v) ? (v > g.d ? 'too far' : 'too near') : 'enter a number'}</b>`; sfx(ok ? 'win' : 'no'); };
      upd();
    });
    window.__tet = { hidden: TT.hidden, ascus };
  }


  // ---------- LOD ----------
  let LD = null;
  function newLod() {
    const r = Cx.rng((Math.random() * 2 ** 31) | 0), th = [0.02, 0.08, 0.18, 0.5, 0.5, 0.31];
    const idx = shuffled(th, (Math.random() * 1e6) | 0);
    LD = idx.map((j, i) => ({ n: 'D' + (i + 1) + 'S' + (100 + Math.floor(r() * 800)), th: th[j], k: 0, m: 0, dec: null }));
  }
  const lodAt = (m, t) => { const n = m.m, k = m.k; if (!n) return 0; if (t <= 0) return k ? -99 : n * Math.log10(2); if (t >= .5) return 0; return (k * Math.log10(t) + (n - k) * Math.log10(1 - t) + n * Math.log10(2)); };
  const lodMax = m => { let b = { t: .5, l: 0 }; for (let t = 0; t <= .5; t += .005) { const l = lodAt(m, t); if (l > b.l) b = { t, l }; } return b; };
  function lodView() {
    if (!LD) newLod();
    main.innerHTML = `<div class="card"><h2>LOD scores: is the marker linked to the disease gene?</h2>
      <p>In humans you can't set up crosses; you read the families you have. Here each <b>meiosis</b> in a large family (phase known) is either recombinant or not between the disease gene and a DNA marker. LOD(θ) = log₁₀ [ θ<sup>k</sup>(1−θ)<sup>n−k</sup> ÷ ½<sup>n</sup> ], the odds in favour of linkage at recombination fraction θ against none. Convention: <b>LOD ≥ 3 declares linkage, ≤ −2 excludes it</b>. Each meiosis costs money. Declare every marker with as few as you can.</p>
      <p class="small">Meioses sampled: <b id="tot"></b></p><div id="mk"></div><canvas id="lc" style="width:100%;height:320px"></canvas><div id="fin"></div><button class="b ghost" id="nl">New family set</button></div>`;
    const mk = $('#mk');
    const upd = () => {
      $('#tot').textContent = LD.reduce((a, m) => a + m.m, 0);
      LD.forEach((m, i) => { const mx = lodMax(m); $('#i' + i).innerHTML = `${m.m} meioses, ${m.k} recombinant · max LOD <b>${mx.l.toFixed(2)}</b> at θ=${mx.t.toFixed(2)} · at θ=0.5: 0 · ${m.m ? (lodAt(m, 0.5) , '') : ''}`; });
      draw();
    };
    LD.forEach((m, i) => {
      const row = el('div', { class: 'q' }, `<b>${m.n}</b> <button class="b ghost" data-k="5">+5</button><button class="b ghost" data-k="20">+20</button> <span class="small" id="i${i}"></span> <span style="display:block;margin-top:6px"><button class="b ghost" data-d="L">linked</button> <button class="b ghost" data-d="U">unlinked</button> <span id="v${i}"></span></span>`);
      mk.appendChild(row);
      row.querySelectorAll('[data-k]').forEach(b => b.onclick = () => { const r = Cx.rng((Math.random() * 2 ** 31) | 0); for (let q = 0; q < +b.dataset.k; q++) { m.m++; if (r() < m.th) m.k++; } sfx('pop'); upd(); });
      row.querySelectorAll('[data-d]').forEach(b => b.onclick = () => {
        const mx = lodMax(m), lo = lodAt(m, 0.5);
        const minLod = Math.min(...[...Array(100)].map((_, j) => lodAt(m, 0.005 + j * 0.0045)));
        const linkedTruth = m.th < .5;
        let msg, ok = false;
        if (b.dataset.d === 'L') { if (mx.l < 3) msg = `LOD only ${mx.l.toFixed(2)}: not enough evidence yet`; else if (!linkedTruth) msg = 'a false positive! (LOD 3 happens by chance about 1 time in 1000... or 1 in 20 in practice)'; else { ok = true; msg = `✓ linked (true θ ${m.th}), estimated ${mx.t.toFixed(2)}`; } }
        else { const ex = lodAt(m, 0.05) <= -2 || lodAt(m, 0.1) <= -2; if (!m.m) msg = 'no data'; else if (linkedTruth && m.th < .2) msg = 'it was linked! You declared too soon.'; else if (lodAt(m, 0.05) > -2 && lodAt(m, 0.1) > -2) msg = `not excluded yet: LOD at θ=0.05 is ${lodAt(m, 0.05).toFixed(1)}, θ=0.1 is ${lodAt(m, 0.1).toFixed(1)}`; else { ok = true; msg = `✓ excluded for θ ≤ 0.1 (true θ ${m.th})`; } }
        m.dec = ok; $('#v' + i, row).innerHTML = `<b style="color:${ok ? '#1c7a4a' : '#a0261e'}">${msg}</b>`; sfx(ok ? 'win' : 'no');
        const done = LD.filter(x => x.dec).length;
        $('#fin').innerHTML = done === LD.length ? `<div class="msg ok"><b>All markers resolved</b> with ${LD.reduce((a, x) => a + x.m, 0)} meioses. Linked markers: ${LD.filter(x => x.th < .5).map(x => x.n + ' (θ ' + x.th + ')').join(', ')}.</div>` : '';
      });
    });
    function draw() {
      const cv = $('#lc'), k = window.devicePixelRatio || 1; cv.width = cv.clientWidth * k; cv.height = 320 * k; const ctx = cv.getContext('2d'); ctx.scale(k, k);
      const w = cv.clientWidth, h = 320, pl = 40, pb = 28, pt = 10, pr = 10, ymax = 6, ymin = -4;
      const X = t => pl + t / .5 * (w - pl - pr), Y = l => h - pb - (Math.max(ymin, Math.min(ymax, l)) - ymin) / (ymax - ymin) * (h - pb - pt);
      ctx.font = '11px system-ui'; ctx.fillStyle = '#6c7a78'; ctx.strokeStyle = '#e1d9c4';
      for (let l = ymin; l <= ymax; l += 2) { ctx.beginPath(); ctx.moveTo(pl, Y(l)); ctx.lineTo(w - pr, Y(l)); ctx.stroke(); ctx.textAlign = 'right'; ctx.fillText(l, pl - 4, Y(l) + 4); }
      ctx.textAlign = 'center'; for (let t = 0; t <= .5; t += .1) ctx.fillText(t.toFixed(1), X(t), h - pb + 14); ctx.fillText('recombination fraction θ', w / 2, h - 4);
      ctx.setLineDash([5, 4]); ctx.strokeStyle = '#1c7a4a'; ctx.beginPath(); ctx.moveTo(pl, Y(3)); ctx.lineTo(w - pr, Y(3)); ctx.stroke(); ctx.strokeStyle = '#a0261e'; ctx.beginPath(); ctx.moveTo(pl, Y(-2)); ctx.lineTo(w - pr, Y(-2)); ctx.stroke(); ctx.setLineDash([]);
      const cols = ['#2a6f6a', '#c9602b', '#2b4c8a', '#6a2f8a', '#a08a1e', '#555'];
      LD.forEach((m, i) => { if (!m.m) return; ctx.strokeStyle = cols[i]; ctx.lineWidth = 2; ctx.beginPath(); for (let t = 0.003; t <= .5; t += .004) { const l = lodAt(m, t); t < .004 ? ctx.moveTo(X(t), Y(l)) : ctx.lineTo(X(t), Y(l)); } ctx.stroke(); ctx.fillStyle = cols[i]; ctx.textAlign = 'left'; ctx.fillText(m.n, w - pr - 90, pt + 14 + i * 13); });
    }
    $('#nl').onclick = () => { newLod(); lodView(); };
    upd();
    window.__lod = () => LD;
  }

  // ---------- LEARN ----------
  function learnView() {
    main.innerHTML = `<div class="card"><h2>How a fly tells you where its genes are</h2>
    <p>In 1911 Alfred Sturtevant, an undergraduate in Thomas Hunt Morgan's fly room, went home with a table of Morgan's data and came back the next morning with the first gene map. His idea: genes sit in a line on a chromosome, and the farther apart two genes are, the more often a crossover lands between them. So <b>the fraction of offspring that have a new combination of alleles measures distance</b>.</p>
    <h3>The testcross</h3><p>Take a female heterozygous at several loci, say <i>w</i> (white eyes), <i>m</i> (miniature wings), <i>f</i> (forked bristles). Cross her to a male who is recessive at all of them. Every egg she makes is fertilised by a chromosome carrying only recessive alleles, so each offspring's appearance reveals exactly which alleles came from her. <b>Parental</b> offspring look like one of her two homologs. <b>Recombinants</b> look like a swapped mix.</p>
    <h3>Recombination frequency → centimorgans</h3><p>1 cM = 1% recombinants between two genes that are close together. The unit is named for Morgan. A centimorgan is really "1 crossover per 100 meioses on average", and that is why a long distance can exceed 50: the map can run to over 100 cM, but pairs of genes cannot show more than 50% recombinants (an even number of crossovers brings the alleles back together).</p>
    <h3>Three-point crosses</h3><p>With three genes you can find the middle one without knowing anything else. The rarest class (<b>double crossovers</b>) differs from the parental classes only in the middle gene. The coefficient of coincidence, observed ÷ expected doubles, is almost always below 1: a crossover makes another nearby less likely. That is <b>interference</b>, and here it is built into the simulation as a gamma-spaced renewal process.</p>
    <h3>Mapping functions</h3><p>Haldane assumes no interference: r = ½(1 − e<sup>−2d</sup>). Kosambi allows partial interference: r = ½ tanh(2d). The Curve tab shows both beside simulated data.</p>
    <h3>What's real here</h3><p>Gene names and positions are the published map positions of <i>Drosophila melanogaster</i> loci (X, 2, 3). The crossover process is a simulation (no chromatid interference, the commonest chromosomes are treated as one chiasma process per bivalent). The flies are drawings.</p>
    <p class="small">Expected structure of each case: pick a gene order, drag genes to distances, submit. The checker accepts either direction of the map and tolerates sampling noise.</p></div>`;
  }

  // ---------- tabs ----------
  const views = { cases: casesView, lab: benchView, curve: curveView, tetrad: tetradView, lod: lodView, desk: deskView, learn: learnView };
  function go(t) { tab = t; document.querySelectorAll('#tabs button').forEach(b => b.classList.toggle('on', b.dataset.t === t)); views[t](); }
  document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => go(b.dataset.t));
  window.addEventListener('hashchange', () => { const t = location.hash.slice(1); if (views[t]) go(t); });
  go(views[location.hash.slice(1)] ? location.hash.slice(1) : 'cases');
})();
