const C = require('../core.js'); require('../levels.js');
for (const lv of C.LEVELS) {
  const g = C.makeGeno(lv);
  const res = [];
  for (const vials of [2,3,4,6,8,12,16,24]) {
    let ok = 0, T = 40;
    for (let t = 0; t < T; t++) {
      const rnd = C.rng(lv.seed * 1000 + t + vials * 7);
      const counts = C.testcross(rnd, g, vials * 50, lv.nu);
      const est = C.estimate(counts, g, lv.nu>1?'kosambi':'haldane');
      const ans = { pos: {}, unlinked: est.unlinked.map(i => g.genes[i]) };
      // largest group is main
      const main = est.groups.sort((a, b) => b.order.length - a.order.length)[0];
      if (!main) continue;
      main.order.forEach((i, k) => ans.pos[g.genes[i]] = main.pos[k]);
      for (const gr of est.groups.slice(1)) for (const i of gr.order) ans.unlinked.push(g.genes[i]);
      if (C.grade(g, ans, C.tolFor).ok) ok++;
    }
    res.push(vials + ':' + (ok / T * 100 | 0));
  }
  console.log(lv.id, lv.title, 'par', lv.par, res.join(' '));
}
