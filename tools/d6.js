const C = require('../core.js'); require('../levels.js');
const lv=C.LEVELS[5], g=C.makeGeno(lv);
const counts=C.testcross(C.rng(5),g,20000,lv.nu);
const est=C.estimate(counts,g);
console.log(est.groups.map(x=>x.order.map(i=>g.genes[i])+' '+x.pos.map(p=>p.toFixed(0))), est.unlinked.map(i=>g.genes[i]));
console.log(est.R.map(r=>r.map(x=>x.toFixed(2)).join(' ')).join('\n'));
