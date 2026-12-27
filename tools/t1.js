const C = require('../core.js');
const rnd = C.rng(1);
for (const nu of [1,2,4]) {
  const geno = { genes: ['y','w','v','m','f'].slice(0,0).concat(['v','m','f']), homA:[1,1,1], homB:[0,0,0] };
  const c = C.testcross(rnd, geno, 40000, nu);
  const r = (i,j)=>C.rf(c,geno,i,j);
  const a = C.analyse3(c);
  const d12=r(0,1)*100, d23=r(1,2)*100, d13=r(0,2)*100;
  const dco=(c['101']||0)+(c['010']||0);
  console.log('nu',nu,'RF v-m',d12.toFixed(1),'m-f',d23.toFixed(1),'v-f',d13.toFixed(1),'mid',a.middle,'dco',dco, 'coinc', (dco/40000/(r(0,1)*r(1,2))).toFixed(2));
}
console.log(C.chiP(3.84,1), C.chiP(7.81,3));
