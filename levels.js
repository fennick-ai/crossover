(function (root) {
  const C = root.Cx || require('./core.js');
  // genes listed in TRUE order along the main chromosome (lowest pos first), decoys last. phase: array of 0/1 'homA' mutant bits.
  // homA = first homolog (mutant alleles where 1); homB = complement (coupling when all A mutant)
  const L = [
    { id: 1, title: 'Strangers', brief: 'White eyes and miniature wings were both found in one stock; black body turned up in another. Are they on the same chromosome? Place them.',
      genes: ['w', 'm', 'b'], mainChr: 'X', homA: [1, 1, 1], nu: 1, par: 6, seed: 11, hint: 'A pair that assorts independently gives 50% recombinants. 50% looks exactly like two chromosomes.' },
    { id: 2, title: 'Neighbours', brief: 'Yellow body, white eyes and vermilion eyes are all X-linked. Two of them are very close together.',
      genes: ['y', 'w', 'v'], mainChr: 'X', homA: [1, 1, 1], nu: 1, par: 14, seed: 12, hint: 'A gene 1.5 cM from its neighbour shows only about 1 recombinant per 70 flies. You need volume.' },
    { id: 3, title: 'Repulsion', brief: 'This heterozygote got one mutant from each parent, so alleles are in repulsion. Vermilion, miniature, forked.',
      genes: ['v', 'm', 'f'], mainChr: 'X', homA: [1, 0, 1], nu: 1, par: 8, seed: 13, hint: 'The parental classes are the commonest; the phase is shown in the F1 picture, so read it carefully.' },
    { id: 4, title: 'Past 50', brief: 'Yellow and forked are further apart than any pair can show. Without a gene in between you would swear they are nearly unlinked.',
      genes: ['y', 'v', 'm', 'f'], mainChr: 'X', homA: [1, 1, 1, 1], nu: 1, par: 8, seed: 14, hint: 'Recombination frequency saturates below 50%. Add the small intervals instead.' },
    { id: 5, title: 'Interference', brief: 'Chromosome 2: black, purple, vestigial and curved. Crossovers here repel each other, so double crossovers are rare.',
      genes: ['b', 'pr', 'vg', 'c'], mainChr: '2', homA: [1, 0, 1, 0], nu: 4, par: 4, seed: 15, hint: 'With strong interference the middle gene is hardest to tell from double-crossover counts; trust adjacent pairs.' },
    { id: 6, title: 'The long arm', brief: 'Chromosome 3 is long. Roughoid, hairy, ebony and claret, plus a speck mutant someone swears is on 3 as well.',
      genes: ['ru', 'h', 'e', 'ca', 'sp'], mainChr: '3', homA: [1, 1, 0, 1, 1], nu: 2, par: 14, seed: 16, hint: 'Genes 100 cM apart are not an error. Walk the chain and keep an eye on who is unlinked.' },
  ];
  C.LEVELS = L;
  C.tolFor = g => 3 + 0.07 * (Math.max(...g.genes.filter(x => C.GENES[x].chr === g.mainChr).map(x => C.GENES[x].pos)) - Math.min(...g.genes.filter(x => C.GENES[x].chr === g.mainChr).map(x => C.GENES[x].pos)));
  C.makeGeno = function (lv) {
    return { genes: lv.genes, homA: lv.homA.slice(), homB: lv.homA.map(x => 1 - x), mainChr: lv.mainChr, nu: lv.nu };
  };
  if (typeof module !== 'undefined') module.exports = C;
})(typeof window !== 'undefined' ? window : globalThis);
