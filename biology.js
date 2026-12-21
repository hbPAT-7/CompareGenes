/* GeneCompare. All sequence and alignment functions are local and deterministic. */
'use strict';
const Bio = (() => {
  const MAX = 2000;
  const bases = 'ACGT';
  const pairs = {A:'T', C:'G', G:'C', T:'A'};
  const complement = dna => Array.from(dna, b => pairs[b]).join('');
  const reverseComplement = dna => complement(dna).split('').reverse().join('');
  const rna = dna => dna.replaceAll('T', 'U');

  // Standard genetic code, NCBI table 1. Order within each codon is T, C, A, G.
  const names = {
    A:'Alanine', C:'Cysteine', D:'Aspartic acid', E:'Glutamic acid', F:'Phenylalanine',
    G:'Glycine', H:'Histidine', I:'Isoleucine', K:'Lysine', L:'Leucine', M:'Methionine',
    N:'Asparagine', P:'Proline', Q:'Glutamine', R:'Arginine', S:'Serine', T:'Threonine',
    V:'Valine', W:'Tryptophan', Y:'Tyrosine', '*':'Stop'
  };
  const code = {};
  const letters = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  for (const a of 'TCAG') for (const b of 'TCAG') for (const c of 'TCAG') {
    code[a+b+c] = letters[Object.keys(code).length];
  }

  // Normalize RNA and coding DNA to one alphabet for comparison.
  function normalize(input, limit = MAX) {
    const text = input.replace(/\s/g, '').toUpperCase();
    if (text.length > limit) throw Error('Use up to ' + limit + ' bases per sequence.');
    const bad = text.search(/[^ACGTU]/);
    if (bad >= 0) throw Error('Invalid base at position ' + (bad+1) + '. Use A, C, G and either T or U.');
    if (text.includes('T') && text.includes('U')) throw Error('Use T for DNA or U for RNA in one sequence. Do not mix them.');
    return text.replaceAll('U','T');
  }

  function composition(dna) {
    const counts = {A:0, C:0, G:0, T:0};
    for (const b of dna) counts[b]++;
    return {counts, gc:dna.length ? (counts.G + counts.C) / dna.length : 0};
  }

  // Frame 1 starts at the first base. A stop is displayed but is never an amino acid.
  function translate(input, frame = 1) {
    const dna = normalize(input);
    if (![1,2,3].includes(frame)) throw Error('Choose frame 1, 2 or 3.');
    const codons = [], usage = {};
    let protein = '', stop = null, i = frame - 1;
    for (; i + 2 < dna.length; i += 3) {
      const triplet = dna.slice(i, i+3);
      const aa = code[triplet];
      codons.push({start:i+1, triplet, aa});
      usage[triplet] = (usage[triplet] || 0) + 1;
      if (aa === '*') { stop = i+1; break; }
      protein += aa;
    }
    return {codons, usage, protein, stop, remaining:Math.max(0, dna.length - (stop ? stop+2 : i))};
  }

  return {MAX, bases, names, code, normalize, complement, reverseComplement, rna, translate, composition};
})();
if (typeof module !== 'undefined') module.exports = Bio;
