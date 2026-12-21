const test = require('node:test');
const assert = require('node:assert/strict');
const B = require('../biology.js');

test('strand orientation, transcription and composition', () => {
  assert.equal(B.complement('ATGC'), 'TACG');
  assert.equal(B.reverseComplement('ATGC'), 'GCAT');
  assert.equal(B.reverseComplement(B.reverseComplement('TGGAA')), 'TGGAA');
  assert.equal(B.rna('ATGCTT'), 'AUGCUU');
  assert.equal(B.composition('ATGCGATCGATCGGCTAGCTAG').gc, 12/22);
  assert.deepEqual(B.composition('CCCC').counts, {A:0,C:4,G:0,T:0});
  assert.throws(() => B.normalize('AUCGT'));
  assert.throws(() => B.normalize('NN'));
  assert.throws(() => B.normalize('C'.repeat(B.MAX+1)));
});

test('all standard codons, stop and partial codons, three frames', () => {
  assert.equal(Object.keys(B.code).length,64);
  assert.equal(Object.values(B.code).filter(a => a==='*').length,3);
  for (const [codon,aa] of Object.entries(B.code)) {
    assert.ok(B.names[aa]);
    assert.equal(B.translate(B.rna(codon)).codons[0].aa, aa);
  }
  const t = B.translate('aug gcu uaa UUU');
  assert.equal(t.protein,'MA');
  assert.equal(t.codons.map(c=>B.names[c.aa]).join(' – '),'Methionine – Alanine – Stop');
  assert.equal(t.remaining,3);
  assert.deepEqual(t.usage,{ATG:1,GCT:1,TAA:1});
  assert.equal(B.translate('GATGTAA',2).protein,'M');
  assert.equal(B.translate('GGATGTAA',3).stop,6);
  assert.equal(B.translate('CCCCC').remaining,2);
  assert.equal(B.translate('GCTGCT').usage.GCT,2);
});

const effects=(top,bottom,frame=1)=>B.impacts({top,bottom},frame).map(e=>e.kind);
test('synonymous, missense, nonsense, multi-base codons and stop behavior',()=>{
  assert.deepEqual(effects('ATGGCTGAATGGCCAAACGTTTAA','ATGGCCGACTGACCAAACGTTTAA'),['Synonymous','Missense','Nonsense']);
  assert.deepEqual(effects('TTAGCT','CTGGCC'),['Synonymous','Synonymous']);
  assert.deepEqual(effects('TAATTA','TAGATA'),['Stop retained','Unclassified']);
  assert.deepEqual(effects('TGAGCT','TGGGCC'),['Stop lost','Unclassified']);
  assert.deepEqual(effects('TGCTA','AGCCC',2),['Unclassified','Synonymous','Unclassified']);
  assert.deepEqual(effects('TT','TA'),['Unclassified']);
});
test('grouped indels, shifts and disrupted codons',()=>{
  assert.deepEqual(effects('ATG-GCT','ATGAGCA'),['Insertion','Unclassified']);
  assert.deepEqual(effects('ATGGCTGAA','ATG---GAC'),['Deletion','Missense']);
  assert.deepEqual(effects('A---TG','ACCCTT'),['Insertion','Unclassified']);
  assert.match(B.impacts({top:'ATG--',bottom:'ATGCC'})[0].effect,/Frameshift/);
});
test('nested, reverse, shifted and incomplete ORFs with coordinates',()=>{
  const plus=B.orfs('ATGATGTAA');
  assert.deepEqual(plus.map(o=>[o.from,o.to,o.length]),[[1,9,2],[4,9,1]]);
  assert.equal(B.orfs('ATGAA')[0],undefined);
  const o=B.orfs('TTAGGCCAT')[0];
  assert.deepEqual([o.frame,o.from,o.to,o.sequence],['-1',9,1,'ATGGCCTAA']);
  assert.equal(B.orfs('GATGTAA')[0].frame,'+2');
});
test('FASTA accepts wrapped records and rejects malformed entries',()=>{
  assert.deepEqual(B.fasta('>one\r\nAt\r\ngc\r\n>two\n AUG'),[{name:'one',dna:'ATGC'},{name:'two',dna:'ATG'}]);
  for(const t of ['>a\n>b\nAC','>x\nAGX','GG','>\nCAT','>a\nAG\n>b\nAG']) assert.throws(()=>B.fasta(t,1));
});
