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
