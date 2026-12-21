# GeneCompare

**[Open the analysis dashboard](https://hbpat-7.github.io/CompareGenes/)**

What happens when three letters change in a coding sequence? GeneCompare lets you follow each difference from DNA to an RNA codon and its translated amino acid. It runs in the browser using plain JavaScript, HTML and CSS.

## Try the Mutation Impact Explorer

Choose **Load example → Coding changes** and leave the reading frame at **+1**. The two synthetic sequences match at 21 of 24 positions, or 87.50%. The three changes have different consequences.

| Reference position | DNA codons | Amino acid or signal | Classification |
| --- | --- | --- | --- |
| 6 | GCT → GCC | Alanine → Alanine | Synonymous |
| 9 | GAA → GAC | Glutamic acid → Aspartic acid | Missense |
| 12 | TGG → TGA | Tryptophan → Stop | Nonsense |

Open **Proteins & codons** to see why the predicted sample product has three amino acids and the reference has seven. The stop signal is shown separately. Then try **Single insertion**. A gap appears after reference base 6. A one-base insertion would shift the downstream reading frame in this coding example.

The calculations describe possible coding consequences under the chosen assumptions. They cannot establish a change in protein function, gene expression, disease risk or ancestry.

## Explore a sequence

1. Choose **Clear**. Paste DNA or mRNA into either field, or choose **Import FASTA**. Use the 5′ → 3′ direction. Each field accepts up to 2,000 bases. Whitespace and letter case are ignored. Ambiguous bases, input gaps and mixed T/U alphabets are flagged.
2. Read the RNA and reverse complement under the input. **DNA & RNA** shows the paired complement, all four counts, composition bars and GC percentage. Try `ATGC` to get complement `TACG`, reverse complement `GCAT` and RNA `AUGC`. RNA input is normalized to its coding DNA equivalent for DNA analysis.
3. Select a **reading frame**. Frames +1, +2 and +3 start at bases 1, 2 and 3, respectively, in both inputs. Supply a coding region in the correct orientation. GeneCompare does not splice introns or infer the coding boundaries.
4. Open **Proteins & codons**. Translation uses the [NCBI standard genetic code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG1) from the selected base through the first stop. The preview does not require AUG. Try `AUG GCU UAA` for Methionine – Alanine – Stop. Usage percentages count complete translated codons, including the first stop. Incomplete trailing bases are reported. Expand the manual comparison to enter two protein strings using the 20 standard one-letter codes.
5. Open **ORF finder** to inspect complete ATG-to-stop candidates across all six frames, including nested starts. Each start ends at the next in-frame TAA, TAG or TGA. Coordinates are 1-based, include the stop, and decrease on the reverse strand. Length excludes the stop. The longest candidates appear first.

## Compare sequences

| Mode | Meaning |
| --- | --- |
| Global · Needleman–Wunsch | Align both inputs from end to end, including leading and trailing gaps. |
| Local · Smith–Waterman | Find the highest-scoring region and report its coordinates. No positive score means no local comparison. |
| Position by position | Compare equal-length inputs directly without adding gaps. |

A match scores +2, a mismatch −1 and each gap column −2. Ties prefer the diagonal, then a gap in the sample, then a gap in the reference. Identity is exact matches divided by alignment columns, including gaps. Orange marks substitutions and purple marks gaps. The CSV contains one row per displayed alignment column with the corresponding 1-based positions. Full-input GC content is the proportion of G and C bases.

**Mutation impact** always uses the global DNA alignment, even if the viewer is set to local. Changes in one reference codon are grouped. Consecutive gap columns of the same kind form a single insertion or deletion event. Indel length divisible by three preserves the downstream frame if the gap is coding. Codons affected by shifted boundaries, incomplete codons and changes after a stop are left unclassified. Repeated sequence can produce multiple equally good gap placements. Protein comparisons use exact matches with the same simple scoring, without a protein substitution matrix.

## Files, databases and trees

- **FASTA** supports wrapped lines. Upload or paste one record for one field, two to replace both, or 3–12 for a tree. Choose **Phylogeny only** to load a tree without replacing the pair. Files stay local. Use at most 1 MB per file.
- **NCBI lookup** requests a 1-based inclusive range through [NCBI EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/). Only the accession, range and request settings go to NCBI. If a browser blocks the request, use the FASTA link in the dialog and paste the record back into the app. Check the strand, feature coordinates and sequence type in the original record.
- **BLAST** shows a preview of the selected DNA. Only **Send to NCBI BLAST** passes the sequence to [NCBI Nucleotide BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&PROGRAM=blastn). Choose a database and run the search there. Results stay at NCBI. Avoid sending private data. If the query does not carry over, use the provided copy button.
- **Phylogeny** accepts 2–12 related sequences, up to 1,000 bases each, in the same orientation. Pairwise distances are one minus global alignment identity. UPGMA joins the nearest groups using the mean over all cross-group leaf pairs. The distance matrix and Newick file use the input order as a numeric prefix. This simple exploratory method assumes equal rates, has no evolutionary correction or confidence estimates and does not establish ancestry.

## Run and test

Use the live site or [download the repository ZIP](https://github.com/hbPAT-7/CompareGenes/archive/refs/heads/main.zip). Extract the files together and open `index.html`. All local analyses work offline. The two NCBI features need internet access.

The interface is in `index.html`, `styles.css` and `app.js`. The algorithms in `biology.js` have no dependencies. Run the tests from the project root with Node.js 20 or later.

```sh
node --test tests/analysis.test.cjs
```

The source is on `main`. Merge tested releases into `gh-pages`, which serves the repository root. Check [GitHub Actions](https://github.com/hbPAT-7/CompareGenes/actions) for the Pages deployment.
