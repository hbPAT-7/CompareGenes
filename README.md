# GeneCompare

**[Open the analysis dashboard](https://hbpat-7.github.io/CompareGenes/)**

What happens when three letters change in a coding sequence? GeneCompare lets you follow each difference from DNA to an RNA codon and its translated amino acid. The analysis is written in **Python** and runs on your device using MicroPython and WebAssembly. Learn and Advanced use the same engine. No server receives your sequences for local comparisons.

## Try a two-minute investigation

The site opens in **Learn** with a made-up example. No account or files are needed.

1. Choose **See results**. Each column lines up a letter in the starting sequence (reference) with a letter in the second sequence (sample).
2. Select the highlighted letters at **6**, **9** and **12**. Follow each group of three from DNA to messenger RNA to the amino acid. Use **Next** to step through the changes. Try the quick check and read the feedback.
3. At position 12, change the sample’s A back to G. What happens to its predicted protein length? Check the new count and choose **See both proteins** to compare the messages.
4. Try **mRNA translation** to read one group at a time. Choose **Glossary** to look up an unfamiliar term. **Undo clear** restores the cleared inputs until you start another sequence.

Use **Advanced** to see all the measurements, open a file or change the reading frame. Switching views keeps your inputs. Learn compares the whole sequences and uses the selected reading frame. Returning to Advanced restores the alignment method you were using.

## Which DNA strand do I have?

Choose a strand above the two input boxes. The labels show the direction to read from left to right. You can also switch strands beside the codon diagram. The letters you enter stay the same, and the app interprets both inputs using the new setting.

| Input strand | GCT gives | GCC gives | What happens |
| --- | --- | --- | --- |
| Coding DNA 5′ → 3′ (default) | GCU · Alanine | GCC · Alanine | The mRNA matches coding DNA with U in place of T. |
| Template DNA 3′ → 5′ | CGA · Arginine | CGG · Arginine | The mRNA pairs with the template. A gives U, T gives A, C gives G and G gives C. |

These are different ways to interpret the same letters. On **one DNA molecule**, coding 5′-GCT-3′ pairs with template 3′-CGA-5′. Both describe the same mRNA, 5′-GCU-3′.

The app always shows mRNA 5′ → 3′. If your template is written 5′ → 3′, reverse the order of its letters before entering it in template mode. For mRNA, choose **Coding DNA** and enter the RNA as written. Examples reset to the coding setting.

The alignment, base counts and positions use the input letters. Translations and predicted effects follow the mRNA. Positive ORF frames start on the coding strand, and both strands are searched.

## Read the dashboard

In **Advanced**, choose **See results** to see the results together. They update as you edit the sequences or change the reading frame.

- Compare DNA length, GC content, complete ORF counts and translated protein length side by side. Select a row label to open its analysis. ORFs include all six frames. Protein length uses the chosen frame and excludes the stop.
- Select **DNA similarity** or **Alignment score** to inspect the alignment. Changing its method updates identity, score and differing columns. **Mutation events** always uses the full global comparison. Each substituted base counts once and a consecutive insertion or deletion counts once. For example, a three-base deletion spans three differing columns and counts as one event.
- The tree starts with the current pair. Choose **Phylogeny → Load tree example** to compare four synthetic sequences. Switch between **Current pair** and **FASTA dataset** above the preview. A two-tip tree shows distance only.

## Try the Mutation Impact Explorer

Choose **Coding changes** in the example menu and leave the reading frame at **+1**. The two synthetic sequences match at 21 of 24 positions, or 87.50%. The three changes have different consequences.

| Reference position | DNA codons | Amino acid or signal | Classification |
| --- | --- | --- | --- |
| 6 | GCT → GCC | Alanine → Alanine | Synonymous |
| 9 | GAA → GAC | Glutamic acid → Aspartic acid | Missense |
| 12 | TGG → TGA | Tryptophan → Stop | Nonsense |

Choose a highlighted base in the global alignment or a position in the table. The explorer shows both DNA and RNA codons, the changed letters, the amino acids and an interpretation. Filter by mutation type or use **Prev** and **Next**. Choose **Show in global alignment** to return to the selected change. Two substitutions in a single codon count as two events but share one interpretation.

Open **Proteins & codons** to see why the predicted sample product has three amino acids and the reference has seven. The stop signal is shown separately. Then try **Single insertion**. A gap appears after reference base 6. A one-base insertion would shift the downstream reading frame in this coding example.

The calculations describe possible coding consequences under the chosen assumptions. They cannot establish a change in protein function, gene expression, disease risk or ancestry.

## Explore a sequence

1. Choose **Clear**. Paste DNA or mRNA into either field, or choose **Import FASTA**. Check the direction on the selected strand button. Each field accepts up to 2,000 bases. Whitespace and letter case are ignored. Ambiguous bases, input gaps and mixed T/U alphabets are flagged.
2. Read the RNA and reverse complement under the input. **DNA & RNA** shows the paired complement, all four counts, composition bars and GC percentage. In coding mode, try `ATGC` to get complement `TACG`, reverse complement `GCAT` and RNA `AUGC`. RNA input is normalized to its coding DNA equivalent for DNA analysis.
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
- **NCBI lookup** requests a 1-based inclusive range through [NCBI EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/). The lookup keeps the returned order for coding DNA and reverses it for template DNA. This lets you read a template from 3′ to 5′. Manually pasted or imported sequences keep the order you supplied. Only the accession, range and request settings go to NCBI. If a browser blocks the request, use the FASTA link in the dialog and paste the record back into the app. Check the strand, feature coordinates and sequence type in the original record.
- **BLAST** shows a preview of the selected DNA. Only **Send to NCBI BLAST** passes the displayed coding DNA to [NCBI Nucleotide BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&PROGRAM=blastn). Choose a database and run the search there. Results stay at NCBI. Avoid sending private data. If the query does not carry over, use the provided copy button.
- **Phylogeny** accepts 2–12 related sequences, up to 1,000 bases each, in the same orientation. Pairwise distances are one minus global alignment identity. UPGMA joins the nearest groups using the mean over all cross-group leaf pairs. The distance matrix and Newick file use the input order as a numeric prefix. This simple exploratory method assumes equal rates, has no evolutionary correction or confidence estimates and does not establish ancestry.

## Save and cite an analysis

**Sources** lists the current input sources, the genetic code and alignment references. For a sequence fetched from NCBI, it includes a link to the accession, the requested range and retrieval date. Editing the field clears that attribution.

Choose **Export report → Download HTML report**. The report includes input sequences and labels, summary measurements, the selected alignment, all mutation groups even when filtered, translated proteins, ORFs, the displayed tree and source links. If you chose local or position-by-position alignment, the report also includes the global alignment used for classification. Open the file in a browser to print or save a PDF. Review the sequence data before sharing it.

## Run the dashboard

Use the [live dashboard](https://hbpat-7.github.io/CompareGenes/) or [download the offline site](https://github.com/hbPAT-7/CompareGenes/archive/refs/heads/gh-pages.zip). Extract the ZIP and open `index.html` in a modern browser with WebAssembly enabled. Keep the `dist` folder with it. The interpreter is included. Only NCBI lookup and BLAST require internet access.

## Use Python directly

The source branch (`main`) also works with standard Python 3. No packages are needed for the analysis or Python tests. From the repository root, try the same example as the website.

```python
from biology import align, impacts

pair = align("ATGGCTGAATGGCCAAACGTTTAA", "ATGGCCGACTGACCAAACGTTTAA")
print(f'{pair["identity"]:.2%} identity')
for event in impacts(pair):
    print(event["where"], event["kind"])
```

Expect 87.50% identity and changes at positions 6, 9 and 12. Run `python -m unittest discover -s tests` to test Python by itself.

## Build and test the site

Use Python 3.11 or 3.12 and Node.js 20 or later. In a virtual environment, run these commands from the source branch.

```sh
python -m pip install -r requirements-build.txt
npm ci
npm test
```

This builds `dist/python.js`, runs the Python suite, then runs the analysis and interface tests using the WebAssembly interpreter. Open `index.html` after the build. To rebuild without testing, run `python build.py`.

- [biology.py](biology.py) handles input checks, FASTA records, translation, reading frames, alignment summaries, coding changes and trees.
- [alignment.py](alignment.py) implements alignment scoring and traceback. The web build compiles this loop from Python to JavaScript with PScript to keep long comparisons responsive. The Python module runs the same function directly.
- [bridge.py](bridge.py) exposes the analysis to the browser. [engine.js](engine.js) starts MicroPython and passes input as data. The HTML, CSS and JavaScript handle the interface, lessons, file downloads and optional NCBI links.
- [build.py](build.py) packages the pinned interpreter, Python sources and compiled alignment function. See [third-party notices](THIRD_PARTY.txt).

For a release, merge the tested source into `gh-pages` and include the freshly built `dist/python.js` in the same release commit. Keep `.nojekyll` on that branch. Check [GitHub Actions](https://github.com/hbPAT-7/CompareGenes/actions) for the Pages deployment.
