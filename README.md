# GeneCompare

**[Open GeneCompare](https://hbpat-7.github.io/CompareGenes/)** · [View the source](./index.html)

Convert a coding DNA sequence to RNA or compare two short DNA sequences. GeneCompare highlights uracil in green and differences between DNA sequences in orange.

## Convert DNA to RNA

1. Choose **Clear** and paste your DNA into either field.
2. Read the RNA directly below the DNA. It updates as you type.
3. Choose **Copy RNA** to copy the RNA letters without the labels or formatting.

Enter the **coding strand** in the 5′ → 3′ direction. The corresponding RNA has uracil (U) wherever the coding DNA has thymine (T). The other letters stay in place. For example, `ATGCTT` becomes `AUGCUU`.

Each field converts independently, even when the sequences differ in length. The original DNA stays in the input fields and is used for the comparison, base counts and CSV export. This conversion assumes coding DNA and does not infer strand orientation or RNA processing.

## Try the example

Open the live app above or download `index.html` and open it in a browser. The app uses HTML, CSS and JavaScript. It runs locally with no installation or account.

Choose **Load example** to restore this pair of synthetic sequences.

| Sequence | DNA | G + C | GC content |
| --- | --- | ---: | ---: |
| Reference | `ATGCGATCGATCGGCTAGCTAG` | 12 of 22 | 54.55% |
| Sample | `ATGCGGTCGATCGACTAGCTAG` | 12 of 22 | 54.55% |

Both sequences contain 5 A, 5 C, 7 G and 5 T bases. The sample has a G in place of A at position 6 and an A in place of G at position 14. The counts stay the same because those two letters traded places. The sequences match at 20 of 22 positions, giving **90.91% identity**.

**Try one edit.** In the sample, replace the sixth letter with A. Before you edit, predict whether the identity and GC content will move in the same direction.

<details>
<summary>Check the prediction</summary>

Identity rises to 95.45% (21 of 22 positions). Sample GC content falls to 50.00% (11 of 22 bases). Position 14 is the only remaining difference.

</details>

## How the calculations work

- **GC content** divides the number of G and C bases by the sequence length, then multiplies by 100.
- **Identity** divides the number of matching positions by the common length, then multiplies by 100. The first base is position 1.
- **Export CSV** saves one row per position, including both letters and the comparison result. The export contains the sequences, so keep it private if needed.

## Scope

Enter up to 500 bases per field using A, C, G and T. The app accepts lowercase letters and ignores whitespace. It flags other characters. You can use one field for RNA conversion, counts and GC content.

Use equal-length sequences in the same orientation with corresponding positions. The app compares letters directly. It does no sequence alignment and cannot identify insertions, deletions, biological causes or medical effects.

## Check your changes

| Reference | Sample | Expected result |
| --- | --- | --- |
| `atg ctt` | Empty | Reference RNA is `AUGCUU` |
| `TT` | `CTG` | RNA sequences are `UU` and `CUG`. No position comparison. |
| `ACGT` | `ac gt` | 100.00% identity, 50.00% GC for both |
| `AAAA` | `AATA` | 75.00% identity, one difference at position 3 |
| `AA` | `GG` | 0.00% identity, 0.00% and 100.00% GC |
| `ACG` | `ACGT` | Separate counts and a length warning |
| `ACGT` | `ACNT` | Reference RNA is `ACGU`. Invalid sample character at position 3 clears the sample RNA. |

To explore the code, open `index.html` and search for `codingDNAtoRNA`, `composition` and `compare`. These functions handle transcription, base counts and position matching.

## Publish an update

The source lives on `main`. GitHub Pages serves the root of `gh-pages`. After testing a change on `main`, merge it into `gh-pages` to update the [live app](https://hbpat-7.github.io/CompareGenes/). You can follow the deployment in [GitHub Actions](https://github.com/hbPAT-7/CompareGenes/actions).
