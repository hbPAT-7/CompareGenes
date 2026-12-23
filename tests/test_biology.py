"""Run with plain CPython. No browser, packages or network are needed."""

import unittest

import biology as bio


class AnalysisTests(unittest.TestCase):
    def test_walkthrough(self):
        pair = bio.align("ATGGCTGAATGGCCAAACGTTTAA", "ATGGCCGACTGACCAAACGTTTAA")
        self.assertEqual(pair["identity"], .875)
        events = bio.impacts(pair)
        self.assertEqual([e["where"] for e in events], ["6", "9", "12"])
        self.assertEqual([e["kind"] for e in events], ["Synonymous", "Missense", "Nonsense"])
        self.assertEqual(bio.translate(pair["bottom"])["protein"], "MAD")

    def test_strands_frames_and_stops(self):
        self.assertEqual(bio.rna("GCT", "template"), "CGA")
        self.assertEqual(bio.translate("GAUGUAA", 2)["stop"], 5)
        self.assertEqual(bio.orfs("TTAGGCCAT")[0]["from"], 9)
        self.assertEqual([x["length"] for x in bio.orfs("ATGATGTAA")], [2, 1])
        self.assertEqual(len(bio.CODE), 64)
        for codon in bio.CODE:
            self.assertEqual(bio.rna(bio.complement(codon), "template"), bio.rna(codon))

    def test_file_labels_and_rna(self):
        name = "id-" * 40
        records = bio.fasta(">" + name + "1\r\nAU\nG\n>" + name + "2\nATG", keep_input=True)
        self.assertEqual(records[0], {"name": name + "1", "dna": "ATG", "input": "AUG"})
        self.assertEqual(records[1]["name"], name + "2")
        for bad in ("", "plain", ">\nAC", ">a\nAG\n>b\n", ">a\nACZ", ">a\nUT"):
            with self.assertRaises(ValueError):
                bio.fasta(bad)

    def test_limits_and_errors(self):
        self.assertEqual(len(bio.normalize("a" * bio.MAX)), bio.MAX)
        for bad in ("A" * (bio.MAX + 1), "A-A", "TN", "atU"):
            with self.assertRaises(ValueError):
                bio.normalize(bad)
        with self.assertRaises(ValueError):
            bio.align("A", "AA", "position")
        with self.assertRaises(ValueError):
            bio.tree([{"name": "one", "dna": "A"}])

    def test_offsets_and_gaps(self):
        pair = bio.align("TTGCAAA", "CCGCATT", "local")
        self.assertEqual((pair["top"], pair["startA"], pair["endB"]), ("GCA", 3, 5))
        self.assertIsNone(bio.align("A", "T", "local")["identity"])
        deletion = bio.align("ATGAAACCC", "ATGCCC")
        self.assertEqual(bio.mutation_counts(deletion)["deletions"], 1)
        self.assertEqual(deletion["gaps"], 3)
        self.assertEqual(bio.impacts(deletion)[0]["columns"], [3, 4, 5])
        self.assertTrue(bio.align("ATGGCTGAA", "ATGGAC")["tied"])

    def test_tree_order_and_escaped_name(self):
        tree = bio.tree(bio.fasta(">A's\nAAAA\n>B\nAAAA\n>C\nAAAT\n>D\nTTTT"))
        self.assertEqual(tree["distances"][0], [0, 0, .25, 1])
        self.assertAlmostEqual(tree["root"]["height"], 2.75 / 6)
        self.assertIn("'1_A''s'", tree["newick"])
        self.assertTrue(tree["newick"].endswith(";"))


if __name__ == "__main__":
    unittest.main()
