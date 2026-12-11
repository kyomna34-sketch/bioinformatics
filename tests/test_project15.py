import os, random, sys, tempfile, unittest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from debruijn import *
from debruijn.eulerian import weakly_connected
import main as cli

D = os.path.join(os.path.dirname(__file__), "..", "data")

class TestKmers(unittest.TestCase):                      # K-mer developer
    def test_generate_and_duplicates(self):
        self.assertEqual(generate_kmers("ACGTA", 3), ["ACG", "CGT", "GTA"])
        self.assertEqual(generate_kmers("AAAAA", 3), ["AAA"] * 3)
    def test_counts(self):
        self.assertEqual(kmer_counts(generate_kmers("AAAAA", 3))["AAA"], 3)
    def test_bad_input(self):
        for args in [("ACGT", 1), ("AC", 3), ("ACGN", 2)]:
            with self.assertRaises(ValueError): generate_kmers(*args)
    def test_files(self):
        self.assertEqual(len(read_kmer_file(f"{D}/duplicates_AAAAA.txt")), 3)
        self.assertEqual(len(read_fasta(f"{D}/reference_synthetic.fasta")[0][1]), 59)
    def test_reads_distinct(self):
        reads = ["ACGTTG", "GTTGCA"]
        self.assertEqual(len(kmers_from_reads(reads, 4)), 6)
        self.assertEqual(len(kmers_from_reads(reads, 4, distinct=True)), 5)

class TestGraph(unittest.TestCase):                      # Graph developer
    def test_multigraph_degrees(self):
        g = DeBruijnGraph(["AAA"] * 3)
        self.assertEqual(len(g.edges), 3)
        self.assertEqual((g.indeg["AA"], g.outdeg["AA"]), (3, 3))
        self.assertEqual(g.summary()["self_loops"], 3)
    def test_hand_worked_degrees(self):
        g = DeBruijnGraph(generate_kmers("ACGTTGCA", 4))
        self.assertEqual(g.balance("ACG"), 1); self.assertEqual(g.balance("GCA"), -1)
        self.assertTrue(all(g.balance(n) == 0 for n in ["CGT", "GTT", "TTG", "TGC"]))
        self.assertEqual(sum(g.indeg.values()), sum(g.outdeg.values()))
    def test_mixed_lengths_rejected(self):
        with self.assertRaises(ValueError): DeBruijnGraph(["ACG", "ACGT"])

class TestEulerian(unittest.TestCase):                   # Graph theory lead
    def chk(self, kmers): return check_eulerian(DeBruijnGraph(kmers))
    def test_circuit(self): self.assertEqual(self.chk(read_kmer_file(f"{D}/balanced_circuit.txt")).kind, "circuit")
    def test_path_start(self):
        c = self.chk(read_kmer_file(f"{D}/semibalanced_ref.txt"))
        self.assertEqual((c.kind, c.start, c.end), ("path", "ACG", "GCA"))
    def test_invalid_cases(self):
        for f, word in [("invalid_imbalance.txt", "out-in"), ("invalid_disconnected.txt", "connected"),
                        ("invalid_missing_kmer.txt", ""), ("invalid_error_kmer.txt", "")]:
            c = self.chk(read_kmer_file(f"{D}/{f}"))
            self.assertEqual(c.kind, "invalid", f); self.assertIn(word, c.reason)
    def test_disconnected_is_balanced(self):
        g = DeBruijnGraph(read_kmer_file(f"{D}/invalid_disconnected.txt"))
        self.assertTrue(all(g.balance(n) == 0 for n in g.nodes)); self.assertFalse(weakly_connected(g))

class TestTraversal(unittest.TestCase):                  # Traversal developer
    def test_known_answer_exact(self):
        g, chk, path, seq = assemble(generate_kmers("ACGTTGCA", 4))
        self.assertEqual(seq, "ACGTTGCA"); self.assertTrue(verify_all_edges_used(g, path))
    def test_duplicates_used_each_once(self):
        g, _, path, seq = assemble(["AAA"] * 3)
        self.assertEqual(seq, "AAAAA"); self.assertEqual(len(path), 4)
    def test_circuit_path_closed(self):
        _, _, path, _ = assemble(read_kmer_file(f"{D}/balanced_circuit.txt"))
        self.assertEqual(path[0], path[-1]); self.assertEqual(len(path), 5)
    def test_verify_detects_missing_edge(self):
        g, _, path, _ = assemble(generate_kmers("ACGTTGCA", 4))
        self.assertFalse(verify_all_edges_used(g, path[:-1]))
    def test_invalid_rejected(self):
        for f in ["invalid_imbalance.txt", "invalid_disconnected.txt", "invalid_missing_kmer.txt"]:
            with self.assertRaises(ValueError): assemble(read_kmer_file(f"{D}/{f}"))
    def test_random_references_always_valid(self):
        rng = random.Random(1)
        for _ in range(50):
            ref = "".join(rng.choice("ACGT") for _ in range(rng.randint(10, 40)))
            k = rng.randint(2, 6)
            g, chk, path, seq = assemble(generate_kmers(ref, k))
            self.assertTrue(verify_all_edges_used(g, path))
            self.assertEqual(len(seq), len(ref))
            # the assembly has exactly the same k-mer multiset as the reference
            self.assertEqual(kmer_counts(generate_kmers(seq, k)), kmer_counts(generate_kmers(ref, k)))

class TestEvaluation(unittest.TestCase):                 # Testing/integration lead
    def test_edit_distance(self):
        self.assertEqual(edit_distance("kitten", "sitting"), 3); self.assertEqual(edit_distance("", "AC"), 2)
    def test_ambiguity_known_answer(self):
        ref = "TAATGCCATGGGATGT"
        g = DeBruijnGraph(generate_kmers(ref, 3))
        alts, complete = enumerate_assemblies(g, check_eulerian(g).start)
        self.assertTrue(complete); self.assertEqual(alts, {ref, "TAATGGGATGCCATGT"})
    def test_unique_reconstruction(self):
        g = DeBruijnGraph(generate_kmers("ACGTTGCA", 4))
        alts, _ = enumerate_assemblies(g, "ACG"); self.assertEqual(alts, {"ACGTTGCA"})
    def test_every_alternative_has_same_kmers(self):
        ref = "TAATGCCATGGGATGT"; g = DeBruijnGraph(generate_kmers(ref, 3))
        alts, _ = enumerate_assemblies(g, "TA")
        for s in alts: self.assertEqual(kmer_counts(generate_kmers(s, 3)), kmer_counts(generate_kmers(ref, 3)))

class TestCLI(unittest.TestCase):
    def test_exit_codes(self):
        import io, contextlib
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.main(["--ref", "ACGTTGCA", "-k", "4"]), 0)
            self.assertEqual(cli.main(["--kmers", f"{D}/invalid_imbalance.txt"]), 1)
            self.assertEqual(cli.main(["--reads", f"{D}/reads_overlapping.fasta", "-k", "4"]), 1)
            self.assertEqual(cli.main(["--reads", f"{D}/reads_overlapping.fasta", "-k", "4", "--distinct"]), 0)

if __name__ == "__main__":
    unittest.main()
