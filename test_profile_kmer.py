"""Unit tests validating `profile_most_probable_kmer` against benchmark datasets."""

import unittest
from profile_kmer import profile_most_probable_kmer

class TestProfileMostProbableKmer(unittest.TestCase):
    def test_sample_1(self):
        text = "ACCTGTTTATTGCCTAAGTTCCGAACAAACCCAATATAGCCCGAGGGCCT"
        k = 5
        profile = {
            "A": [0.2, 0.2, 0.3, 0.2, 0.3],
            "C": [0.4, 0.3, 0.1, 0.5, 0.1],
            "G": [0.3, 0.3, 0.5, 0.2, 0.4],
            "T": [0.1, 0.2, 0.1, 0.1, 0.2],
        }
        self.assertEqual(profile_most_probable_kmer(text, k, profile), "CCGAG")

    def test_sample_2(self):
        text = "AGCAGCTTTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATCTGAACTGGTTACCTGCCGTGAGTAAAT"
        k = 8
        profile = {
            "A": [0.7, 0.2, 0.1, 0.5, 0.4, 0.3, 0.2, 0.1],
            "C": [0.2, 0.2, 0.5, 0.4, 0.2, 0.3, 0.1, 0.6],
            "G": [0.1, 0.3, 0.2, 0.1, 0.2, 0.1, 0.4, 0.2],
            "T": [0.0, 0.3, 0.2, 0.0, 0.2, 0.3, 0.3, 0.1],
        }
        self.assertEqual(profile_most_probable_kmer(text, k, profile), "AGCAGCTT")

    def test_sample_3(self):
        text = "TTACCATGGGACCGCTGACTGATTTCTGGCGTCAGCGTGATGCTGGTGTGGATGACATTCCGGTGCGCTTTGTAAGCAGAGTTTA"
        k = 12
        profile = {
            "A": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.1, 0.2, 0.3, 0.4, 0.5],
            "C": [0.3, 0.2, 0.1, 0.1, 0.2, 0.1, 0.1, 0.4, 0.3, 0.2, 0.2, 0.1],
            "G": [0.2, 0.1, 0.4, 0.3, 0.1, 0.1, 0.1, 0.3, 0.1, 0.1, 0.2, 0.1],
            "T": [0.3, 0.4, 0.1, 0.1, 0.1, 0.1, 0.0, 0.2, 0.4, 0.4, 0.2, 0.3],
        }
        self.assertEqual(profile_most_probable_kmer(text, k, profile), "AAGCAGAGTTTA")

    def test_uniform_tie_breaking(self):
        text = "TGCCTA"
        k = 3
        profile = {
            "A": [0.25, 0.25, 0.25],
            "C": [0.25, 0.25, 0.25],
            "G": [0.25, 0.25, 0.25],
            "T": [0.25, 0.25, 0.25],
        }
        self.assertEqual(profile_most_probable_kmer(text, k, profile), "TGC")

if __name__ == "__main__":
    unittest.main()
