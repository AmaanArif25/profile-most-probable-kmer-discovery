"""
Profile-Most Probable k-mer Solver
==================================
Identifies the k-mer within a genomic sequence that maximizes the likelihood
of generation under a given 4 x k Position Weight / Profile Matrix.

Reference:
    Compeau, P., & Pevzner, P. (2015). Bioinformatics Algorithms: An Active
    Learning Approach (Vol. 1). Active Learning Publishers.
"""

import sys
from typing import Dict, List, Tuple


def compute_kmer_probability(kmer: str, profile: Dict[str, List[float]]) -> float:
    """Calculates the joint probability of a k-mer given a profile matrix.

    Assumes positional independence across motif columns (Stormo, 2000):
        P(kmer | Profile) = prod_{j=0}^{k-1} Profile[kmer[j]][j]

    Args:
        kmer: A DNA substring of length k over {'A', 'C', 'G', 'T'}.
        profile: Dictionary mapping each nucleotide to a list of k floats.

    Returns:
        The joint probability of observing the k-mer under the profile.
    """
    probability = 1.0
    for position, nucleotide in enumerate(kmer):
        probability *= profile[nucleotide][position]
    return probability


def profile_most_probable_kmer(
    text: str, k: int, profile: Dict[str, List[float]]
) -> str:
    """Identifies the first k-mer in `text` that maximizes profile probability.

    Args:
        text: Target DNA sequence of length N >= k.
        k: Length of the motif (k-mer) to evaluate.
        profile: Profile matrix formatted as {'A': [...], 'C': [...], 'G': [...], 'T': [...]}.

    Returns:
        The Profile-most probable k-mer in `text`. Defaults to `text[:k]` if
        all k-mers have zero probability.

    Raises:
        ValueError: If `k` is invalid or `text` is shorter than `k`.
    """
    if k <= 0 or k > len(text):
        raise ValueError(f"Invalid motif length k={k} for sequence of length {len(text)}.")

    # Initialize max_prob to -1.0 so that a valid k-mer with probability 0.0
    # still updates cleanly while preserving the first-occurrence tie-breaker.
    max_prob: float = -1.0
    most_probable: str = text[:k]

    # Slide a window of size k across all (N - k + 1) possible positions
    for i in range(len(text) - k + 1):
        candidate_kmer = text[i : i + k]
        current_prob = compute_kmer_probability(candidate_kmer, profile)

        # Strictly greater (>) enforces deterministic first-occurrence tie-breaking
        if current_prob > max_prob:
            max_prob = current_prob
            most_probable = candidate_kmer

    return most_probable


def parse_stdin() -> Tuple[str, int, Dict[str, List[float]]]:
    """Parses standard input according to the Rosalind/Stepik specification."""
    lines = [line.strip() for line in sys.stdin if line.strip()]
    if len(lines) < 6:
        raise ValueError("Expected at least 6 non-empty lines from stdin.")

    text = lines[0]
    k = int(lines[1])
    nucleotides = ["A", "C", "G", "T"]
    profile: Dict[str, List[float]] = {}

    for idx, nuc in enumerate(nucleotides):
        row = [float(val) for val in lines[2 + idx].split()]
        if len(row) != k:
            raise ValueError(f"Profile row '{nuc}' has length {len(row)}, expected {k}.")
        profile[nuc] = row

    return text, k, profile


if __name__ == "__main__":
    dna_text, motif_length, profile_matrix = parse_stdin()
    result = profile_most_probable_kmer(dna_text, motif_length, profile_matrix)
    print(result)
