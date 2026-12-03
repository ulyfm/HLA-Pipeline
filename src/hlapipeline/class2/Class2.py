"""Gibbs-sampling alignment for MHC class II peptide logos.

GibbsCluster aligns variable-length peptides by jointly choosing a motif window
and a sequence cluster.  This module implements the core operation locally so
logo generation does not require a network service or a platform-specific
binary.  It uses a 9-aa MHC-II binding core, pseudocounts, multiple random
starts, and BIC to select the number of clusters.
"""

from __future__ import annotations

import numpy as np


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INDEX = {amino_acid: index for index, amino_acid in enumerate(AMINO_ACIDS)}


class Class2:
    """Align MHC class II peptides to motif cores using Gibbs sampling."""

    def __init__(
        self,
        sequences,
        motif_length: int = 9,
        max_clusters: int = 3,
        iterations: int = 10,
        seeds: int = 2,
        random_state: int = 0,
    ):
        self.sequences = [str(sequence).upper() for sequence in sequences]
        self.motif_length = motif_length
        self.max_clusters = max(1, max_clusters)
        self.iterations = max(1, iterations)
        self.seeds = max(1, seeds)
        self.random_state = random_state

    def _encoded_windows(self):
        """Return valid sequences and every possible encoded motif window."""
        valid_sequences = []
        windows = []
        for sequence in self.sequences:
            if len(sequence) < self.motif_length or any(
                amino_acid not in AA_TO_INDEX for amino_acid in sequence
            ):
                continue
            encoded = np.fromiter(
                (AA_TO_INDEX[amino_acid] for amino_acid in sequence),
                dtype=np.int8,
            )
            valid_sequences.append(sequence)
            windows.append(
                np.lib.stride_tricks.sliding_window_view(encoded, self.motif_length)
                .copy()
            )
        return valid_sequences, windows

    @staticmethod
    def _add_window(counts, cluster, window, amount):
        for position, amino_acid in enumerate(window):
            counts[cluster, position, amino_acid] += amount

    def _window_scores(self, counts, windows):
        """Score all possible windows for one sequence under every cluster."""
        cluster_count = counts.shape[0]
        scores = np.empty((cluster_count, len(windows)), dtype=float)
        for cluster in range(cluster_count):
            probabilities = counts[cluster] / counts[cluster].sum(axis=1, keepdims=True)
            log_probabilities = np.log(probabilities)
            scores[cluster] = [
                sum(log_probabilities[position, amino_acid] for position, amino_acid in enumerate(window))
                for window in windows
            ]
        return scores

    def _sample_solution(self, windows_by_sequence, cluster_count, seed):
        rng = np.random.default_rng(seed)
        sequence_count = len(windows_by_sequence)
        counts = np.full(
            (cluster_count, self.motif_length, len(AMINO_ACIDS)),
            0.5,
            dtype=float,
        )
        assignments = rng.integers(cluster_count, size=sequence_count)
        offsets = np.empty(sequence_count, dtype=int)
        for sequence_index, windows in enumerate(windows_by_sequence):
            offsets[sequence_index] = rng.integers(len(windows))
            self._add_window(
                counts,
                assignments[sequence_index],
                windows[offsets[sequence_index]],
                1,
            )

        for _ in range(self.iterations):
            for sequence_index in rng.permutation(sequence_count):
                cluster = assignments[sequence_index]
                self._add_window(counts, cluster, windows_by_sequence[sequence_index][offsets[sequence_index]], -1)
                scores = self._window_scores(counts, windows_by_sequence[sequence_index])
                # A cluster-size prior discourages tiny accidental clusters.
                cluster_sizes = counts.sum(axis=(1, 2))
                scores += np.log(cluster_sizes / cluster_sizes.sum())[:, None]
                flattened = scores.ravel()
                weights = np.exp(flattened - flattened.max())
                weights /= weights.sum()
                choice = rng.choice(len(flattened), p=weights)
                cluster, offset = np.unravel_index(choice, scores.shape)
                assignments[sequence_index] = cluster
                offsets[sequence_index] = offset
                self._add_window(counts, cluster, windows_by_sequence[sequence_index][offset], 1)

        final_scores = []
        for sequence_index, windows in enumerate(windows_by_sequence):
            probabilities = counts[assignments[sequence_index]]
            probabilities = probabilities / probabilities.sum(axis=1, keepdims=True)
            window = windows[offsets[sequence_index]]
            final_scores.append(
                sum(np.log(probabilities[position, amino_acid]) for position, amino_acid in enumerate(window))
            )
        log_likelihood = float(np.sum(final_scores))
        bic = -2 * log_likelihood + cluster_count * self.motif_length * len(AMINO_ACIDS) * np.log(sequence_count)
        return bic, assignments, offsets

    def align(self):
        """Return ``{cluster_number: [aligned nine-aa cores]}`` for logo generation."""
        valid_sequences, windows_by_sequence = self._encoded_windows()
        if not valid_sequences:
            return {}

        max_clusters = min(self.max_clusters, len(valid_sequences))
        best = None
        for cluster_count in range(1, max_clusters + 1):
            for seed_index in range(self.seeds):
                solution = self._sample_solution(
                    windows_by_sequence,
                    cluster_count,
                    self.random_state + cluster_count * 100 + seed_index,
                )
                if best is None or solution[0] < best[0]:
                    best = solution

        _bic, assignments, offsets = best
        clusters = {}
        for sequence, windows, cluster, offset in zip(
            valid_sequences, windows_by_sequence, assignments, offsets
        ):
            clusters.setdefault(int(cluster) + 1, []).append(
                "".join(AMINO_ACIDS[amino_acid] for amino_acid in windows[offset])
            )
        # Make cluster numbering deterministic and put the largest cluster first.
        ordered = sorted(clusters.values(), key=len, reverse=True)
        return {cluster_number: values for cluster_number, values in enumerate(ordered, start=1)}
