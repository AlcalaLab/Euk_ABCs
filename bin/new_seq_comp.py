#!/usr/bin/env python3

from itertools import product

import codonbias as cb
import numpy as np
import pandas as pd

from Bio import SeqIO

def calc_gc(query_seq: str):
    return 100 * (query_seq.count('G') + query_seq.count('C')) / len(query_seq)

def gc_123(query_seq: str):
    gc12_seq = ''
    gc3_seq = ''

    for n in range(0, len(query_seq) - 3, 3):
        gc12_seq += query_seq[n:n+2]
        gc3_seq += query_seq[2]

    gc12_val = calc_gc(gc12_seq)
    gc3_val = calc_gc(gc3_seq)


def gc3_4fold(query_seq: str):
    fourfold_cdns = ['GCT', 'GCC', 'GCA', '']


def calc_enc(query_seq: str, gcode: int = 1, no_corr: bool = False):
    if no_corr:
        enc = cb.scores.EffectiveNumberOfCodons(genetic_code = gcode)

    else:
        enc = cb.scores.EffectiveNumberOfCodons(genetic_code = gcode, bg_correction = True)


"""
to test below

• Ignore UNCERTAIN labels in label_dict: Only include high-confidence HOST and BYCATCH calls (from your PASS placements) in bycatch_labels, leaving UNCERTAIN or unplaced transcripts out of bycatch_labels so they automatically receive -1 (UNLABELED) and position themselves naturally by sequence composition.
• target_weight (0.3 to 0.5): Keeping target_weight <= 0.5 ensures that if a transcript was mislabeled on a single gene tree (e.g., an HGT gene sitting inside the host genome), its sequence composition still pulls it toward the HOST cluster rather than forcing it into BYCATCH.


"""

from itertools import product
import numpy as np
from sklearn.preprocessing import StandardScaler
import umap


ALL_4MERS = ["".join(p) for p in product("ACGT", repeat=4)]
KMER_INDEX = {k: i for i, k in enumerate(ALL_4MERS)}


def compute_clr_256_tnf_and_gc3(orf_seq):
    """Computes a 257-element vector: 256 strand-specific CLR TNFs + GC3."""
    seq = orf_seq.upper()
    counts = np.full(256, 0.5, dtype=float)

    for i in range(len(seq) - 3):
        idx = KMER_INDEX.get(seq[i : i + 4])
        if idx is not None:
            counts[idx] += 1.0

    log_counts = np.log(counts)
    clr_tnf = log_counts - np.mean(log_counts)

    third_bases = seq[2::3]
    gc3 = (
        (third_bases.count("G") + third_bases.count("C")) / len(third_bases)
        if third_bases
        else 0.5
    )

    return np.append(clr_tnf, gc3)


def build_umap_inputs(orf_dict, label_dict):
    """Builds standardized feature matrix X and integer target array y from {seq_id: seq} and {seq_id: label}."""
    seq_ids = list(orf_dict.keys())
    X = np.vstack([compute_clr_256_tnf_and_gc3(orf_dict[sid]) for sid in seq_ids])
    X_scaled = StandardScaler().fit_transform(X)

    # Map string labels (e.g., "HOST", "BYCATCH") to integers; unlabeled = -1
    unique_labels = sorted(set(label_dict.values()))
    label_to_int = {lbl: idx for idx, lbl in enumerate(unique_labels)}
    int_to_label = {idx: lbl for lbl, idx in label_to_int.items()}

    y = np.array(
        [label_to_int[label_dict[sid]] if sid in label_dict else -1 for sid in seq_ids],
        dtype=int,
    )

    return seq_ids, X_scaled, y, int_to_label


def run_semi_supervised_umap(
    orf_dict, label_dict, n_neighbors=15, min_dist=0.1, target_weight=0.5
):
    """Runs semi-supervised UMAP using {sequence_id: label} anchors and returns per-sequence coordinates."""
    seq_ids, X_scaled, y, int_to_label = build_umap_inputs(orf_dict, label_dict)

    reducer = umap.UMAP(
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        target_weight=target_weight,
        random_state=42,
    )
    embedding = reducer.fit_transform(X_scaled, y=y)

    results = {}
    for i, sid in enumerate(seq_ids):
        results[sid] = {
            "umap_1": float(embedding[i, 0]),
            "umap_2": float(embedding[i, 1]),
            "label": label_dict.get(sid, "UNLABELED"),
        }

    return results, int_to_label
