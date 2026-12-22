#!/usr/bin/env python3

import glob, json, sys, time

from collections import defaultdict
from dataclasses import dataclass, replace
from datetime import timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from ete4 import Tree

from bin import ncbi_taxonomy as nt


@dataclass
class BycatchConfig:
    '''Configuration thresholds for phylogenetic placement verification and single-transcriptome calling.'''

    min_sis_tips: int = 3
    max_sis_tips: int = 15
    max_climb_tips: int = 25
    min_clade_tips: int = 8
    max_clade_tips: int = 50
    blen_ptile: float = 90.0
    min_lwr: float = 0.7
    min_clade_lwr: float = 0.8
    max_rel_edpl: float = 1.5
    tight_clade_rel_edpl: float = 0.25
    local_clade_blens: bool = True
    min_blen: float = 1e-6
    max_local_mult: float = 1.25
    consensus_prop: float = 0.8
    near_tip_mult: float = 0.5
    summary_rank_idx: int = 3
    use_deeper_rank: bool = True
    min_ref_taxa_at_rank: int = 1
    min_inferred_depth: int = 1
    min_confident_orfs: int = 10
    collapse_prok: bool = True
    min_bycatch_gfs: int = 5
    min_bycatch_prop: float = 0.025
    sample_min_bycatch_gfs: int = 5
    sample_min_bycatch_prop: float = 0.03


def all_leaf_taxonomy(
        diag_tree,
        taxon_name: str,
        delim: str = '_XX_') -> dict:

    clean_taxon = taxon_name.replace('_', ' ').strip()

    all_leaf_names = [node.name.partition(delim)[0] for node in diag_tree.leaves() if node.name] + [clean_taxon]

    return nt.get_ncbi_txmy(list(set(all_leaf_names)))


def calc_patristic_dist(
        query_node,
        leaf,
        distal_length: float,
        pendant_length: float) -> float:
    '''Calculate patristic distance from a query placement point to a target reference leaf.'''
    if leaf == query_node or leaf in query_node.descendants():
        return distal_length + pendant_length

    node_to_leaf = query_node.get_distance(leaf)
    return max(0.0, node_to_leaf - distal_length) + pendant_length


def nearest_taxon_patristic_dists(
        diag_tree,
        leaves,
        min_blen: float = 1e-6,
        delim: str = '_XX_') -> list:
    '''Compute one median nearest-distinct-taxon patristic distance per unique taxon.'''
    valid_leaves = list(set([leaf for leaf in leaves if leaf.name]))
    if len(valid_leaves) < 2:
        return []

    leaf_taxa = {leaf: leaf.name.partition(delim)[0] for leaf in valid_leaves}
    if len(set(leaf_taxa.values())) < 2:
        return []

    by_taxon = defaultdict(list)

    for leaf in valid_leaves:
        curr_node = leaf.up
        prev_child = leaf
        leaf_taxon = leaf_taxa[leaf]
        best_dist = float('inf')

        while curr_node is not None:
            for child in curr_node.children:
                if child is prev_child:
                    continue
                for child_leaf in child.leaves():
                    if child_leaf not in valid_leaves:
                        continue
                    if leaf_taxa[child_leaf] == leaf_taxon:
                        continue

                    curr_dist = float(diag_tree.get_distance(leaf, child_leaf))
                    if curr_dist < best_dist:
                        best_dist = curr_dist

            if best_dist < float('inf'):
                break

            prev_child = curr_node
            curr_node = curr_node.up

        if best_dist < float('inf') and best_dist > min_blen:
            by_taxon[leaf_taxon].append(best_dist)

    return [float(np.median(dists)) for dists in by_taxon.values() if dists]


def get_leaf_blen_thresh(
        diag_tree,
        min_blen: float = 1e-6,
        blen_ptile: float = 95.0,
        delim: str = '_XX_') -> tuple:
    '''Compute global median and upper-percentile nearest-distinct-taxon patristic distances.'''
    taxon_dists = nearest_taxon_patristic_dists(
        diag_tree,
        diag_tree.leaves(),
        min_blen,
        delim)

    if taxon_dists:
        mdn_blens = float(np.median(taxon_dists))
        perc_blens = float(np.percentile(taxon_dists, blen_ptile))
        return mdn_blens, perc_blens

    leaf_blens = [float(leaf.dist) for leaf in diag_tree.leaves() if leaf.dist is not None and leaf.dist > min_blen]

    if leaf_blens:
        return float(np.median(leaf_blens)), float(np.percentile(leaf_blens, blen_ptile))

    return None, None


def get_local_clade_thresh(
    diag_tree,
    curr_node,
    leaf_perc_blens: float,
    delim: str = '_XX_',
    cfg: BycatchConfig = BycatchConfig()) -> float:
    '''Compute a bounded local-clade patristic ceiling using unique taxa, falling back to leaf_perc_blens.'''
    max_blen_allowed = cfg.max_local_mult * leaf_perc_blens

    while curr_node is not None and not curr_node.is_root:
        clade_leaves = list(curr_node.leaves())
        unique_clade_taxa = len(set([node.name.partition(delim)[0] for node in clade_leaves if node.name]))

        if unique_clade_taxa > cfg.max_clade_tips:
            return leaf_perc_blens

        if unique_clade_taxa >= cfg.min_clade_tips:
            clade_taxa_dists = nearest_taxon_patristic_dists(
                diag_tree,
                clade_leaves,
                cfg.min_blen,
                delim)

            if len(clade_taxa_dists) >= cfg.min_clade_tips:
                perc_local_blens = float(np.percentile(clade_taxa_dists, cfg.blen_ptile))
                capped_local = min(perc_local_blens, max_blen_allowed)
                return max(capped_local, leaf_perc_blens)

        curr_node = curr_node.up

    return leaf_perc_blens


def get_clade_lwr(
    edge_lwrs,
    clade_node,
    edge_node_dict: dict) -> float:
    '''Sum likelihood weight ratios across all candidate placement edges falling inside clade_node.'''
    clade_nodes = set(clade_node.traverse())

    clade_lwrs = [lwr for edge_num, lwr in edge_lwrs if edge_node_dict.get(edge_num) in clade_nodes]

    return sum(clade_lwrs)


def parse_jplace_fields(jplace_data: dict, field_name: str):
    if field_name in jplace_data['fields']:
        return jplace_data['fields'].index(field_name)

    return None


def parse_jplace_file(jplace_file: str) -> tuple:
    '''Parse the reference tree with edge numbers ({N}) from a .jplace file and map edge_num -> ete4 node.'''
    with open(jplace_file, 'r') as fh:
        jplace_data = json.load(fh)

    fixed_tree = jplace_data['tree'].replace('{', '[&&NHX:edge_num=').replace('}', ']')
    diag_tree = Tree(fixed_tree)

    edge_node = {}
    for node in diag_tree.traverse():
        if 'edge_num' in node.props:
            edge_node[int(node.props['edge_num'])] = node

    return diag_tree, edge_node, jplace_data


def parse_edpl_file(edpl_file: str, leaf_mdn_blens: float) -> pd.DataFrame:
    '''Load gappa examine edpl output and compute leaf-median-normalized EDPL.'''
    df_edpl = pd.read_csv(edpl_file)

    df_edpl = df_edpl.drop(columns=['Sample', 'Multiplicity'], errors='ignore')

    df_edpl.rename(columns={'Pquery': 'Query_Sequence'}, inplace=True)

    if leaf_mdn_blens is not None and leaf_mdn_blens > 0:
        df_edpl['Rel_EDPL'] = df_edpl['EDPL'] / leaf_mdn_blens

    else:
        df_edpl['Rel_EDPL'] = np.nan

    return df_edpl


def best_jplace_placements(jplace_data) -> tuple:
    '''Extract the highest-LWR placement edge_num, distal_length, and pendant_length for every query.'''
    edge_idx = parse_jplace_fields(jplace_data, 'edge_num')
    lwr_idx = parse_jplace_fields(jplace_data, 'like_weight_ratio')
    distal_idx = parse_jplace_fields(jplace_data, 'distal_length')
    pendant_idx = parse_jplace_fields(jplace_data, 'pendant_length')

    query_edge_lwrs = {}
    records = []

    for entry in jplace_data.get('placements', []):
        p_list = entry.get('p')
        if not p_list:
            continue

        edge_lwrs = [(int(p[edge_idx]), float(p[lwr_idx])) for p in p_list]
        best_p = max(p_list, key=lambda x: x[lwr_idx])

        best_edge_num = int(best_p[edge_idx])
        best_lwr = float(best_p[lwr_idx])
        best_distal_len = float(best_p[distal_idx]) if distal_idx is not None else 0.0
        best_pendant_len = float(best_p[pendant_idx]) if pendant_idx is not None else 0.0

        names = entry.get('n') or [m[0] for m in entry.get('nm', [])]

        for query_seq in names:
            query_edge_lwrs[query_seq] = edge_lwrs
            records.append(
                {'Query_Sequence': query_seq,
                'Top_Edge_Num': best_edge_num,
                'Top_LWR': best_lwr,
                'Distal_Length': best_distal_len,
                'Pendant_Length': best_pendant_len})

    return pd.DataFrame(records), query_edge_lwrs


def get_nearest_sister(
        query_node,
        distal_length: float = 0.0,
        pendant_length: float = 0.0) -> tuple:
    '''Walk up from placed_node to find the closest named reference tip and its distance.'''
    best_leaf = 'Unknown'
    best_dist = float('inf')

    curr_node = query_node
    while curr_node is not None:
        for leaf in curr_node.leaves():
            if not leaf.name:
                continue

            pat_dist = calc_patristic_dist(query_node, leaf, distal_length, pendant_length)

            if pat_dist < best_dist:
                best_dist = pat_dist
                best_leaf = leaf.name

        if best_leaf != 'Unknown':
            return best_leaf, best_dist

        curr_node = curr_node.up

    return 'Unknown', 0.0


def summarize_sis_clade(
        query_node,
        best_leaf: str,
        best_dist: float = None,
        leaf_mdn_blens: float = None,
        top_lwr: float = 1.0,
        delim: str = '_XX_',
        cfg: BycatchConfig = BycatchConfig()) -> tuple:
    '''Walk up to gather at least min_sis_tips unique taxa, stopping early if tightly nested near a tip.'''
    curr_node = query_node
    clear_sis_tip = False

    if best_dist is not None and leaf_mdn_blens is not None:
        if leaf_mdn_blens > 0 and best_dist <= cfg.near_tip_mult * leaf_mdn_blens and top_lwr >= cfg.min_lwr:
            clear_sis_tip = True

    if not clear_sis_tip:
        while True:
            if curr_node.up is None or curr_node.up.is_root:
                break

            curr_unique_taxa = len(set(leaf.name.partition(delim)[0] for leaf in curr_node.leaves() if leaf.name))
            if curr_unique_taxa >= cfg.min_sis_tips:
                break

            parent_unique_taxa = len(set(leaf.name.partition(delim)[0] for leaf in curr_node.up.leaves() if leaf.name))

            if parent_unique_taxa > cfg.max_climb_tips and curr_unique_taxa >= 1:
                break

            curr_node = curr_node.up

    try:
        clade_leaves = sorted(set(leaf.name for leaf in curr_node.leaves() if leaf.name))
        unique_taxa_sorted = sorted(set(leaf.partition(delim)[0] for leaf in clade_leaves))

        if unique_taxa_sorted:
            clade_taxa = ';'.join(unique_taxa_sorted)
        else:
            clade_taxa = best_leaf.partition(delim)[0]

    except Exception:
        clade_taxa = best_leaf.partition(delim)[0]
        return curr_node, clade_taxa, best_leaf

    if len(clade_leaves) > cfg.max_sis_tips:

        num_remaining = f';(+{len(clade_leaves) - cfg.max_sis_tips}_more)'

        max_sis_info = ';'.join(clade_leaves[: cfg.max_sis_tips])

        return curr_node, clade_taxa, f'{max_sis_info}{num_remaining}'

    return curr_node, clade_taxa, ';'.join(clade_leaves)


def classify_placement_quality(
        best_ref_dist: float,
        pendant_len: float,
        final_blen_thresh: float,
        rel_edpl: float,
        top_lwr: float,
        clade_lwr: float,
        cfg: BycatchConfig = BycatchConfig()) -> str:
    '''Classify placement reliability and branch-length plausibility for single-gene queries.'''
    if pd.isna(rel_edpl) or rel_edpl > cfg.max_rel_edpl:
        return 'Uncertain'

    clade_support = (
        top_lwr >= cfg.min_lwr or
        clade_lwr >= cfg.min_clade_lwr or
        rel_edpl <= cfg.tight_clade_rel_edpl)

    if not clade_support:
        return 'Uncertain'

    if max(best_ref_dist, pendant_len) <= final_blen_thresh:
        return 'Confident'

    return 'Too divergent (possible LBA)'


def get_consensus_lineage(
        clade_lineages: list,
        consensus_prop: float = 0.8) -> tuple:
    '''Evaluate all 6 ranks independently, labeling any rank below consensus_prop as Non-monophyletic.'''

    rank_labels = ('Domain', 'Deep', 'Major', 'Minor', 'Shallow', 'Genus')

    if not clade_lineages:
        full_missing = ';'.join(['Non-monophyletic'] * 6)
        return full_missing, 'Unresolved', 0

    consensus_ranks = []

    for n in range(6):
        by_ranks = [i[n] for i in clade_lineages if n < len(i) and i[n]]

        if not by_ranks:
            consensus_ranks.append('Non-monophyletic')
            continue

        rank_counts = {}
        for i in by_ranks:
            rank_counts[i] = rank_counts.get(i, 0) + 1

        top_rank, top_count = max(rank_counts.items(), key=lambda x: x[1])
        top_rank_prop = float(top_count / len(by_ranks))

        if top_rank_prop >= consensus_prop:
            consensus_ranks.append(top_rank)

        else:
            consensus_ranks.append('Non-monophyletic')

    shallowest_rank = 0
    for label in consensus_ranks:
        if label == 'Non-monophyletic':
            break

        shallowest_rank += 1

    if shallowest_rank > 0:
        inferred_rank = rank_labels[shallowest_rank - 1]

    else:
        inferred_rank = 'Non-monophyletic'

    return ';'.join(consensus_ranks), inferred_rank, shallowest_rank


def infer_sister_txmy(
    taxon_name: str,
    clade_taxa: str,
    leaf_txmy_dict: dict,
    sister_taxon: str = None,
    best_dist: float = None,
    leaf_mdn_blens: float = None,
    cfg: BycatchConfig = BycatchConfig()) -> tuple:
    '''Resolve full 6-rank sister-clade taxonomy and shallowest confident rank.'''

    rank_labels = ('Domain', 'Deep', 'Major', 'Minor', 'Shallow', 'Genus')

    unique_taxa = [t for t in str(clade_taxa).split(';') if t]

    if (sister_taxon
        and sister_taxon in leaf_txmy_dict
        and best_dist is not None
        and leaf_mdn_blens
        and best_dist <= cfg.near_tip_mult * leaf_mdn_blens
        and len(unique_taxa) <= 1):

        leaf_txmy = leaf_txmy_dict[sister_taxon].split(';')

        full_ranks = [i if i else 'Non-monophyletic' for i in leaf_txmy]

        shallowest_depth = 0

        for i, j in enumerate(full_ranks):
            if j == 'Non-monophyletic':
                break

            shallowest_depth = i + 1

        if shallowest_depth > 0:
            inferred_rank = rank_labels[shallowest_depth - 1]

        else:
            inferred_rank = 'Non-monophyletic'

        consensus_lineage = ';'.join(full_ranks)

    else:
        clade_lineages = [leaf_txmy_dict[ref_taxon].split(';') for ref_taxon in unique_taxa if ref_taxon in leaf_txmy_dict]

        consensus_lineage, inferred_rank, shallowest_depth = get_consensus_lineage(
            clade_lineages,
            cfg.consensus_prop)

    return consensus_lineage, inferred_rank, shallowest_depth


def format_mixed_clades(clades, max_clades: int = 5) -> str:
    '''Format sorted unique clades at the first non-monophyletic rank, capping at max_clades with (+N_more).'''
    cleaned = sorted({c.strip() for c in clades if c and c.strip() not in ('None', 'Unknown', 'Unmapped', 'Non-monophyletic')})

    if not cleaned:
        return 'None'

    if len(cleaned) <= max_clades:
        return ';'.join(cleaned)

    shown_clades = ';'.join(cleaned[:max_clades])
    remaining_clades = len(cleaned) - max_clades

    return f'{shown_clades};(+{remaining_clades}_more)'


def get_seq_mixed_clades(
        clade_taxa: str,
        sister_taxon: str,
        leaf_txmy_dict: dict,
        inf_depth: int,
        max_clades: int = 5) -> str:
    '''Extract unique clades at the first non-monophyletic rank index (inf_depth), capped at max_clades.'''
    if inf_depth >= 6:
        return 'None'

    tips = [t.strip() for t in str(clade_taxa).split(';') if t.strip() and t.strip() not in ('Unknown', 'Unmapped')]

    if not tips and sister_taxon and sister_taxon not in ['Unknown', 'Unmapped']:
        tips = [sister_taxon]

    clade_set = set()

    for tip in tips:
        txmy_str = leaf_txmy_dict.get(tip, '')

        if not txmy_str:
            continue

        ranks = txmy_str.split(';')

        if len(ranks) > inf_depth and check_lineage_rank(ranks[inf_depth]):
            clade_set.add(ranks[inf_depth].strip())

    return format_mixed_clades(clade_set, max_clades)


def resolve_consensus_sister_taxon(
        sister_taxon: str,
        clade_taxa: str,
        consensus_lineage: str,
        inf_depth: int,
        leaf_txmy_dict: dict) -> str:
    '''If Sister_Taxon is an outvoted contaminant tip whose lineage conflicts with the resolved
    consensus clade (up to inf_depth), return a consensus-matching taxon from Sister_Clade_Taxa.'''
    if inf_depth <= 0 or sister_taxon not in leaf_txmy_dict:
        return sister_taxon

    cons_prefix = [r.strip().lower() for r in consensus_lineage.split(';')[:inf_depth]]
    sis_ranks = [r.strip().lower() for r in leaf_txmy_dict[sister_taxon].split(';')[:inf_depth]]

    if sis_ranks == cons_prefix:
        return sister_taxon

    for candidate in str(clade_taxa).split(';'):
        cand = candidate.strip()
        if cand in leaf_txmy_dict:
            cand_ranks = [r.strip().lower() for r in leaf_txmy_dict[cand].split(';')[:inf_depth]]
            if cand_ranks == cons_prefix:
                return cand

    return sister_taxon


def assign_sister_taxonomy(
        phylo_abc_df: pd.DataFrame,
        leaf_txmy_dict: dict,
        taxon_name: str,
        leaf_mdn_blens: float = None,
        cfg: BycatchConfig = BycatchConfig()) -> pd.DataFrame:
    '''Decoupled post-placement taxonomy mapper assigning 6-rank consensus lineages.'''

    txmy_cols = {
        'Sister_Taxon': [],
        'Sister_Clade_Txmy': [],
        'Sister_Mixed_Clades': [],
        'Inferred_Rank': [],
        'Inferred_Rank_Depth': []}

    for row in phylo_abc_df.itertuples(index=False):
        sister_taxon = getattr(row, 'Sister_Taxon', 'Unknown')
        best_dist = getattr(row, 'Sister_Dist', float('nan'))
        clade_taxa = getattr(row, 'Sister_Clade_Taxa', 'Unknown')

        if sister_taxon in ['Unknown', 'Unmapped'] or pd.isna(best_dist):
            txmy_cols['Sister_Taxon'].append(sister_taxon)
            txmy_cols['Sister_Clade_Txmy'].append(';'.join(['Non-monophyletic'] * 6))
            txmy_cols['Sister_Mixed_Clades'].append('None')
            txmy_cols['Inferred_Rank'].append('Unmapped')
            txmy_cols['Inferred_Rank_Depth'].append(0)
            continue

        txmy_str, inf_rank, inf_depth = infer_sister_txmy(
            taxon_name,
            clade_taxa,
            leaf_txmy_dict,
            sister_taxon,
            float(best_dist),
            leaf_mdn_blens,
            cfg)

        clean_sis_taxon = resolve_consensus_sister_taxon(
            sister_taxon,
            clade_taxa,
            txmy_str,
            inf_depth,
            leaf_txmy_dict)

        const_clades_str = get_seq_mixed_clades(
            clade_taxa,
            clean_sis_taxon,
            leaf_txmy_dict,
            inf_depth,
            max_clades=5)

        txmy_cols['Sister_Taxon'].append(clean_sis_taxon)
        txmy_cols['Sister_Clade_Txmy'].append(txmy_str)
        txmy_cols['Sister_Mixed_Clades'].append(const_clades_str)
        txmy_cols['Inferred_Rank'].append(inf_rank)
        txmy_cols['Inferred_Rank_Depth'].append(inf_depth)

    return phylo_abc_df.assign(**txmy_cols)


def inferring_sister_clades(
    diag_tree,
    edge_node_dict: dict,
    query_edge_lwrs: dict,
    query_abc_df: pd.DataFrame,
    leaf_perc_blens: float,
    leaf_mdn_blens: float = None,
    delim: str = '_XX_',
    cfg: BycatchConfig = BycatchConfig()) -> pd.DataFrame:

    '''Evaluate tree placement topology, patristic thresholds, and placement quality for each query.'''

    sister_summary = {
        'Clade_LWR': [],
        'Sister_Dist': [],
        'Blen_Thresh': [],
        'Sister_Taxon': [],
        'Sister_Clade_Taxa': [],
        'Sister_Seq': [],
        'Sister_Clade_Seqs': [],
        'Placement_Quality': []}

    for row in query_abc_df.itertuples(index=False):
        query_node = edge_node_dict.get(row.Top_Edge_Num)

        if query_node is None:
            sister_summary['Clade_LWR'].append(0.0)
            sister_summary['Sister_Dist'].append(float('nan'))
            sister_summary['Blen_Thresh'].append(leaf_perc_blens)
            sister_summary['Sister_Taxon'].append('Unmapped')
            sister_summary['Sister_Clade_Taxa'].append('Unmapped')
            sister_summary['Sister_Seq'].append('Unmapped')
            sister_summary['Sister_Clade_Seqs'].append('Unmapped')
            sister_summary['Placement_Quality'].append('Uncertain')
            continue

        edge_lwrs = query_edge_lwrs.get(row.Query_Sequence, [(row.Top_Edge_Num, row.Top_LWR)])

        best_leaf, best_dist = get_nearest_sister(
            query_node,
            row.Distal_Length,
            row.Pendant_Length)

        clade_node, clade_taxa, clade_seqs = summarize_sis_clade(
            query_node,
            best_leaf,
            best_dist,
            leaf_mdn_blens,
            row.Top_LWR,
            delim,
            cfg)


        clade_lwr = get_clade_lwr(
            edge_lwrs,
            clade_node,
            edge_node_dict)

        if cfg.local_clade_blens:
            final_blen_thresh = get_local_clade_thresh(
                diag_tree,
                query_node,
                leaf_perc_blens,
                delim,
                cfg)

        else:
            final_blen_thresh = leaf_perc_blens

        query_status = classify_placement_quality(
            best_dist,
            row.Pendant_Length,
            final_blen_thresh,
            row.Rel_EDPL,
            row.Top_LWR,
            clade_lwr,
            cfg)

        sister_summary['Clade_LWR'].append(clade_lwr)
        sister_summary['Sister_Dist'].append(best_dist)
        sister_summary['Blen_Thresh'].append(final_blen_thresh)
        sister_summary['Sister_Taxon'].append(best_leaf.partition(delim)[0])
        sister_summary['Sister_Clade_Taxa'].append(clade_taxa)
        sister_summary['Sister_Seq'].append(best_leaf)
        sister_summary['Sister_Clade_Seqs'].append(clade_seqs)
        sister_summary['Placement_Quality'].append(query_status)

    return query_abc_df.assign(**sister_summary)


def verify_gene_tree_bycatch(
        jplace_file: str,
        edpl_file: str,
        taxon_name: str,
        delim: str = '_XX_',
        cfg: BycatchConfig = BycatchConfig(),
        **overrides) -> pd.DataFrame:
    '''Run full phylogenetic placement verification and 6-rank sister-clade taxonomy assignment.'''
    if overrides:
        cfg = replace(cfg, **overrides)

    diag_tree, edge_node_dict, jplace_data = parse_jplace_file(jplace_file)

    leaf_mdn_blens, leaf_perc_blens = get_leaf_blen_thresh(
        diag_tree,
        cfg.min_blen,
        cfg.blen_ptile,
        delim)

    edpl_df = parse_edpl_file(edpl_file, leaf_mdn_blens)

    jplace_df, query_edge_lwrs = best_jplace_placements(jplace_data)

    if jplace_df.empty or edpl_df.empty:
        print('Error: Check your Jplace and EDPL files')
        sys.exit(1)

    leaf_txmy_dict = all_leaf_taxonomy(diag_tree, taxon_name, delim)

    query_abc_df = pd.merge(edpl_df, jplace_df, on = 'Query_Sequence', how = 'inner')

    phylo_abc_df = inferring_sister_clades(
        diag_tree,
        edge_node_dict,
        query_edge_lwrs,
        query_abc_df,
        leaf_perc_blens,
        leaf_mdn_blens,
        delim,
        cfg)

    phylo_abc_df = assign_sister_taxonomy(
        phylo_abc_df,
        leaf_txmy_dict,
        taxon_name,
        leaf_mdn_blens,
        cfg)

    phylo_abc_df.insert(loc = 1, column = 'Gene_Family', value = phylo_abc_df.Query_Sequence.apply(lambda x: x.rpartition(delim)[-1]))

    return phylo_abc_df


def check_lineage_rank(rank: str) -> bool:
    cleaned = rank.strip().lower() if rank else ''
    if not cleaned or 'unclassified' in cleaned or 'incertae_sedis' in cleaned or cleaned == 'non-monophyletic':
        return False
    return True


def build_txmy_dict(phylo_abc_df: pd.DataFrame) -> dict:
    '''Fetch 6-rank NCBI lineages for all unique reference taxa in Sister_Clade_Taxa and Sister_Taxon.'''
    ref_taxa = set()

    if 'Sister_Clade_Taxa' in phylo_abc_df.columns:
        for val in phylo_abc_df['Sister_Clade_Taxa'].dropna():
            for ref_taxon in str(val).split(';'):
                cleaned = ref_taxon
                if cleaned and cleaned not in ('Unknown', 'Unmapped'):
                    ref_taxa.add(cleaned)

    if 'Sister_Taxon' in phylo_abc_df.columns:
        for val in phylo_abc_df['Sister_Taxon'].dropna():
            cleaned = str(val)
            if cleaned and cleaned not in ('Unknown', 'Unmapped'):
                ref_taxa.add(cleaned)

    if not ref_taxa:
        return {}

    return nt.get_ncbi_txmy(sorted(ref_taxa))


def collect_ref_lineages(
        phylo_abc_df: pd.DataFrame,
        taxon_name: str,
        txmy_dict: dict = None) -> list:
    '''Collect unique 6-rank reference lineages observed in Sister_Clade_Taxa and Sister_Taxon, excluding query.'''

    query_norm = taxon_name.replace('_', ' ').strip().lower()

    if txmy_dict is None:
        txmy_dict = build_txmy_dict(phylo_abc_df)

    return [
        str(txmy).split(';')
        for taxon, txmy in txmy_dict.items()
        if txmy and taxon.replace('_', ' ').strip().lower() != query_norm]


def refine_opisthokonta(
        major_clade: str,
        sister_taxa_str: str,
        sister_taxon: str,
        txmy_dict: dict) -> str:
    '''Refine Holozoa -> Metazoa or Holomycota -> Fungi when consolidating to kingdom level
    and all resolved sister tips belong exclusively to Metazoa or Fungi.'''

    non_metazoan_holozoa = frozenset({
        'choanoflagellata', 'filasterea', 'ichthyosporea', 'pluriformea'})

    non_fungal_holomycota = frozenset({
        'rotosphaerida', 'nuclearia', 'fonticula', 'cristidiscoidea'})

    if not txmy_dict or major_clade not in ('Holozoa', 'Holomycota'):
        return major_clade

    tips = [t.strip() for t in str(sister_taxa_str).split(';') if t.strip() and t.strip() not in ('Unknown', 'Unmapped')]

    if not tips and sister_taxon and sister_taxon not in ('Unknown', 'Unmapped'):
        tips = [sister_taxon]

    tip_lineages = [txmy_dict[tip].split(';') for tip in tips if tip in txmy_dict and txmy_dict[tip]]
    if not tip_lineages:
        return major_clade

    if major_clade == 'Holozoa':
        for lineage in tip_lineages:
            if len(lineage) < 4:
                return major_clade

            if lineage[2] != 'Holozoa':
                return major_clade

            minor_clade = lineage[3].strip().lower()

            if not check_lineage_rank(lineage[3]) or minor_clade in non_metazoan_holozoa:
                return major_clade

        return 'Metazoa'

    if major_clade == 'Holomycota':
        for lineage in tip_lineages:
            if len(lineage) < 4:
                return major_clade

            if lineage[2] != 'Holomycota':
                return major_clade

            minor_clade = lineage[3].strip().lower()

            if not check_lineage_rank(lineage[3]) or minor_clade in non_fungal_holomycota:
                return major_clade

        return 'Fungi'

    return major_clade


def get_deeper_rank(
        lineage_ranks: list,
        base_idx: int,
        ref_lineages: list,
        min_ref_taxa: int = 1) -> tuple:
    '''Step from base_idx toward deeper ancestor ranks (closer to Domain) until at least min_ref_taxa reference taxa match.'''

    if not ref_lineages or min_ref_taxa <= 0:
        return base_idx, False

    for idx in range(min(base_idx, len(lineage_ranks) - 1), -1, -1):
        rank_prefix = [rank.strip().lower() for rank in lineage_ranks[:idx + 1]]
        if not all(check_lineage_rank(rank) for rank in rank_prefix):
            continue

        n_occ = sum(1 for ref in ref_lineages if len(ref) > idx and
            [rank.strip().lower() for rank in ref[:idx + 1]] == rank_prefix)

        if n_occ >= min_ref_taxa:
            return idx, (idx < base_idx)

    return 0, (0 < base_idx)


def check_target_lineage(
    lineage_ranks: list,
    cfg: BycatchConfig,
    ref_lineages: list = None) -> tuple:
    '''Resolve host expected taxon, rank index, Domain-only flag, and deeper-rank flag.'''

    default_clade_ranks = {
        'Amoebozoa': 2, 'Ancyromonadida': 2, 'Apusozoa': 2, 'Breviatea': 2,
        'Centrohelida': 2, 'Choanoflagellata': 3, 'CRuMs': 2, 'Filasterea': 3,
        'Glaucophyta': 2, 'Hemimastigophora': 2, 'Holomycota': 2, 'Holozoa': 2,
        'Ichthyosporea': 3, 'Malawimonadida': 2, 'Metamonada': 2, 'Picozoa': 2,
        'Pluriformea': 3, 'Provora': 2, 'Rhodelphidia': 2, 'Rozellomycota': 2,
        'Telonemia': 2}


    domain = lineage_ranks[0]

    shallower_level = any(check_lineage_rank(lineage_ranks[i]) for i in range(1, 6))

    if not shallower_level:
        return domain, 0, True, False

    target_idx = cfg.summary_rank_idx

    for k, v in default_clade_ranks.items():
        if k in lineage_ranks:
            target_idx = lineage_ranks.index(k)
            break

    base_idx = 0
    for n in range(target_idx, -1, -1):
        if check_lineage_rank(lineage_ranks[n]):
            base_idx = n
            break

    used_deeper_rank = False
    if cfg.use_deeper_rank and ref_lineages:
        base_idx, used_deeper_rank = get_deeper_rank(
            lineage_ranks,
            base_idx,
            ref_lineages,
            cfg.min_ref_taxa_at_rank)

    for n in range(base_idx, -1, -1):
        if check_lineage_rank(lineage_ranks[n]):
            return lineage_ranks[n], n, (n == 0), used_deeper_rank

    return domain, 0, True, used_deeper_rank


def infer_taxon_bins(
        domain_clade,
        ranks: list,
        rank_idx: int,
        collapse_prok: bool,
        sister_taxa_str: str = '',
        sister_taxon: str = '',
        txmy_dict: dict = None,
        eval_level: str = '') -> str:
    '''Extract taxon bin at rank_idx, collapsing Bacteria/Archaea to Domain when requested
    and resolving Metazoa / Fungi when consolidating or falling back from Minor (rank_idx=3).'''

    if collapse_prok and domain_clade in ('Archaea', 'Bacteria'):
        return domain_clade

    # Only refine Holozoa -> Metazoa or Holomycota -> Fungi when evaluating at Major (rank_idx == 2)
    # or when Minor (rank_idx == 3) is Unclassified / missing and falls back to Major (idx == 2)
    if (eval_level == 'Clade_Aware'
            and rank_idx in (2, 3)
            and len(ranks) > 2
            and ranks[2].strip() in ('Holozoa', 'Holomycota')):
        refined = refine_opisthokonta(
            ranks[2].strip(),
            sister_taxa_str,
            sister_taxon,
            txmy_dict)
        if refined != ranks[2].strip() or rank_idx == 2:
            return refined



    if check_lineage_rank(ranks[rank_idx]):
        return ranks[rank_idx].strip()

    for idx in range(rank_idx - 1, -1, -1):
        if check_lineage_rank(ranks[idx]):
            txmy_bin = ranks[idx].strip()
            if rank_idx == 3 and idx == 2 and txmy_bin in ('Holozoa', 'Holomycota'):
                txmy_bin = refine_opisthokonta(
                    txmy_bin,
                    sister_taxa_str,
                    sister_taxon,
                    txmy_dict)

            return txmy_bin

    return "Unresolved"


def classify_query_orf(
    ranks: list,
    place_qual: str,
    inferred_depth: int,
    expected_taxon: str,
    rank_idx: int,
    is_eukaryotic: bool,
    domain_only_host: bool,
    cfg: BycatchConfig,
    query_ancestors: set = frozenset(),
    sister_taxa_str: str = '',
    sister_taxon: str = '',
    txmy_dict: dict = None,
    eval_level: str = '') -> tuple:
    '''Return (origin, domain_group, taxon_bin) for one ORF at a given evaluation level.'''

    domain_clade = ranks[0]

    taxon_bin = infer_taxon_bins(
        domain_clade,
        ranks,
        rank_idx,
        cfg.collapse_prok,
        sister_taxa_str,
        sister_taxon,
        txmy_dict,
        eval_level)

    if place_qual == 'Too divergent (possible LBA)':
        return 'QC_LBA', domain_clade, taxon_bin

    if place_qual != 'Confident':
        return 'QC_Uncertain', domain_clade, taxon_bin

    if inferred_depth < cfg.min_inferred_depth or taxon_bin == 'Unresolved':
        return 'QC_Unresolved', domain_clade, taxon_bin

    # Inter-domain placements are always bycatch
    if is_eukaryotic and domain_clade in ('Archaea', 'Bacteria'):
        return 'Bycatch', domain_clade, taxon_bin

    if not is_eukaryotic and domain_clade == 'Eukaryota':
        return 'Bycatch', domain_clade, taxon_bin

    if taxon_bin == 'Non-monophyletic' or domain_clade == 'Non-monophyletic':
        return 'QC_Non_Monophyletic', domain_clade, taxon_bin

    # Unknown query classified only to Domain: retain same-domain ORFs as Expected at Domain/Clade_Aware,
    # and mark as Unclassified_Query at shallower ranks (Deep..Genus) so endogenous genes aren't called Bycatch
    if domain_only_host:
        if rank_idx == 0:
            return 'Expected', domain_clade, taxon_bin

        return 'Unclassified_Query', domain_clade, taxon_bin

    if not check_lineage_rank(expected_taxon):
        return 'Unclassified_Query', domain_clade, taxon_bin

    if taxon_bin.lower() == expected_taxon.lower():
        return 'Expected', domain_clade, taxon_bin

    if taxon_bin.lower() in query_ancestors:
        return 'QC_Unresolved', domain_clade, taxon_bin

    # If the target rank itself was Non-monophyletic and required stepping back to a deeper ancestor,
    # exclude it from Bycatch so uninformative/LBA-prone deep placements do not mislead the GLMM
    if eval_level != 'Domain' and ranks[rank_idx].strip() == 'Non-monophyletic':
        return 'QC_Non_Monophyletic', domain_clade, taxon_bin

    return 'Bycatch', domain_clade, taxon_bin


def get_summary_info(phylo_abc_df: pd.DataFrame):
    summary_info = []
    for row in phylo_abc_df.itertuples(index = False):
        lineage_smry = row.Sister_Clade_Txmy.split(';')

        place_qual = row.Placement_Quality

        gf = row.Gene_Family

        cons_lng_depth = row.Inferred_Rank_Depth

        sis_taxa = getattr(row, 'Sister_Clade_Taxa', '')
        sis_taxon = getattr(row, 'Sister_Taxon', '')

        summary_info.append((lineage_smry, place_qual, cons_lng_depth, gf, sis_taxa, sis_taxon))

    return summary_info



def resolve_eval_rank_target(
        query_lineage_ranks: list,
        target_idx: int,
        domain_only_query: bool) -> tuple:
    '''Resolve target rank index and expected taxon for a per-rank evaluation level,
    backing off to the nearest populated ancestor rank when an intermediate rank is Unclassified.'''

    if check_lineage_rank(query_lineage_ranks[target_idx]):
        return target_idx, query_lineage_ranks[target_idx]

    if domain_only_query:
        return target_idx, 'Unclassified'

    for idx in range(target_idx - 1, 0, -1):
        if check_lineage_rank(query_lineage_ranks[idx]):
            return idx, query_lineage_ranks[idx]

    return target_idx, 'Unclassified'


def get_query_eval_levels(
        phylo_abc_df: pd.DataFrame,
        taxon_name: str,
        rank_labels: tuple,
        cfg: BycatchConfig,
        txmy_dict: dict = None) -> tuple:
    '''Resolve query 6-rank lineage, domain status, deeper-rank step, and evaluation levels.'''

    query_lineage_ranks = list(nt.get_ncbi_txmy([taxon_name]).values())[0].split(';')

    # get genus directly from binomial name if NCBI taxonomy slot 5 is "Unclassified"
    if len(query_lineage_ranks) >= 6 and not check_lineage_rank(query_lineage_ranks[5]):
        prepped_name = [t for t in taxon_name.replace("_", " ").split() if t.lower() not in ("candidatus", "ca.")]
        genus_part = prepped_name[0]
        if genus_part and genus_part[0].isupper():
            query_lineage_ranks[5] = genus_part

    if query_lineage_ranks[0] == 'Eukaryota':
        is_eukaryotic = True

    else:
        is_eukaryotic = False

    ref_lineages = collect_ref_lineages(phylo_abc_df, taxon_name, txmy_dict) if cfg.use_deeper_rank else []

    (primary_expected,
    primary_idx,
    domain_only_query,
    used_deeper_rank) = check_target_lineage(
        query_lineage_ranks,
        cfg,
        ref_lineages)

    if is_eukaryotic:
        eval_levels = [('Clade_Aware', True, primary_idx, primary_expected)]

        for i, j in enumerate(rank_labels):
            resolved_idx, resolved_expected = resolve_eval_rank_target(
                query_lineage_ranks,
                i,
                domain_only_query)

            eval_levels.append((j, False, resolved_idx, resolved_expected))

    else:
        eval_levels = [
            ('Clade_Aware', True, 0, query_lineage_ranks[0]),
            ('Domain', False, 0, query_lineage_ranks[0])]

    return query_lineage_ranks, is_eukaryotic, domain_only_query, used_deeper_rank, eval_levels


def tally_level_bins(
        parsed_rows: list,
        query_lineage_ranks: list,
        expected_taxon: str,
        rank_idx: int,
        eval_level: str,
        is_eukaryotic: bool,
        domain_only_query: bool,
        cfg: BycatchConfig,
        txmy_dict: dict = None) -> tuple:
    '''Tally ORF counts and unique gene families per bin at one evaluation level.'''

    orf_bycatch_dict = defaultdict(int)
    gf_bycatch_dict = defaultdict(set)

    seq_bins = []

    query_ancestors = {rank.lower() for rank in query_lineage_ranks[:rank_idx] if check_lineage_rank(rank)}

    for ranks, qual, depth, gf, sis_taxa, sis_taxon in parsed_rows:
        eval_label, dom_clade, taxon_bin = classify_query_orf(
            ranks,
            qual,
            depth,
            expected_taxon,
            rank_idx,
            is_eukaryotic,
            domain_only_query,
            cfg,
            query_ancestors,
            sis_taxa,
            sis_taxon,
            txmy_dict,
            eval_level)

        key = (eval_label, dom_clade, taxon_bin)

        seq_bins.append(key)

        orf_bycatch_dict[key] += 1

        gf_bycatch_dict[key].add(gf)

    # Ensure an Expected (or Unclassified_Host) anchor row always exists so clean runs are preserved
    if domain_only_query and rank_idx > 0:
        anchor_origin = 'Unclassified_Query'

    else:
        anchor_origin = 'Expected'

    if is_eukaryotic:
        anchor_domain = 'Eukaryota'

    else:
        anchor_domain = 'Prokaryota'

    if check_lineage_rank(expected_taxon):
        anchor_bin = expected_taxon

    else:
        anchor_bin = anchor_domain

    if not any(k[0] in ('Expected', 'Unclassified_Query') for k in orf_bycatch_dict):
        orf_bycatch_dict[(anchor_origin, anchor_domain, anchor_bin)] = 0

    # Remove the non-domain level prok rows, when collapsing the prokaryotes
    # at the domain level. This will make the proportions more accurate when
    # inferring at shallower taxonomic levels
    is_euk_only_level = (cfg.collapse_prok and is_eukaryotic and eval_level != 'Domain')

    eval_items = []
    for (eval_label, domain_clade, taxon_bin), orf_count in orf_bycatch_dict.items():
        if not (is_euk_only_level and domain_clade in ('Archaea', 'Bacteria')):
            eval_items.append(((eval_label, domain_clade, taxon_bin), orf_count))

    return eval_items, gf_bycatch_dict, seq_bins


def classify_level_bins(
        eval_items: list,
        gf_bycatch_dict: dict,
        cfg: BycatchConfig) -> tuple:
    '''Apply per-bin QC filtering, sample-level bycatch tiering, and display sorting.'''

    confident_total = sum(count for (eval_label, _, _), count in eval_items if eval_label in ('Expected', 'Unclassified_Query', 'Bycatch'))

    emitted_rows = []
    confirmed_bycatch_orfs = 0
    confirmed_bycatch_gfs = set()

    for (eval_label, domain_clade, taxon_bin), orf_count in eval_items:
        unique_gfs = gf_bycatch_dict[(eval_label, domain_clade, taxon_bin)]
        gf_count = len(unique_gfs)
        raw_prop = (orf_count / confident_total) if confident_total > 0 else 0.0

        if eval_label == 'Bycatch':
            if taxon_bin == 'Non-monophyletic' or domain_clade == 'Non-monophyletic':
                final_eval = 'QC_Non_Monophyletic'

            elif gf_count < cfg.min_bycatch_gfs:
                final_eval = 'QC_Low_Gene_Support'

            elif raw_prop < cfg.min_bycatch_prop:
                final_eval = 'QC_Trace_Abundance'

            else:
                final_eval = 'Bycatch'
                confirmed_bycatch_orfs += orf_count
                confirmed_bycatch_gfs.update(unique_gfs)

        else:
            final_eval = eval_label

        emitted_rows.append((final_eval, domain_clade, taxon_bin, orf_count, gf_count))

    # Adjusted confident denominator excluding filtered low-support/trace bins
    adj_confident_total = sum(count for final_eval, _, _, count, _ in emitted_rows if final_eval in ('Expected', 'Unclassified_Query', 'Bycatch'))

    level_bycatch_gfs_count = len(confirmed_bycatch_gfs)

    if adj_confident_total > 0:
        level_bycatch_prop = confirmed_bycatch_orfs / adj_confident_total

    else:
        level_bycatch_prop = 0.0

    demote_label = None

    if adj_confident_total < cfg.min_confident_orfs:
        level_has_bycatch = False
        conf_tier = 'Low_Coverage'
        demote_label = 'QC_Low_Coverage'

    elif confirmed_bycatch_orfs == 0:
        level_has_bycatch = False
        conf_tier = 'None'

    elif (level_bycatch_gfs_count >= cfg.sample_min_bycatch_gfs
        and level_bycatch_prop >= cfg.sample_min_bycatch_prop):

        level_has_bycatch = True
        conf_tier = 'Confirmed'

    else:
        level_has_bycatch = False
        conf_tier = 'Trace'
        demote_label = 'QC_Sample_Trace'

    if demote_label is not None:
        updated_rows = []
        for eval_label, domain, taxon_bin, orf_count, gf_count in emitted_rows:
            if eval_label == 'Bycatch':
                eval_label = demote_label

            updated_rows.append((eval_label, domain, taxon_bin, orf_count, gf_count))

        emitted_rows = updated_rows

    adj_confident_total = sum(count for final_eval, _, _, count, _ in emitted_rows if final_eval in ('Expected', 'Unclassified_Query', 'Bycatch'))

    col_order = {
        'Expected': 0,
        'Unclassified_Query': 1,
        'Bycatch': 2,
        'QC_Sample_Trace': 3,
        'QC_Low_Coverage': 4,
        'QC_Non_Monophyletic': 5,
        'QC_Low_Gene_Support': 6,
        'QC_Trace_Abundance': 7,
        'QC_LBA': 8,
        'QC_Uncertain': 9,
        'QC_Unresolved': 10}

    emitted_rows.sort(key=lambda x: (col_order.get(x[0], 11), -x[3], x[2]))

    return emitted_rows, adj_confident_total, confirmed_bycatch_orfs, level_bycatch_gfs_count, level_has_bycatch, conf_tier


def format_level_records(
        taxon_name: str,
        eval_level: str,
        resolved_rank: str,
        is_primary: bool,
        used_deeper_rank: bool,
        emitted_rows: list,
        adj_confident_total: int,
        confirmed_bycatch_orfs: int,
        level_bycatch_gfs_count: int,
        level_has_bycatch: bool,
        conf_tier: str) -> list:
    '''Format sorted level rows into long-table record dicts with Prop_of_Confident.'''

    level_records = []

    for final_eval, domain_clade, taxon_bin, orf_count, gf_count in emitted_rows:
        is_conf_bin = final_eval in ('Expected', 'Unclassified_Query', 'Bycatch')

        if is_conf_bin and adj_confident_total > 0:
            prop_conf = round(orf_count / adj_confident_total, 5)

        else:
            prop_conf = np.nan

        level_records.append(
            {'Query_Taxon': taxon_name,
            'Eval_Rank': eval_level,
            'Resolved_Rank': resolved_rank,
            'Primary_Clade_Inference_Level': is_primary,
            'Used_Deeper_Rank': (used_deeper_rank if is_primary else False),
            'Bycatch_Eval': final_eval,
            'Domain': domain_clade,
            'Assigned_Clade': taxon_bin,
            'ORF_Count': orf_count,
            'Gene_Family_Count': gf_count,
            'Prop_of_Confident': prop_conf,
            'Rank_Bycatch_ORFs': confirmed_bycatch_orfs,
            'Rank_Bycatch_GFs': level_bycatch_gfs_count,
            'Rank_Has_Bycatch': level_has_bycatch,
            'Inference_Confidence_Tier': conf_tier})

    return level_records


def annotate_per_query_bycatch(
        phylo_abc_df: pd.DataFrame,
        parsed_rows: list,
        rank_seq_evals: dict,
        is_eukaryotic: bool,
        cfg: BycatchConfig,
        txmy_dict: dict = None) -> pd.DataFrame:
    '''Append Bycatch_Eval, Confirmed_Bycatch, and per-rank Bycatch_Clade_<Rank> columns to phylo_abc_df,
    keeping Bycatch_Clade_Minor aligned with Metazoa / Fungi fallback resolution.'''

    rank_labels = ("Domain", "Deep", "Major", "Minor", "Shallow", "Genus")
    num_rows = len(phylo_abc_df)

    seq_bycatch_eval = ["Unresolved"] * num_rows
    passed_bycatch_thresh = [False] * num_rows
    rank_clade_cols = {f"Bycatch_Clade_{rank}": ["None"] * num_rows for rank in rank_labels}

    ca_seq_bins, ca_bin_eval = rank_seq_evals.get("Clade_Aware", ([], {}))
    dom_seq_bins, dom_bin_eval = rank_seq_evals.get("Domain", ([], {}))

    for i in range(num_rows):
        ranks = parsed_rows[i][0]
        raw_dom = ranks[0].strip() if len(ranks) > 0 and ranks[0] else ""

        ca_final = "Unresolved"
        if i < len(ca_seq_bins):
            ca_key = ca_seq_bins[i]
            ca_final = ca_bin_eval.get(ca_key, ca_key[0])

        ca_cleared = (ca_final == "Bycatch")

        dom_prok_cleared = False
        if cfg.collapse_prok and is_eukaryotic and raw_dom in ("Archaea", "Bacteria") and i < len(dom_seq_bins):
            dom_key = dom_seq_bins[i]
            dom_final = dom_bin_eval.get(dom_key, dom_key[0])
            dom_prok_cleared = (dom_final == "Bycatch")
            ca_final = dom_final

        seq_bycatch_eval[i] = ca_final
        passed_bycatch_thresh[i] = bool(ca_cleared or dom_prok_cleared)

        for rank_idx, rank_name in enumerate(rank_labels):
            col_name = f"Bycatch_Clade_{rank_name}"
            rank_val = ranks[rank_idx].strip() if rank_idx < len(ranks) and ranks[rank_idx] else ""

            if rank_name not in rank_seq_evals:
                if dom_prok_cleared:
                    if rank_val == "Non-monophyletic":
                        rank_clade_cols[col_name][i] = "Non-monophyletic"

                    elif check_lineage_rank(rank_val):
                        rank_clade_cols[col_name][i] = rank_val

                    else:
                        rank_clade_cols[col_name][i] = raw_dom if raw_dom else "None"

                continue

            seq_bins, bin_to_final = rank_seq_evals[rank_name]
            if i >= len(seq_bins):
                continue

            orig_eval, dom_clade, taxon_bin = seq_bins[i]
            final_eval = bin_to_final.get((orig_eval, dom_clade, taxon_bin), orig_eval)

            prok_at_subrank = (
                cfg.collapse_prok
                and is_eukaryotic
                and rank_name != "Domain"
                and dom_clade in ("Archaea", "Bacteria"))

            rank_bycatch = (final_eval == "Bycatch") or (prok_at_subrank and dom_prok_cleared)

            # Also populate Bycatch_Clade_Minor as Metazoa / Fungi when Clade_Aware resolved a
            # cross-phylum metazoan or fungal clade that was Non-monophyletic at strict Minor
            if (not rank_bycatch
                    and rank_name == "Minor"
                    and ca_cleared
                    and len(ranks) > 2
                    and ranks[2].strip() in ("Holozoa", "Holomycota")):
                refined = refine_opisthokonta(
                    ranks[2].strip(),
                    parsed_rows[i][4],
                    parsed_rows[i][5],
                    txmy_dict)
                if refined != ranks[2].strip():
                    rank_clade_cols[col_name][i] = refined
                    continue

            if not rank_bycatch:
                rank_clade_cols[col_name][i] = "None"
                continue

            # Collapse Metazoa / Fungi to kingdom level at Minor when all sister tips belong to Metazoa / Fungi
            if (rank_name == "Minor"
                    and len(ranks) > 2
                    and ranks[2].strip() in ("Holozoa", "Holomycota")):
                refined = refine_opisthokonta(
                    ranks[2].strip(),
                    parsed_rows[i][4],
                    parsed_rows[i][5],
                    txmy_dict)
                if refined != ranks[2].strip():
                    rank_clade_cols[col_name][i] = refined
                    continue

            if rank_val == "Non-monophyletic" or taxon_bin == "Non-monophyletic":
                rank_clade_cols[col_name][i] = "Non-monophyletic"

            elif prok_at_subrank:
                if check_lineage_rank(rank_val):
                    rank_clade_cols[col_name][i] = rank_val
                else:
                    rank_clade_cols[col_name][i] = dom_clade

            else:
                rank_clade_cols[col_name][i] = taxon_bin

    annotated_df = phylo_abc_df.copy()

    annotated_df["Bycatch_Eval"] = seq_bycatch_eval
    annotated_df["Confirmed_Bycatch"] = passed_bycatch_thresh

    for col_name, values in rank_clade_cols.items():
        annotated_df[col_name] = values

    preferred_order = ["Query_Sequence", "Gene_Family", "Bycatch_Eval", "Confirmed_Bycatch",
        "Placement_Quality", "Sister_Taxon", "Sister_Clade_Txmy", "Sister_Mixed_Clades",
        "Inferred_Rank", "Inferred_Rank_Depth", "Bycatch_Clade_Domain", "Bycatch_Clade_Deep",
        "Bycatch_Clade_Major", "Bycatch_Clade_Minor", "Bycatch_Clade_Shallow",
        "Bycatch_Clade_Genus", "Top_LWR", "Clade_LWR", "EDPL", "Rel_EDPL", "Sister_Dist",
        "Blen_Thresh", "Distal_Length", "Pendant_Length", "Top_Edge_Num",
        "Sister_Seq", "Sister_Clade_Taxa", "Sister_Clade_Seqs"]

    ordered_cols = [col for col in preferred_order if col in annotated_df.columns]
    remaining_cols = [col for col in annotated_df.columns if col not in ordered_cols]

    return annotated_df[ordered_cols + remaining_cols]


def build_long_summary_report(
        phylo_abc_df,
        taxon_name: str,
        cfg: BycatchConfig = BycatchConfig(),
        out_tsv: str = None,
        annotate_per_seq: bool = False,
        **overrides):
    '''Build a tidy, conversion-ready long-format community report across Clade_Aware and all 6 ranks.'''

    rank_labels = ("Domain", "Deep", "Major", "Minor", "Shallow", "Genus")

    if overrides:
        cfg = replace(cfg, **overrides)

    txmy_dict = build_txmy_dict(phylo_abc_df)

    (query_lineage_ranks,
    is_eukaryotic,
    domain_only_query,
    used_deeper_rank,
    eval_levels) = get_query_eval_levels(
        phylo_abc_df,
        taxon_name,
        rank_labels,
        cfg,
        txmy_dict)

    parsed_rows = get_summary_info(phylo_abc_df)

    output_records = []
    rank_seq_evals = {}

    for eval_level, is_primary, rank_idx, expected_taxon in eval_levels:
        eval_items, gf_bycatch_dict, seq_bins = tally_level_bins(
            parsed_rows,
            query_lineage_ranks,
            expected_taxon,
            rank_idx,
            eval_level,
            is_eukaryotic,
            domain_only_query,
            cfg,
            txmy_dict)

        (emitted_rows,
         adj_confident_total,
         confirmed_bycatch_orfs,
         level_bycatch_gfs_count,
         level_has_bycatch,
         conf_tier) = classify_level_bins(
            eval_items,
            gf_bycatch_dict,
            cfg)

        bin_to_final = {(final_eval, dom_clade, taxon_bin): final_eval for final_eval, dom_clade, taxon_bin, _, _ in emitted_rows}

        rank_seq_evals[eval_level] = (seq_bins, bin_to_final)

        output_records.extend(
            format_level_records(
                taxon_name,
                eval_level,
                rank_labels[rank_idx],
                is_primary,
                used_deeper_rank,
                emitted_rows,
                adj_confident_total,
                confirmed_bycatch_orfs,
                level_bycatch_gfs_count,
                level_has_bycatch,
                conf_tier))

    final_long_df = pd.DataFrame(output_records)

    if annotate_per_seq:
        annotated_phylo_df = annotate_per_query_bycatch(
            phylo_abc_df,
            parsed_rows,
            rank_seq_evals,
            is_eukaryotic,
            cfg,
            txmy_dict)

        return final_long_df, annotated_phylo_df

    return final_long_df


def finalize_summary_df(final_long_df, merged_phylo_df, out_tsv: str):
    valid_long_df = final_long_df[final_long_df['Bycatch_Eval'].isin(['Bycatch', 'Expected', 'Unclassified_Query'])].copy()

    is_clade_aware = ((valid_long_df['Eval_Rank'] == 'Clade_Aware') &
        ((valid_long_df['Bycatch_Eval'] != 'Bycatch') | (valid_long_df['Rank_Has_Bycatch'])))

    is_domain_anchor = (
        (valid_long_df['Eval_Rank'] == 'Domain')
        & (valid_long_df['Bycatch_Eval'].isin(['Expected', 'Unclassified_Query'])))

    is_domain_bycatch = (
        (valid_long_df['Eval_Rank'] == 'Domain')
        & (valid_long_df['Bycatch_Eval'] == 'Bycatch')
        & (valid_long_df['Rank_Has_Bycatch']))

    glmm_df = valid_long_df[is_clade_aware | is_domain_anchor | is_domain_bycatch].copy()
    glmm_df.to_csv(out_tsv, index=False)

    merged_phylo_df.to_csv(out_tsv.replace('Summary', 'PerQuerySeq.Summary'), index = False)

    cols_to_drop = ['Domain', 'Resolved_Rank', 'Primary_Clade_Inference_Level',
        'Used_Deeper_Rank', 'Rank_Bycatch_ORFs', 'Rank_Bycatch_GFs', 'Rank_Has_Bycatch']

    final_df = valid_long_df[valid_long_df['Eval_Rank'] != 'Clade_Aware'].drop(columns = cols_to_drop, errors = 'ignore')

    final_df['Prop_of_Confident'] = [f'{100 * x:.3f}' for x in final_df['Prop_of_Confident']]

    final_df.to_csv(out_tsv.replace('Summary','ByRank.Summary'), index = False)


def eval_entire_transcriptome(
        start_time,
        jplace_edpl_dict: dict,
        taxon_name: str,
        out_dir: str,
        delim: str = '_XX_',
        cfg: BycatchConfig = BycatchConfig(),
        **overrides):

    if overrides:
        cfg = replace(cfg, **overrides)

    out_tsv = f'{out_dir}{taxon_name}.ABC.Summary.csv'

    all_summary_dfs = []

    fin_eval = 0
    total_diag = len(jplace_edpl_dict)

    for key, (jplace_file, edpl_file) in jplace_edpl_dict.items():
        print(f'\r[{timedelta(seconds = round(time.time()-start_time))}]  Evaluated {fin_eval} of {total_diag} Diagnostic Phylogenies',
            end = '',
            flush = True)

        phylo_df = verify_gene_tree_bycatch(
            jplace_file,
            edpl_file,
            taxon_name,
            delim,
            cfg,
            **overrides)

        fin_eval += 1

        all_summary_dfs.append(phylo_df)

    print(f'\r[{timedelta(seconds = round(time.time()-start_time))}]  Evaluated {fin_eval} of {total_diag} Diagnostic Phylogenies\033[K')

    merged_phylo_df = pd.concat(all_summary_dfs, ignore_index = True)

    final_long_df, annotated_phylo_df = build_long_summary_report(
        merged_phylo_df,
        taxon_name,
        cfg,
        annotate_per_seq=True,
        **overrides)

    finalize_summary_df(final_long_df, annotated_phylo_df, out_tsv)
