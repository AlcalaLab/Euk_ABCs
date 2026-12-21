#!/usr/bin/env python3

import sys
from pathlib import Path
from ete4 import NCBITaxa


ncbi = NCBITaxa()


def make_unclassified(label: str) -> str:
    if label.startswith('Unclassified_'):
        return label

    return f'Unclassified_{label}'


def make_default_lineage(include_species: bool = False, eukaryotic: bool = True, num_ranks: int = 3) -> str:
    ranks_count = num_ranks if include_species else max(1, num_ranks)

    if eukaryotic:
        levels = ['Eukaryota', 'Eukaryota_incertae_sedis', 'Eukaryota_incertae_sedis'] + ['Unclassified_Eukaryota_incertae_sedis'] * ranks_count

    else:
        levels = ['Unclassified'] * (ranks_count + 3)

    return ';'.join(levels)


def first_lineage_match(
        all_lineage_names: list,
        clade_dict: dict) -> str | None:

    matched_lineage = None

    for lineage_name in reversed(all_lineage_names):
        if lineage_name in clade_dict:
            matched_lineage = clade_dict[lineage_name]
            break

    return matched_lineage


def resolve_to_taxid(taxon_name: str, include_species: bool = False, eukaryotic: bool = True) -> int | None:
    parts = taxon_name.replace('_', ' ').strip().split()
    if not parts:
        return None

    is_candidatus = parts[0].lower() in ('candidatus', 'ca.')
    clean_parts = parts[1:] if is_candidatus and len(parts) > 1 else parts

    if not clean_parts:
        return None

    genus = clean_parts[0]
    binomial = ' '.join(clean_parts[:2]) if len(clean_parts) >= 2 else genus
    full_clean = ' '.join(clean_parts)

    candidates = []
    if include_species:
        candidates.append(full_clean)
        if binomial != full_clean:
            candidates.append(binomial)
        candidates.append(f'{genus} sp.')
        if genus not in candidates:
            candidates.append(genus)
    else:
        candidates.append(genus)
        if binomial != genus:
            candidates.append(binomial)
        if full_clean not in candidates:
            candidates.append(full_clean)

    if is_candidatus:
        cand_prefixed = [f'Candidatus {c}' for c in candidates]
        candidates = cand_prefixed + candidates

    seen = set()
    ordered_candidates = []
    for cand in candidates:
        if cand and cand not in seen:
            seen.add(cand)
            ordered_candidates.append(cand)

    taxid_dict = ncbi.get_name_translator(ordered_candidates)

    for cand in ordered_candidates:
        if cand in taxid_dict and taxid_dict[cand]:
            taxids = taxid_dict[cand]

            if len(taxids) == 1:
                return taxids[0]

            if eukaryotic:
                for tid in taxids:
                    lineage_names = set(ncbi.get_taxid_translator(ncbi.get_lineage(tid)).values())
                    if 'Eukaryota' in lineage_names:
                        return tid

            return taxids[0]

    return None


def prep_deep_taxonomy(
        all_lineage_names: list,
        rank_to_names: dict,
        eukaryotic: bool = True) -> list[str]:

    valid_supergroups = {
        'Opisthokonta': 'Opisthokonta', 'Amoebozoa': 'Amoebozoa', 'Apusomonadida': 'Apusomonadida',
        'Breviatea': 'Breviatea', 'Amorphea': 'Amorphea', 'Sar': 'SAR', 'Archaeplastida': 'Archaeplastida',
        'Glaucocystophyceae': 'Archaeplastida', 'Viridiplantae': 'Archaeplastida',
        'Rhodelphida': 'Archaeplastida', 'Rhodelphidia': 'Archaeplastida', 'Rhodelphea': 'Archaeplastida',
        'Rhodophyta': 'Archaeplastida', 'Excavata': 'Excavata', 'Discoba': 'Discoba',
        'Metamonada': 'Metamonada', 'Cryptophyceae': 'Cryptista', 'Cryptista': 'Cryptista',
        'Haptista': 'Haptista', 'CRuMs': 'CRuMs', 'Provora': 'Provora',
        'Hemimastigophora': 'Hemimastigophora', 'Ancyromonadida': 'Ancyromonadida',
        'Malawimonadida': 'Malawimonadida', 'Microheliella': 'Cryptista', 'Palpitomonas': 'Cryptista'}

    valid_subgroups = {'Stramenopiles': 'Stramenopiles', 'Alveolata': 'Alveolata',
        'Rhizaria': 'Rhizaria', 'Holozoa': 'Holozoa', 'Holomycota': 'Holomycota',
        'Metazoa': 'Holozoa', 'Choanoflagellata': 'Holozoa', 'Filasterea': 'Holozoa',
        'Ichthyosporea': 'Holozoa', 'Pluriformea': 'Holozoa', 'Fungi': 'Holomycota',
        'Rotosphaerida': 'Holomycota', 'Aphelidiomycota': 'Holomycota',
        'Microsporidia': 'Holomycota', 'Discosea': 'Discosea', 'Evosea': 'Evosea',
        'Tubulinea': 'Tubulinea', 'Chloroplastida': 'Chloroplastida', 'Viridiplantae': 'Chloroplastida',
        'Rhodophyta': 'Rhodophyta', 'Glaucocystophyceae': 'Glaucophyta', 'Glaucophyta': 'Glaucophyta',
        'Rhodelphida': 'Rhodelphida', 'Rhodelphidia': 'Rhodelphidia', 'Rhodelphea': 'Rhodelphida',
        'Euglenozoa': 'Euglenozoa', 'Heterolobosea': 'Heterolobosea', 'Jakobida': 'Jakobida',
        'Parabasalia': 'Parabasalia', 'Fornicata': 'Fornicata', 'Preaxostyla': 'Preaxostyla',
        'Haptophyta': 'Haptophyta', 'Centroplasthelida': 'Centroplasthelida',
        'Cryptophyceae': 'Cryptophyceae', 'Katablepharidophyta': 'Katablepharidophyta',
        'Telonemia': 'Telonemia', 'Nebulidia': 'Nebulidia', 'Nibbleridia': 'Nibbleridia',
        'Ancyromonadidae': 'Ancyromonadidae', 'Planomonadidae': 'Planomonadidae'}

    opisthokont_subclades = {
        'Metazoa': 'Metazoa', 'Choanoflagellata': 'Choanoflagellata',
        'Filasterea': 'Filasterea', 'Ichthyosporea': 'Ichthyosporea',
        'Pluriformea': 'Pluriformea', 'Fungi': 'Fungi', 'Rotosphaerida': 'Rotosphaerida',
        'Aphelidiomycota': 'Aphelidiomycota', 'Microsporidia': 'Microsporidia'}

    if 'phylum' not in rank_to_names:
        minor_subclades = {
            'Dinoflagellata': 'Dinoflagellata', 'Dinophyceae': 'Dinophyceae',
            'Perkinsozoa': 'Perkinsozoa', 'Colpodellida': 'Colpodellida', 'Chromerida': 'Chromerida',
            'Oomycota': 'Oomycota', 'Labyrinthulomycetes': 'Labyrinthulomycetes',
            'Bolidophyceae': 'Bolidophyceae', 'Pelagophyceae': 'Pelagophyceae',
            'Phaeophyceae': 'Phaeophyceae', 'Chrysophyceae': 'Chrysophyceae',
            'Xanthophyceae': 'Xanthophyceae', 'Eustigmatophyceae': 'Eustigmatophyceae',
            'Raphidophyceae': 'Raphidophyceae', 'Synurophyceae': 'Synurophyceae',
            'Dictyochophyceae': 'Dictyochophyceae', 'Hyphochytriomycetes': 'Hyphochytriomycetes',
            'Bicosoecida': 'Bicosoecida', 'Blastocystis': 'Blastocystis'}


        minor_match = first_lineage_match(all_lineage_names, minor_subclades)
        if minor_match:
            rank_to_names['phylum'] = minor_match

    if 'domain' in rank_to_names:
        domain = rank_to_names['domain']

    elif 'Eukaryota' in all_lineage_names:
        domain = 'Eukaryota'

    elif 'Bacteria' in all_lineage_names:
        domain = 'Bacteria'

    elif 'Archaea' in all_lineage_names:
        domain = 'Archaea'

    else:
        domain = 'Eukaryota' if eukaryotic else 'Unclassified'

    if domain == 'Eukaryota':
        supergroup = first_lineage_match(all_lineage_names, valid_supergroups)
        if not supergroup:
            supergroup = 'Eukaryota_incertae_sedis'

        if supergroup != 'Eukaryota_incertae_sedis':
            subgroup = first_lineage_match(all_lineage_names, valid_subgroups)
            if not subgroup:
                subgroup = f'{supergroup}_incertae_sedis'

        else:
            subgroup = 'Eukaryota_incertae_sedis'

        if subgroup in ('Holozoa', 'Holomycota') and 'phylum' not in rank_to_names:
            subclade = first_lineage_match(all_lineage_names, opisthokont_subclades)

            if subclade:
                rank_to_names['phylum'] = subclade

    elif domain in ['Bacteria', 'Archaea']:
        supergroup = rank_to_names.get('kingdom', f'Unclassified_{domain}')
        subgroup = rank_to_names.get('phylum', make_unclassified(supergroup))

    else:
        supergroup = domain
        subgroup = f'Unclassified_{domain}'

    return [domain, supergroup, subgroup]


def get_reduced_taxonomy(
        taxon_name: str,
        include_species: bool = False,
        eukaryotic: bool = True) -> str:

    if include_species:
        ranks_to_extract = ['phylum', 'class', 'order', 'genus', 'species']

    else:
        ranks_to_extract = ['phylum', 'class', 'order', 'genus']

    taxid = resolve_to_taxid(taxon_name, include_species=include_species, eukaryotic=eukaryotic)

    if taxid is None:
        return make_default_lineage(include_species, eukaryotic, len(ranks_to_extract))

    try:
        lineage_ids = ncbi.get_lineage(taxid)
    except ValueError:
        return make_default_lineage(include_species, eukaryotic, len(ranks_to_extract))

    taxid_rank_names = ncbi.get_taxid_translator(lineage_ids)
    taxid_rank_levels = ncbi.get_rank(lineage_ids)

    all_lineage_names = [taxid_rank_names[tid] for tid in lineage_ids]
    rank_to_names = {rank: taxid_rank_names[tid] for tid, rank in taxid_rank_levels.items() if rank != 'no rank'}

    # replace crappy 'bigrya' class with the order name instead
    if (rank_to_names.get('phylum') and rank_to_names.get('phylum') == rank_to_names.get('class') and 'order' in rank_to_names):
        rank_to_names['class'] = rank_to_names['order']

    reduced_taxonomy = prep_deep_taxonomy(all_lineage_names, rank_to_names, eukaryotic=eukaryotic)

    if reduced_taxonomy[0] in ['Bacteria', 'Archaea']:
        sub_ranks = [rank_to_names.get('class'), rank_to_names.get('order')]

    else:
        if 'order' not in rank_to_names and rank_to_names.get('class') in all_lineage_names:
            class_pos = all_lineage_names.index(rank_to_names['class'])
            stop_ranks = {rank_to_names.get(rank) for rank in ('family', 'genus', 'species') if rank_to_names.get(rank)}

            for rank in all_lineage_names[class_pos + 1:]:
                if rank not in stop_ranks and not rank.lower().startswith('unclassified'):
                    rank_to_names['order'] = rank
                    break

        all_ranks = [rank_to_names.get('phylum'), rank_to_names.get('class'), rank_to_names.get('order')]

        ranks_seen = set()
        unique_ranks = []
        for rank in all_ranks:
            if rank and rank not in ranks_seen:
                unique_ranks.append(rank)
                ranks_seen.add(rank)

        unique_ranks.sort(key = lambda x: all_lineage_names.index(x) if x in all_lineage_names else len(all_lineage_names))

        sub_ranks = (unique_ranks + [None, None])[:2]

    tail_ranks = ['genus']
    if include_species:
        tail_ranks = ['genus', 'species']

    sub_ranks.extend(rank_to_names.get(rank) for rank in tail_ranks)

    last_known_rank = reduced_taxonomy[-1]

    for rank_name in sub_ranks:
        if rank_name:
            reduced_taxonomy.append(rank_name)
            last_known_rank = rank_name

        else:
            reduced_taxonomy.append(make_unclassified(last_known_rank))

    return ";".join(reduced_taxonomy)


def get_ncbi_txmy(
        taxon_list: list,
        include_species: bool = False,
        eukaryotic: bool = True):

    txnmy_db = {}

    fixed_names = {
        'Brandtodinium_nutriculum': 'Zooxanthella_nutriculum',
        'Spironema_cf_multiciliatum': 'Spironema_multiciliatum',
        'Sulfonecta_cf_uniserialis': 'Sulfonecta_uniserialis'}

    if not Path(f'{Path.home()}/.local/share/ete/taxdump.tar.gz').is_file():
        print('oh-no, missing NCBI taxonomy database!')
        print('preparing NCBI taxonomy database')
        ncbi.update_taxonomy_database()

    for orig_taxon_name in taxon_list:
        lookup_name = fixed_names.get(orig_taxon_name, orig_taxon_name)
        if 'Candidatus' in lookup_name:
            euk = False
        else:
            euk = eukaryotic

        txnmy_db[orig_taxon_name] = get_reduced_taxonomy(
            lookup_name,
            include_species,
            euk)

    return txnmy_db
