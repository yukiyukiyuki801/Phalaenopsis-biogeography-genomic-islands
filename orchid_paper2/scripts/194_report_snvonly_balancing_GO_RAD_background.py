#!/usr/bin/env python3
"""Copy of 144b reading the outputs of 193 (single-base-only manuscript classes, 645 PAP-PSA nuclear loci).
Only BASE, the locus-count assertion and the '650' background wording are changed. Original 144b docstring:
Table S2 v2: RAD-assayed GO background primary; all-known-genes background as sensitivity.

Fix of 144 (review finding F2, 25_robustness/code_review/05_local_genealogy_function.md).
144 reported the 'known' (all Arabidopsis genes) g:Profiler background as primary. That
background was chosen after the alternatives had been inspected. Candidate genes can
only come from RAD-assayed regions, so the appropriate background is the set of
Arabidopsis homologs of the nearest mRNAs of all 650 assayed PAP-PSA nuclear RAD loci
(as built by 143). With that background no GO term is significant.

This script makes no network calls. It reuses the cached g:Profiler responses written
by 143 and checks that the cached query equals the candidate homolog set; if the
candidate set changes (e.g. an updated class table adds mapped loci), it stops and asks
for 143 to be rerun.

Per-gene functional annotations and literature evidence are kept as hypotheses only.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / '23_balancing_function/snvonly_manuscript'

parser = argparse.ArgumentParser()
parser.add_argument('--class-table', default=None,
                    help='Optional locus class TSV (default: the 14 windows used by 143)')
parser.add_argument('--class-column', default='four_model_class_central25_dxy')
parser.add_argument('--pair', default='PAP-PSA')
parser.add_argument('--outdir', default=str(BASE / 'tables_v2'))
args = parser.parse_args()
OUT = Path(args.outdir)
OUT.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows, fields):
    for ext, delim in [('tsv', '\t'), ('csv', ',')]:
        with Path(f'{path}.{ext}').open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delim, extrasaction='ignore',
                                    lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


def terms(response_name):
    data = json.loads((BASE / 'gprofiler' / f'{response_name}.response.json').read_text())
    genes = data['meta']['genes_metadata']['query']['query_1']['ensgs']
    rows = []
    for t in data['result']:
        rows.append(dict(source=t['source'], term_id=t['native'], term_name=t['name'],
                         BH_adjusted_p=t['p_value'], significant=t['significant'],
                         intersection_size=t['intersection_size'], query_size=t['query_size'],
                         term_size=t['term_size'], effective_domain_size=t['effective_domain_size'],
                         candidate_AGI_ids=';'.join(g for g, e in zip(genes, t['intersections']) if e)))
    return data, genes, rows


# Candidate windows ---------------------------------------------------------------
status = {r['locus_id']: r for r in read_tsv(BASE / 'tables/all650_locus_annotation_status.tsv')}
assert len(status) == 645, 'expected 645 annotated nuclear loci from 193'
if args.class_table:
    table = [r for r in read_tsv(args.class_table)
             if r.get('pair', args.pair) == args.pair and r.get('chrom') != 'NC_017609.1']
    candidates = sorted(r['locus_id'] for r in table if r[args.class_column] == 'balancing_selection')
    unknown = [x for x in candidates if x not in status]
    if unknown:
        raise SystemExit(f'candidate loci not annotated by 143: {unknown}')
else:
    candidates = sorted(r['locus_id'] for r in read_tsv(BASE / 'tables/balancing14_locus_annotation_status.tsv'))
print(f'{len(candidates)} candidate windows', flush=True)

genes_by_locus = defaultdict(list)
for row in read_tsv(BASE / 'tables/balancing_candidate_gene_function_summary.tsv'):
    genes_by_locus[row['locus_id']].append(row)
missing_gene_rows = [x for x in candidates if status[x]['status'] != 'no_mrna_within_10kb' and x not in genes_by_locus]
if missing_gene_rows:
    raise SystemExit(f'loci with genes but no 143 gene summary (rerun 143 with the new class list): {missing_gene_rows}')
query = sorted({a for x in candidates for g in genes_by_locus.get(x, [])
                for a in g['arabidopsis_ids'].split(';') if a})

# GO results: primary = RAD-assayed custom background -------------------------------
primary_data, primary_genes, primary = terms('RAD_custom_primary')
known_data, known_genes, known = terms('known_paper1_sensitivity')
for label, data in [('RAD_custom_primary', primary_data), ('known_paper1_sensitivity', known_data)]:
    cached = sorted(data['meta']['query_metadata']['queries']['query_1'])
    if cached != query:
        raise SystemExit(f'{label}: cached query {cached} differs from candidate homologs {query}; rerun 143')
assert primary_data['meta']['query_metadata']['domain_scope'] == 'custom'
assert known_data['meta']['query_metadata']['domain_scope'] == 'known'
background = (BASE / 'inputs/all650_RAD_background_arabidopsis_ids.txt').read_text().split()
n_sig_primary = sum(r['significant'] for r in primary)
min_p_primary = min(r['BH_adjusted_p'] for r in primary)
known_sig = sorted([r for r in known if r['significant']], key=lambda r: (r['BH_adjusted_p'], r['term_id']))

go_fields = list(primary[0])
write(OUT / 'GO_primary_RAD_background_all_terms_v2', primary, go_fields)
write(OUT / 'GO_sensitivity_known_background_significant_terms_v2', known_sig, go_fields)

primary_min_by_gene = {}
for gene in query:
    ps = [r['BH_adjusted_p'] for r in primary if gene in r['candidate_AGI_ids'].split(';')]
    primary_min_by_gene[gene] = min(ps) if ps else None
known_by_gene = defaultdict(list)
for r in known_sig:
    for gene in r['candidate_AGI_ids'].split(';'):
        known_by_gene[gene].append(r)

go_by_gene = defaultdict(lambda: defaultdict(set))
for row in read_tsv(BASE / 'tables/candidate_arabidopsis_GO_annotations.tsv'):
    go_by_gene[row['arabidopsis_id']][row['source']].add(f"{row['term_id']} | {row['term_name']}")
evidence = {r['arabidopsis_id']: r for r in read_tsv(BASE / 'inputs/curated_environmental_function_evidence.tsv')}

CLASS_LABEL = ('balancing-like candidate (central-25% dXY four-model RAD classification); '
               'a candidate signature, not demonstrated balancing selection')
PRIMARY_TEXT = (f'No GO term significant against the primary RAD-assayed background '
                f'({len(background)} Arabidopsis homologs of genes near all 645 nuclear RAD loci; '
                f'BH-adjusted P >= {min_p_primary:.3f} for all {len(primary)} tested terms)')
GENERAL = ('Nearest-gene proximity and homolog functions do not establish a causal gene, environmental '
           'association or balancing selection in PAP/PSA. Functional roles are hypotheses.')

windows = []
for locus in candidates:
    s = status[locus]
    for gene in genes_by_locus.get(locus, [{}]):
        at_ids = [v for v in gene.get('arabidopsis_ids', '').split(';') if v]
        products = {re.sub(r', transcript variant .*', '', v) for v in gene.get('reference_products', '').split('; ') if v}
        ks = {r['term_id']: r for a in at_ids for r in known_by_gene[a]}
        pmin = [primary_min_by_gene[a] for a in at_ids if primary_min_by_gene.get(a) is not None]
        rec = dict(locus_id=locus, scaffold=s['chrom'], start=s['start'], end=s['end'],
                   classification=CLASS_LABEL, annotation_status=s['status'],
                   nearest_mrna_distance_bp=s['nearest_distance_bp'],
                   orchid_gene=gene.get('orchid_gene', ''),
                   putative_reference_function='; '.join(sorted(products)),
                   arabidopsis_homolog_ids=gene.get('arabidopsis_ids', ''),
                   arabidopsis_symbols=gene.get('arabidopsis_symbols', ''),
                   GO_enrichment_primary_RAD_background=(PRIMARY_TEXT if at_ids else 'Not applicable: no Arabidopsis homolog'),
                   min_BH_adjusted_p_primary_RAD_background=(f'{min(pmin):.4g}' if pmin else ''),
                   sensitivity_known_background_n_terms_BH_lt_005=len(ks),
                   sensitivity_known_background_terms=('; '.join(f"{r['term_id']} | {r['term_name']}" for r in ks.values())),
                   sensitivity_known_background_note=('All-known-genes background, chosen post hoc; each term '
                                                      'supported by this single gene (BH P 0.049-0.050); not robust '
                                                      'and not significant against the RAD-assayed background'
                                                      if ks else ''))
        for src, label in [('GO:BP', 'GO_biological_process_annotations'),
                           ('GO:MF', 'GO_molecular_function_annotations'),
                           ('GO:CC', 'GO_cellular_component_annotations')]:
            rec[label] = '; '.join(sorted({v for a in at_ids for v in go_by_gene[a][src]}))
        cur = [evidence[a] for a in at_ids if a in evidence]
        for field in ['literature_gene_name', 'putative_function_summary', 'potential_environmental_role',
                      'evidence_type', 'reference_citation', 'reference_url', 'interpretation_caution']:
            rec[field] = '; '.join(dict.fromkeys(r[field] for r in cur if r[field]))
        if not cur:
            rec['potential_environmental_role'] = ('Not evaluated: no inherited Arabidopsis homolog mapping' if gene
                                                   else 'Not evaluated: no mRNA assigned within 10 kb')
            rec['interpretation_caution'] = 'No specific environmental role inferred from this annotation.'
        rec['general_caution'] = GENERAL
        windows.append(rec)

window_fields = ['locus_id', 'scaffold', 'start', 'end', 'classification', 'annotation_status',
                 'nearest_mrna_distance_bp', 'orchid_gene', 'putative_reference_function',
                 'arabidopsis_homolog_ids', 'arabidopsis_symbols',
                 'GO_enrichment_primary_RAD_background', 'min_BH_adjusted_p_primary_RAD_background',
                 'sensitivity_known_background_n_terms_BH_lt_005', 'sensitivity_known_background_terms',
                 'sensitivity_known_background_note',
                 'GO_biological_process_annotations', 'GO_molecular_function_annotations',
                 'GO_cellular_component_annotations', 'literature_gene_name', 'putative_function_summary',
                 'potential_environmental_role', 'evidence_type', 'reference_citation', 'reference_url',
                 'interpretation_caution', 'general_caution']
write(OUT / 'Table_S2_all_candidate_windows_v2', windows, window_fields)
compact = ['locus_id', 'scaffold', 'start', 'end', 'nearest_mrna_distance_bp', 'orchid_gene',
           'putative_reference_function', 'arabidopsis_homolog_ids', 'literature_gene_name',
           'putative_function_summary', 'potential_environmental_role', 'evidence_type',
           'reference_citation', 'reference_url', 'GO_enrichment_primary_RAD_background',
           'sensitivity_known_background_note', 'interpretation_caution', 'general_caution']
write(OUT / 'Table_S2_candidate_genes_and_functional_evidence_v2',
      [r for r in windows if r['orchid_gene']], compact)

summary = dict(primary_background='RAD-assayed: Arabidopsis homologs of nearest mRNAs (<=10 kb) of all 645 PAP-PSA nuclear RAD loci',
               primary_background_size=len(background), primary_effective_domain_size=primary[0]['effective_domain_size'],
               primary_n_terms_tested=len(primary), primary_n_significant=n_sig_primary,
               primary_min_BH_adjusted_p=min_p_primary,
               sensitivity_background='all known Arabidopsis genes (post hoc choice)',
               sensitivity_n_significant=len(known_sig),
               sensitivity_supporting_genes=sorted({g for r in known_sig for g in r['candidate_AGI_ids'].split(';')}),
               n_candidate_windows=len(candidates), candidate_windows=candidates,
               n_windows_with_gene=sum(1 for x in candidates if x in genes_by_locus),
               n_orchid_genes=len({r['orchid_gene'] for r in windows if r['orchid_gene']}),
               n_arabidopsis_homologs=len(query), database_version=primary_data['meta']['version'])
(OUT / 'GO_background_decision_v2.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
