#!/usr/bin/env python3
"""Read-only integrity, syntax, scope, and key dataset checks for the manuscript export.
The checker does not submit jobs, install software, or fit models."""
from pathlib import Path
import ast
import gzip
import hashlib
import json
import subprocess
import xml.etree.ElementTree as ET
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
P2 = ROOT / 'orchid_paper2'
S = P2 / 'scripts'
done = []

assert not list((P2 / '25_robustness/moments_refined').glob('*_G.json'))

# --- syntax
for p in S.glob('*.py'):
    ast.parse(p.read_text(), filename=str(p))
for p in S.iterdir():
    if p.suffix in ('.sh', '.sbatch'):
        subprocess.run(['bash', '-n', str(p)], check=True)
done.append('Python/shell syntax')

# --- published SNP inputs
v = ROOT / 'phalaenopsis_mac20260730/Phalaenopsis_eq_LD_filter.vcf'
sites = 0
for line in v.open():
    if line.startswith('#CHROM'):
        assert len(line.rstrip().split('\t')[9:]) == 170
    elif not line.startswith('#'):
        sites += 1
assert sites == 6596, sites
n = 0
with gzip.open(P2 / '29_newtree_reruns/dsuite/snps_with_ref.vcf.gz', 'rt') as fh:
    for line in fh:
        if line.startswith('#CHROM'):
            assert len(line.rstrip().split('\t')[9:]) == 171  # 170 + REF_PEQ outgroup
        elif not line.startswith('#'):
            n += 1
assert n == 14797, n
done.append('170 samples/6,596 LD-pruned SNPs; Dsuite input 14,797 SNPs')

# --- BA3-SNPs: 18 units, 306 directions, both burn-ins
assign = pd.read_csv(P2 / '18_contemporary_migration/inputs/population_sample_counts.tsv', sep='\t')
assert len(assign) == 18 and assign.iloc[:, -1].sum() == 170
for b in ('all_ld_6596', 'all_ld_6596_burnin8M'):
    m = pd.read_csv(P2 / f'18_contemporary_migration/results/{b}/pooled_migration_matrix_long.tsv', sep='\t')
    assert len(m) == 18 * 18, (b, len(m))
for f in ('Data_S6_ba3_diagnostics_burnin_1M.tsv', 'Data_S6_ba3_diagnostics_burnin_8M.tsv'):
    d = pd.read_csv(ROOT / 'tables' / f, sep='\t')
    assert (~d.is_self.astype(bool)).sum() == 306 and d.is_self.astype(bool).sum() == 18, f
done.append('BA3 18 units/306 directions')

# --- BEAST ORC nuclear and plastid XMLs
part = pd.read_csv(P2 / '16_rad_beast/inputs/sample_to_population.tsv', sep='\t')
assert len(part) == 94 and part.population.nunique() == 29
for kind, cols in (('nuclear', 73747), ('plastid', 5478)):
    d = '24_rad_beast_orc_nuclear' if kind == 'nuclear' else '26_rad_beast_orc_plastid'
    for cal in ('givnish', 'zhang'):
        text = (P2 / f'{d}/xml/rad29_peq_{cal}_orc_{kind}_100m.xml').read_text()
        root = ET.fromstring(text)
        assert 'chainLength="100000000"' in text and 'pamMonophyly' not in text
        seqs = [s for s in root.iter('sequence')]
        assert len(seqs) == 30, len(seqs)
        lens = {len(s.get('value', '').replace(' ', '')) for s in seqs}
        assert lens == {cols}, (kind, cal, lens)
for cal in ('givnish', 'zhang'):
    cs = pd.read_csv(P2 / f'24_rad_beast_orc_nuclear/final_summary/{cal}_chain_summary.tsv', sep='\t')
    assert len(cs) >= 4
done.append('BEAST ORC XMLs (266 nuclear loci = 73,747 sites; 8 plastid loci = 5,478 sites; 100M states)')

# --- BioGeoBEARS: ten areas, 45 states, 24 models per tree, 100 posterior trees
for cal in ('givnish', 'zhang'):
    base = P2 / f'29_newtree_reruns/biogeobears/{cal}'
    assert len(pd.read_csv(base / 'inputs/area_order.tsv', sep='\t')) == 10
    assert len(pd.read_csv(base / 'inputs/allowed_states.tsv', sep='\t')) == 45
    assert (base / 'inputs/max_range_size.txt').read_text().strip() == '3'
    assert len(list((base / 'inputs').glob('posterior_*_myr.newick'))) == 100
    mc = pd.read_csv(base / 'all24/mcc_model_comparison_table.tsv', sep='\t')
    assert len(mc) == 24, len(mc)
    assert (base / 'all24/selected_mcc_model.txt').read_text().split()[0] == 'DIVALIKEJ_ADJW'
done.append('BioGeoBEARS 10 areas/45 states/24 models/100 posterior trees')

# --- ecoevolity: ten pairs, five priors, each population once
pairs = pd.read_csv(P2 / '28_ecoevolity/population_pairs.tsv', sep='\t')
assert len(pairs) == 10 and len(set(pairs.pop1) | set(pairs.pop2)) == 20
assert (pairs.lgm_land_bridge == 'yes').sum() == 2
assert len(list((P2 / '28_ecoevolity/configs').glob('*.yml'))) == 5
assert len(list((P2 / '28_ecoevolity/nexus_paper1_like_max5').glob('*.nex.gz'))) == 10
done.append('ecoevolity 10 pairs/5 priors')

# --- ENM and MLPE
occ = pd.read_csv(P2 / 'enm/occurrences/orchid_enm_project_gbif_2p5m_cell_thinned.csv')
cnt = occ.clade.value_counts().to_dict()
assert cnt == {'all': 104, 'pam': 74, 'pap_psa': 30}, cnt  # one PAP record lacks climate data -> 103 / 29
assert 'all 103; PAM 74; PAP+PSA 29' in (ROOT / 'tables/Table_S2.tsv').read_text()
for g in ('all', 'pam', 'pap_psa'):
    assert len(pd.read_csv(P2 / f'enm_v2_maxent/{g}/selected_model.tsv', sep='\t')) == 1
    assert len(pd.read_csv(P2 / f'27_habitat_vs_landbridge/mlpe/mlpe_{g}.tsv', sep='\t')) > 0
pg = pd.read_csv(P2 / '27_habitat_vs_landbridge/population_groups.tsv', sep='\t')
assert len(pg) == 29
done.append('ENM 104 thinned records (103 with climate data)/MLPE three sets')

# --- locus statistics, classes and outlier overlap (single-base calls, nuclear loci)
cls = pd.read_csv(P2 / 'results/rad_locus_classes_snvonly_manuscript/rad_locus_statistics.four_models_central25_dxy_nuclear.tsv', sep='\t')
assert cls.groupby('pair').size().to_dict() == {'PAM-PAP': 666, 'PAM-PSA': 633, 'PAP-PSA': 645}
bal = cls[(cls.pair == 'PAP-PSA') & (cls.four_model_class_central25_dxy == 'balancing_selection')]
assert len(bal) == 14
common = (P2 / 'results/rad_locus_statistics_snvonly/pair_species_outlier_venn_top5_common_loci.txt').read_text().split()
assert len(common) == 572
done.append('666/633/645 nuclear loci, 14 PAP-PSA balancing-like, 572 common loci')

# --- moments (constant-size models only) and null simulations
fits = list((P2 / '25_robustness/moments_fits').glob('*.json'))
assert len(fits) == 42
ref = list((P2 / '25_robustness/moments_refined').glob('*.json'))
assert len(ref) == 6
for p in ref:
    json.loads(p.read_text())
done.append('moments 42 first-pass + 6 refined constant-size fits')

# --- genealogies
assert len(list((P2 / '19_local_genealogy/trees_all650_diploid_ml').glob('*.treefile'))) == 650
assert len(list((P2 / '19_local_genealogy/trees_retained501_phased_ml').glob('*.treefile'))) == 501
gt = pd.read_csv(P2 / '19_local_genealogy/results_v3_stratified_snvonly/genealogy_class_tests_stratified.tsv', sep='\t')
assert len(gt) > 0
done.append('650 diploid + 501 phased locus trees')

# --- tables: 15 supplementary tables and 15 Supporting Data files
t = ROOT / 'tables'
assert sorted(int(p.stem.split('_S')[1]) for p in t.glob('Table_S*.tsv')) == list(range(1, 16))
assert sorted({int(p.name.split('_')[1][1:]) for p in t.glob('Data_S*.tsv')}) == list(range(1, 16))
done.append('Tables S1-S15 and Data S1-S15')

# --- checksums
if (ROOT / 'checksums.sha256').exists():
    k = 0
    for line in (ROOT / 'checksums.sha256').read_text().splitlines():
        checksum, path = line.split('  ', 1)
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == checksum, path
        k += 1
    done.append(f'{k} SHA-256 checksums')

print('PASS: ' + '; '.join(done) + '.')
