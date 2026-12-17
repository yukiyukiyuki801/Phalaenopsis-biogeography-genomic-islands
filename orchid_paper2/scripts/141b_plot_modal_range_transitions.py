#!/usr/bin/env python3
"""Schematic maps of independent modal ancestral ranges (NOT BSM event estimates).

Fix-phase replacement for 141_plot_givnish_modal_biogeographic_transitions.py
(and the 142/145 sbatch variants). Changes:
  * --base/--out/--label replace the hard-coded calibration paths;
  * time bins are derived from the tree's root age (or set with --bins) and a
    matching caption sentence is written to modal_map_caption.md;
  * species come from inputs/tip_species.tsv (no hard-coded MDA = PSA);
  * a missing PSA range-retaining daughter is reported, not an abort;
  * nodes outside all bins are listed and stop the run;
  * species colours come from a palette file; arrows get a thin white halo;
  * no overall figure title.
Usage:
  python 141b_plot_modal_range_transitions.py --base <scenario folder> --out <new folder>
      --label Givnish [--bins auto | 2.5,1.5,1,0.5,0] [--palette <tsv>]
      [--black-arrows] [--psa-retention-loop]
"""
import argparse
import ast
import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Patch, FancyArrowPatch
from matplotlib.lines import Line2D
from osgeo import ogr

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--base', required=True, type=Path, help='scenario folder (inputs/, selected_mcc_model.txt)')
ap.add_argument('--out', required=True, type=Path, help='output folder (created; files are not overwritten)')
ap.add_argument('--label', required=True, help='scenario label used in file names and caption, e.g. Givnish')
ap.add_argument('--nodes-table', type=Path, default=None,
                help='all_internal_nodes_top3_ancestral_ranges.tsv (default: --out, then --base)')
ap.add_argument('--bins', default='auto', help="'auto' or descending bin edges in Ma, e.g. 2.5,1.5,1,0.5,0")
ap.add_argument('--palette', type=Path, default=ROOT / '19_biogeobears/fix_v2_config/species_palette_figS16.tsv')
ap.add_argument('--black-arrows', action='store_true')
ap.add_argument('--psa-retention-loop', action='store_true')
args = ap.parse_args()

BASE = args.base.resolve()
OUT = args.out.resolve()
OUT.mkdir(parents=True, exist_ok=True)
tag = args.label.lower().replace(' ', '_')

constants = {}
for st in ast.parse((ROOT / 'scripts/98_plot_orchid_bioregions_vector_map.py').read_text()).body:
    if isinstance(st, ast.Assign):
        for t in st.targets:
            if isinstance(t, ast.Name) and t.id in ('REGIONS', 'LABEL_XY'):
                constants[t.id] = ast.literal_eval(st.value)
REGIONS, LABEL_XY = constants['REGIONS'], constants['LABEL_XY']
XY = {v[0]: LABEL_XY[k] for k, v in REGIONS.items()}

with args.palette.open() as h:
    pal = {r['species']: r['color'] for r in csv.DictReader(h, delimiter='\t')}
SPECIES_COLORS = dict(pal, **{'shared ancestor': '#555555'})
sp_file = BASE / 'inputs/tip_species.tsv'
if not sp_file.exists():
    sp_file = ROOT / '19_biogeobears/fix_v2_config/tip_species.tsv'
with sp_file.open() as h:
    SPECIES = {r['tip']: r['species'] for r in csv.DictReader(h, delimiter='\t')}


class Node:
    def __init__(self, name='', length=0, children=()):
        self.name, self.length, self.children = name, length, list(children)


def parse_tree(text):
    text, pos = text.strip(), 0
    def visit():
        nonlocal pos
        children = []
        if text[pos] == '(':
            pos += 1
            while True:
                children.append(visit())
                sep = text[pos]; pos += 1
                if sep == ')':
                    break
                assert sep == ','
        start = pos
        while pos < len(text) and text[pos] not in ':,);':
            pos += 1
        name = text[start:pos]
        length = 0
        if pos < len(text) and text[pos] == ':':
            pos += 1; start = pos
            while pos < len(text) and text[pos] not in ',);':
                pos += 1
            length = float(text[start:pos])
        return Node(name, length, children)
    root = visit()
    assert text[pos:] == ';', 'trailing text after Newick tree'
    return root


def write_table(name, rows, fields=None):
    path = OUT / name
    if not rows:
        path.write_text('# none\n')
        return
    with path.open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields or list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)


root = parse_tree((BASE / 'inputs/mcc_myr.newick').read_text())
nodes = []
def annotate(node, depth=0):
    node.depth = depth
    nodes.append(node)
    for c in node.children:
        annotate(c, depth + c.length)
    node.tips = frozenset().union(*(c.tips for c in node.children)) if node.children else frozenset([node.name])
annotate(root)
height = max(n.depth for n in nodes if not n.children)
missing_sp = sorted(root.tips - set(SPECIES))
if missing_sp:
    sys.exit(f'No species for tips: {missing_sp}')

nodes_table = args.nodes_table or next((p for p in (OUT / 'all_internal_nodes_top3_ancestral_ranges.tsv',
                                                     BASE / 'all_internal_nodes_top3_ancestral_ranges.tsv') if p.exists()), None)
if nodes_table is None:
    sys.exit('all_internal_nodes_top3_ancestral_ranges.tsv not found; run 108b first')
modal = {}
with nodes_table.open() as h:
    for row in csv.DictReader(h, delimiter='\t'):
        if row['rank'] == '1':
            modal[frozenset(row['descendant_tips'].split(','))] = row
lines = (BASE / 'inputs/geography.data').read_text().splitlines()
codes = lines[0].split('(')[1].split(')')[0].split()
geography = {}
for line in lines[1:]:
    if line.strip():
        tip, values = line.split()
        geography[tip] = frozenset(c for c, v in zip(codes, values) if v == '1')
internal = [n for n in nodes if n.children]
if set(geography) != set(root.tips):
    sys.exit('geography.data tips differ from the MCC tree tips')
absent = [sorted(n.tips) for n in internal if n.tips not in modal]
if absent or len(modal) != len(internal):
    sys.exit(f'Node table does not match this tree ({len(modal)} rows vs {len(internal)} internal nodes); '
             f'first unmatched clade: {absent[:1]}')

# Time bins ---------------------------------------------------------------
if args.bins == 'auto':
    top = math.floor(height * 2) / 2 + 0.5       # first half-Myr edge strictly older than the root
    edges = [top] + [b for b in (1.5, 1.0, 0.5) if b < top] + [0.0]
else:
    edges = [float(x) for x in args.bins.split(',')]
    if edges != sorted(edges, reverse=True) or edges[-1] != 0:
        sys.exit('--bins must be strictly descending and end at 0')
BINS = [(edges[i + 1], edges[i]) for i in range(len(edges) - 1)]   # (low, high)
for n in nodes:
    n.age = height - n.depth if n.children else 0
outside = [(sorted(n.tips)[:3], round(n.age, 4)) for n in internal if not any(lo <= n.age < hi for lo, hi in BINS)]
if outside:
    sys.exit(f'Root age {height:.4f} Ma; nodes outside the bins {edges}: {outside}')

for n in nodes:
    if n.children:
        row = modal[n.tips]
        n.id, n.state, n.prob = row['node'], frozenset(row['state_code'].split('+')), float(row['probability'])
    else:
        n.id, n.state, n.prob = n.name, geography[n.name], 1.

audit, arrows, separators, retention_loops = [], [], [], []
def state_text(s): return '+'.join(sorted(s))
for node in internal:
    if len(node.children) != 2:
        sys.exit('Tree is not bifurcating')
    left, right = node.children
    p, a, b = node.state, left.state, right.state
    if a == p and b == p:
        kind = 'unchanged'
    elif a and b and not (a & b) and a | b == p:
        kind = 'vicariance-like partition'
    elif (a == p and not b & p) or (b == p and not a & p):
        kind = 'founder-like change'
    elif (a == p and b < p) or (b == p and a < p):
        kind = 'subset inheritance'
    elif a <= p and b <= p:
        kind = 'contraction/loss-like'
    elif a > p or b > p:
        kind = 'expansion-like change'
    else:
        kind = 'unresolved modal transition'
    bin_id = next(i for i, (lo, hi) in enumerate(BINS) if lo <= node.age < hi)
    row = dict(node=node.id, age_Ma=node.age, time_bin=f'{BINS[bin_id][0]:g}–{BINS[bin_id][1]:g}',
               parent_range=state_text(p), parent_probability=node.prob,
               daughter1=left.id, daughter1_range=state_text(a), daughter1_probability=left.prob,
               daughter2=right.id, daughter2_range=state_text(b), daughter2_probability=right.prob,
               classification=kind, minimum_modal_probability=min(node.prob, left.prob, right.prob),
               descendant_tips=','.join(sorted(node.tips)))
    audit.append(row)
    if args.psa_retention_loop:
        for child in node.children:
            if {SPECIES[t] for t in child.tips} == {'PSA'} and child.state == p:
                for region in sorted(p):
                    retention_loops.append(dict(row, bin_id=bin_id, region=region, retained_daughter=child.id,
                        loop_species='PSA',
                        interpretation='PSA daughter retains parental range; not a sympatry event assignment'))
    if kind == 'vicariance-like partition':
        for s in sorted(a):
            for t in sorted(b):
                separators.append(dict(row, bin_id=bin_id, source=s, target=t))
    else:
        for target in sorted((a | b) - p):
            col = [c for c in node.children if target in c.state]
            ctips = frozenset().union(*(c.tips for c in col))
            sset = {SPECIES[t] for t in ctips}
            species = next(iter(sset)) if len(sset) == 1 else 'shared ancestor'
            for source in sorted(p):
                arrows.append(dict(row, bin_id=bin_id, source=source, target=target, arrow_species=species,
                                   descendant_species=','.join(sorted(sset)), colonizing_tips=','.join(sorted(ctips))))
write_table('all_internal_node_modal_transitions.tsv', audit)
write_table('mapped_arrow_transitions.tsv', arrows)
summary = [dict(classification=k, n_nodes=v) for k, v in sorted(Counter(r['classification'] for r in audit).items())]
write_table('transition_counts.tsv', summary)
loop_note = ''
if args.psa_retention_loop:
    if retention_loops:
        write_table('psa_range_retention_loop_audit.tsv', retention_loops)
    else:
        loop_note = 'No PSA daughter retains its parental modal range on this tree; no loop drawn.'
        print('WARNING:', loop_note, flush=True)
        (OUT / 'psa_range_retention_loop_audit.tsv').write_text('# ' + loop_note + '\n')
cumulative = set(root.state)
active_by_bin, region_audit = [], []
for i, (lo, hi) in enumerate(BINS):
    prev = set(cumulative)
    for row in audit:
        if lo <= row['age_Ma'] < hi:
            for f in ('parent_range', 'daughter1_range', 'daughter2_range'):
                cumulative.update(row[f].split('+'))
    active_by_bin.append(set(cumulative))
    region_audit.append(dict(time_bin=f'{lo:g}–{hi:g}', colored_regions=state_text(cumulative),
                             newly_colored_regions=state_text(cumulative - prev), root_region=state_text(root.state)))
write_table('cumulative_region_coloring.tsv', region_audit)
multi = [r['node'] for r in audit if '+' in r['parent_range']]


def add_polygon(ax, rings, face, edge, lw, z):
    verts, cds = [], []
    for ring in rings:
        pts = [(p[0], p[1]) for p in ring]
        if len(pts) < 3:
            continue
        if pts[-1] != pts[0]:
            pts.append(pts[0])
        verts.extend(pts); cds.extend([MplPath.MOVETO] + [MplPath.LINETO] * (len(pts) - 2) + [MplPath.CLOSEPOLY])
    if verts:
        ax.add_artist(PathPatch(MplPath(verts, cds), facecolor=face, edgecolor=edge, linewidth=lw, zorder=z,
                                transform=ax.transData))


ds = ogr.Open(str(ROOT / '19_biogeobears/bioregions/biogeographic_regions.gpkg'))
layer = ds.GetLayerByName('bioregions')
regions = [(f.GetField('region_id'), json.loads(f.GetGeometryRef().ExportToJson())) for f in layer]
assert {r[0] for r in regions} == set(REGIONS)
background = []
for path in sorted((ROOT / '18_contemporary_migration/inputs/map_boundaries_geojson').glob('*.json')):
    background.extend(f['geometry'] for f in json.loads(path.read_text())['features'])
assert background, 'No country boundary features loaded'
def geometry(ax, geom, color, edge, lw, order):
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    add_polygon(ax, [ring for poly in polys for ring in poly], color, edge, lw, order)

plt.rcParams.update({'font.size': 12, 'pdf.fonttype': 42})
nb = len(BINS); ncol = 2; nrow = math.ceil(nb / ncol)
fig, axes = plt.subplots(nrow, ncol, figsize=(19, 7 * nrow), squeeze=False)
fig.subplots_adjust(left=.045, right=.77, bottom=.08, top=.95, wspace=.13, hspace=.18)
halo = [pe.withStroke(linewidth=3.4, foreground='white')]
for i, ax in enumerate(axes.flat):
    if i >= nb:
        ax.set_visible(False); continue
    print(f'Rendering period {i + 1}/{nb}', flush=True)
    ax.set_facecolor('#EAF4FA')
    for g in background:
        geometry(ax, g, '#FFFFFF', '#777777', .3, 1)
    for rid, g in regions:
        geometry(ax, g, REGIONS[rid][2] if REGIONS[rid][0] in active_by_bin[i] else '#FFFFFF', '#666666', .32, 2)
    grouped = {}
    for row in arrows:
        if row['bin_id'] != i:
            continue
        style = 'founder' if row['classification'] == 'founder-like change' else 'unresolved'
        grouped.setdefault((row['source'], row['target'], style, row['arrow_species']), []).append(row)
    for (source, target, style, species), rows in grouped.items():
        x, y = XY[source], XY[target]
        rad = .25 if source < target else -.25
        if any(k[0] == target and k[1] == source for k in grouped):
            rad = .28
        parallel = sorted({k[3] for k in grouped if k[:2] == (source, target)})
        if len(parallel) > 1:
            rad += .16 * (parallel.index(species) - (len(parallel) - 1) / 2)
        ax.add_patch(FancyArrowPatch(x, y, connectionstyle=f'arc3,rad={rad}', arrowstyle='-|>', mutation_scale=17,
            linewidth=1.65, linestyle='-' if style == 'founder' else '--',
            color='#151515' if args.black_arrows else SPECIES_COLORS[species],
            shrinkA=8, shrinkB=8, zorder=4, path_effects=halo))
    for row in retention_loops:
        if row['bin_id'] != i:
            continue
        x, y = XY[row['region']]
        path = MplPath([(x + .8, y + .55), (x + 7.0, y + 5.0), (x + 7.0, y - 5.0), (x + .8, y - .55)],
                       [MplPath.MOVETO] + [MplPath.CURVE4] * 3)
        ax.add_patch(FancyArrowPatch(path=path, arrowstyle='-|>', mutation_scale=17, linewidth=1.8,
                                     color=SPECIES_COLORS['PSA'], zorder=6, path_effects=halo))
    for row in separators:
        if row['bin_id'] == i:
            x, y = XY[row['source']], XY[row['target']]
            mx, my = (x[0] + y[0]) / 2, (x[1] + y[1]) / 2
            dx, dy = y[0] - x[0], y[1] - x[1]; nrm = (dx * dx + dy * dy) ** .5
            ax.plot([mx - dy / nrm * 2, mx + dy / nrm * 2], [my + dx / nrm * 2, my - dx / nrm * 2], '--', color='black', lw=2)
    for rid, (x, y) in LABEL_XY.items():
        if REGIONS[rid][0] in active_by_bin[i]:
            ax.text(x, y, REGIONS[rid][0], ha='center', va='center', fontsize=10, weight='bold', zorder=5,
                    bbox=dict(boxstyle='circle,pad=.15', facecolor='white', edgecolor='#555555', lw=.5))
    lo, hi = BINS[i]
    ax.set_title(f'{hi:g}–{lo:g} Ma', fontsize=17, weight='bold')
    ax.set_xlim(104, 158); ax.set_ylim(-21, 27); ax.set_aspect('equal')
    ax.set_xlabel('Longitude'); ax.set_ylabel('Latitude'); ax.tick_params(labelsize=10)

handles = [Patch(facecolor=v[2], edgecolor='#555555', label=f'{v[0]}  {v[1]}') for v in REGIONS.values()]
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(.78, .92), title='Biogeographic regions',
           frameon=True, fancybox=False, fontsize=10, title_fontsize=12, labelspacing=1.0)
present_species = sorted({r['arrow_species'] for r in arrows}, key=list(SPECIES_COLORS).index)
event_handles = ([Line2D([0], [0], color='#151515', lw=1.65, label='Founder-like change')] if args.black_arrows else
                 [Line2D([0], [0], color=SPECIES_COLORS[s], lw=2, label=s) for s in SPECIES_COLORS if s in present_species or s == 'PSA'])
if any(r['classification'] != 'founder-like change' for r in arrows):
    event_handles.append(Line2D([0], [0], color='#151515', lw=1.65, ls='--', label='Expansion / unresolved change'))
fig.legend(handles=event_handles, loc='upper left', bbox_to_anchor=(.78, .45),
           title='Transitions' if args.black_arrows else 'Arrow lineage', frameon=True, fancybox=False, fontsize=10)
lineage_note = ('Equal-width black arrows; no count labels.' if args.black_arrows else
                'Colour: colonizing daughter lineage\nGrey: mixed-species ancestral lineage')
if args.psa_retention_loop:
    lineage_note += ('\nPSA loop: PSA retains ancestral range;\nnot dispersal or inferred sympatry.' if retention_loops
                     else '\n' + loop_note.replace('; ', ';\n'))
vic_note = 'No modal-state vicariance partitions.' if not separators else 'Dashed separators: vicariance-like splits.'
model = (BASE / 'selected_mcc_model.txt').read_text().strip()
note = ('Colour accumulates from oldest to youngest.\nWhite land: not yet reached / unassigned.\n\n'
        'Arrow direction: ancestral → new region\n' + lineage_note + '\n\n' + vic_note +
        '\n\nLargest complete-range pie slice per node;\nindependent marginal states are not\n'
        'a jointly reconstructed event history.\n\nPanel age = ancestral branching age;\n'
        f'actual event timing is not estimated.\nModel: {model}; root age: {height:.2f} Ma\nSee audit tables for probabilities.')
fig.text(.79, .31, note, fontsize=10, va='top', linespacing=1.5)
suffix = ('monochrome' if args.black_arrows else 'species') + ('_psa_retention_loop' if args.psa_retention_loop else '')
stem = OUT / f'{tag}_modal_ancestral_range_transitions_time_panels_{suffix}'
for ext in ('.pdf', '.png'):
    if stem.with_suffix(ext).exists():
        sys.exit(f'Refusing to overwrite {stem.with_suffix(ext)}; use a new --out folder')
fig.savefig(stem.with_suffix('.pdf'), bbox_inches='tight', pad_inches=.22)
fig.savefig(stem.with_suffix('.png'), dpi=240, bbox_inches='tight', pad_inches=.22)
plt.close(fig)

periods = ', '.join(f'{hi:g}–{lo:g}' for lo, hi in BINS)
cap = (f'{args.label}-calibrated modal ancestral-range transitions across {nb} time periods ({periods} Ma; '
       f'root age {height:.2f} Ma; model {model}). Region colours follow Fig. 2; occupied areas accumulate '
       'chronologically. ' + ('Lineage-coloured arrows' if not args.black_arrows else 'Arrows') +
       ' indicate changes between independently chosen highest-probability complete ranges at adjacent nodes'
       + ('; grey arrows mark mixed-species ancestral lineages' if not args.black_arrows else '') +
       ('; dashed arrows mark range expansions or unresolved changes' if any(r['classification'] != 'founder-like change' for r in arrows) else '')
       + '. These are schematic transitions, not BSM event counts or posterior-supported migration routes. '
       + ('The PSA loop denotes range retention, not identified narrow/subset sympatry. ' if retention_loops else '')
       + 'Plotting time bins are not fitted dispersal strata.')
(OUT / f'modal_map_caption_{tag}_{suffix}.md').write_text(cap + '\n')
print(json.dumps({'root_age': height, 'bins': edges, 'counts': summary, 'arrows': len(arrows),
                  'vicariance_separators': len(separators), 'multi_region_modal_nodes': multi,
                  'psa_loops': len(retention_loops), 'output': str(stem)}, indent=2))
