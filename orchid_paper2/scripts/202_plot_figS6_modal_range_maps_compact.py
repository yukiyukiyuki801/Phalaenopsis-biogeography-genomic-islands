#!/usr/bin/env python3
"""[scripts/202, 2026-12-16: copy of 141b with a compact 17-cm journal layout and the author map style;
analysis/tables identical to 141b] Schematic maps of independent modal ancestral ranges (NOT BSM event estimates).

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
ap.add_argument('--first-letter', default='a', help='letter of the first map panel (2026-12-16 compact layout)')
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
from matplotlib.transforms import Bbox as _Bbox
_FRAME = _Bbox([[103.5, -21.5], [158.5, 27.5]])


def _clip_ring(ring):
    """scripts/202: clip one ring to (slightly beyond) the map frame (Sutherland-Hodgman via matplotlib), so no path
    geometry extends under the legend; the visible map is unchanged because the axes clip at the frame anyway."""
    pts = [(q[0], q[1]) for q in ring]
    xs = [q[0] for q in pts]; ys = [q[1] for q in pts]
    if min(xs) >= _FRAME.x0 and max(xs) <= _FRAME.x1 and min(ys) >= _FRAME.y0 and max(ys) <= _FRAME.y1:
        return pts
    if max(xs) < _FRAME.x0 or min(xs) > _FRAME.x1 or max(ys) < _FRAME.y0 or min(ys) > _FRAME.y1:
        return []
    c = MplPath(pts, closed=True).clip_to_bbox(_FRAME, inside=True)
    return [tuple(v) for v in c.vertices if np_isfinite(v)]


def np_isfinite(v):
    return math.isfinite(v[0]) and math.isfinite(v[1])


def geometry(ax, geom, color, edge, lw, order):
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    rings = [_clip_ring(ring) for poly in polys for ring in poly]
    add_polygon(ax, [r for r in rings if len(r) >= 3], color, edge, lw, order)

# ---- 2026-12-16 compact journal layout (scripts/202; drawing logic of 141b unchanged) -------------
# 17-cm page, 2 x 2 maps as large as possible, compact legend below, interpretation notes moved to the
# caption; author map style: ocean #DCE6EE, land grey88, coastline grey20 0.15 mm, frame grey40, no lat/long
# ticks; region letters without white boxes; panel letters set by --first-letter (bold, 9.6 pt).
from matplotlib.lines import Line2D as _L2
plt.rcParams.update({'font.size': 7, 'pdf.fonttype': 42, 'font.family': 'Nimbus Sans'})
OCEAN, LAND, COAST, FRAME = '#DCE6EE', '#E0E0E0', '#333333', '#666666'
COAST_LW = 0.15 / 25.4 * 72
nb = len(BINS); ncol = 2; nrow = math.ceil(nb / ncol)
W_IN = 17 / 2.54
LEG_IN = 0.50
map_w = (W_IN - 0.06 - 0.10) / 2
map_h = map_w * 48 / 54
H_IN = nrow * (map_h + 0.16) + LEG_IN
fig = plt.figure(figsize=(W_IN, H_IN))
halo = [pe.withStroke(linewidth=1.6, foreground='white')]
first = ord(args.first_letter)
for i in range(nrow * ncol):
    r, c = divmod(i, ncol)
    x0 = 0.03 / W_IN + c * (map_w + 0.10) / W_IN
    y0 = 1 - ((r + 1) * (map_h + 0.16) - 0.02) / H_IN
    ax = fig.add_axes([x0, y0, map_w / W_IN, map_h / H_IN])
    if i >= nb:
        ax.set_visible(False); continue
    print(f'Rendering period {i + 1}/{nb}', flush=True)
    ax.set_facecolor(OCEAN)
    for g in background:
        geometry(ax, g, LAND, COAST, COAST_LW, 1)
    for rid, g in regions:
        geometry(ax, g, REGIONS[rid][2] if REGIONS[rid][0] in active_by_bin[i] else LAND, COAST, COAST_LW, 2)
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
        ax.add_patch(FancyArrowPatch(x, y, connectionstyle=f'arc3,rad={rad}', arrowstyle='-|>', mutation_scale=8,
            linewidth=1.1, linestyle='-' if style == 'founder' else '--',
            color='#151515' if args.black_arrows else SPECIES_COLORS[species],
            shrinkA=5, shrinkB=5, zorder=4, path_effects=halo))
    for row in retention_loops:
        if row['bin_id'] != i:
            continue
        x, y = XY[row['region']]
        path = MplPath([(x + .8, y + .55), (x + 7.0, y + 5.0), (x + 7.0, y - 5.0), (x + .8, y - .55)],
                       [MplPath.MOVETO] + [MplPath.CURVE4] * 3)
        ax.add_patch(FancyArrowPatch(path=path, arrowstyle='-|>', mutation_scale=8, linewidth=1.2,
                                     color=SPECIES_COLORS['PSA'], zorder=6, path_effects=halo))
    for row in separators:
        if row['bin_id'] == i:
            x, y = XY[row['source']], XY[row['target']]
            mx, my = (x[0] + y[0]) / 2, (x[1] + y[1]) / 2
            dx, dy = y[0] - x[0], y[1] - x[1]; nrm = (dx * dx + dy * dy) ** .5
            ax.plot([mx - dy / nrm * 2, mx + dy / nrm * 2], [my + dx / nrm * 2, my - dx / nrm * 2], '--', color='black', lw=1.2)
    for rid, (x, y) in LABEL_XY.items():
        if REGIONS[rid][0] in active_by_bin[i]:
            ax.text(x, y, REGIONS[rid][0], ha='center', va='center', fontsize=7, weight='bold', zorder=5,
                    path_effects=[pe.withStroke(linewidth=1.5, foreground='white')])
    lo, hi = BINS[i]
    ax.text(.025, .975, f'{hi:g}–{lo:g} Ma', transform=ax.transAxes, ha='left', va='top', fontsize=7.5,
            weight='bold', zorder=7)
    ax.set_xlim(104, 158); ax.set_ylim(-21, 27); ax.set_aspect('equal')
    if i == 0:  # 2026-12-21: km scale bar in the first map only (all maps share one extent); open sea, top right
        _lat, _km, _x1 = 23.0, 1000, 156.0
        _x0 = _x1 - _km / (111.32 * math.cos(math.radians(_lat)))
        for _xs, _ys in (([_x0, _x1], [_lat, _lat]), ([_x0, _x0], [_lat, _lat + .7]), ([_x1, _x1], [_lat, _lat + .7])):
            ax.plot(_xs, _ys, color='black', lw=.8, solid_capstyle='butt', zorder=7)
        ax.text((_x0 + _x1) / 2, _lat + .9, f'{_km} km', ha='center', va='bottom', fontsize=7, zorder=7)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(FRAME); sp.set_linewidth(.5)
    fig.text(x0 - 0.025 / W_IN, y0 + map_h / H_IN + 0.02 / H_IN, chr(first + i), fontsize=9.6, weight='bold',
             ha='left', va='bottom')

# compact legend below the maps (no frame): sampled regions, then arrow lineages
handles = [Patch(facecolor=v[2], edgecolor='#555555', linewidth=.4, label=f'{v[0]}  {v[1]}')
           for v in REGIONS.values() if v[3]]
NAMES = {'PAM': 'P. amabilis', 'PAP': 'P. aphrodite', 'PSA': 'P. sanderiana'}
present_species = sorted({r['arrow_species'] for r in arrows}, key=list(SPECIES_COLORS).index)
if args.black_arrows:
    ev = [_L2([0], [0], color='#151515', lw=1.1, label='Founder-like change')]
else:
    ev = [_L2([0], [0], color=SPECIES_COLORS[s], lw=1.4, label=NAMES[s]) for s in ('PAM', 'PAP', 'PSA')
          if s in present_species or s == 'PSA']
    if 'shared ancestor' in present_species:
        ev.append(_L2([0], [0], color=SPECIES_COLORS['shared ancestor'], lw=1.4, label='Mixed-species ancestor'))
if any(r['classification'] != 'founder-like change' for r in arrows):
    ev.append(_L2([0], [0], color='#151515', lw=1.1, ls='--', label='Expansion / unresolved'))
if separators:
    ev.append(_L2([0], [0], color='black', lw=1.2, ls='--', label='Vicariance-like split'))
leg_top = (LEG_IN - 0.03) / H_IN
l1 = fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.02 / W_IN, leg_top), ncol=4, frameon=False,
                fontsize=6.5, handlelength=1.2, handleheight=.8, columnspacing=1.0, labelspacing=.25,
                handletextpad=.4, borderaxespad=0, borderpad=0)
l2 = fig.legend(handles=ev, loc='lower left', bbox_to_anchor=(0.02 / W_IN, 0.01 / H_IN), ncol=len(ev), frameon=False,
                fontsize=6.5, handlelength=1.8, columnspacing=1.2, handletextpad=.4, borderaxespad=0, borderpad=0)
for t in l2.get_texts():
    if t.get_text().startswith('P. '):
        t.set_fontstyle('italic')
model = (BASE / 'selected_mcc_model.txt').read_text().strip()
suffix = ('monochrome' if args.black_arrows else 'species') + ('_psa_retention_loop' if args.psa_retention_loop else '')
stem = OUT / f'{tag}_modal_ancestral_range_transitions_time_panels_{suffix}'
for ext in ('.pdf', '.png'):
    if stem.with_suffix(ext).exists():
        sys.exit(f'Refusing to overwrite {stem.with_suffix(ext)}; use a new --out folder')
fig.savefig(stem.with_suffix('.pdf'))
fig.savefig(stem.with_suffix('.png'), dpi=400)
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
