#!/usr/bin/env python3
"""Fig. 2 / Fig. S5b in the author's layout (fig2_layout_helpers/revise_figures*.py: tree + pies, region map inset
at lower left, sea level, epochs, compact code key), re-pointed to the new-tree all24 BioGeoBEARS best model
(DIVALIKEJ_ADJW). Drawing code is taken verbatim from revise_figures.tree_figure with the v2 layout edits;
only input paths, output and the inset clearance report change. 2026-12-16."""
import os
import sys, inspect, json
from pathlib import Path
BASE = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2")
CO = BASE / "display_sources/fig2_layout_helpers"
sys.path.insert(0, str(CO))
import revise_figures as old
OUT = BASE / "display_sources/source_data/fig2_layout"
OUT.mkdir(parents=True, exist_ok=True)
inset = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "0.055,0.318,0.265,0.245".split(","))]

def export(fig, name):
    fig.canvas.draw()
    ax, mapax = fig.axes[:2]; bb = mapax.get_window_extent(); r = fig.canvas.get_renderer()
    hits = 0
    for line in ax.lines:
        xy = ax.transData.transform(line.get_xydata())
        if len(xy) == 2:
            (x1, y1), (x2, y2) = xy
            hits += max(x1, x2) > bb.x0 and min(x1, x2) < bb.x1 and max(y1, y2) > bb.y0 and min(y1, y2) < bb.y1
    hits += sum(a.get_window_extent(r).overlaps(bb) for a in ax.artists)
    (OUT / f"{name}_inset_clearance.json").write_text(json.dumps({"inset": inset, "overlapping_tree_elements": int(hits)}))
    print(name, "overlapping tree elements under inset:", hits)
    fig.savefig(OUT / f"{name}.pdf"); fig.savefig(OUT / f"{name}.png", dpi=250); old.plt.close(fig)

code = inspect.getsource(old.tree_figure)
rep = [  # v2 layout edits (revise_figures_v2.trees, Fig2 branch)
    ("[.055,.405,.265,.245]", "[%g,%g,%g,%g]" % tuple(inset)),
    ("(.035,.648", "(%g,%g" % (inset[0] - 0.02, inset[1] + inset[3] - 0.002)),
    ("[.08,.28,.715,.09]", "[.08,.23,.715,.07]"), ("[.08,.19,.715,.065]", "[.08,.145,.715,.065]"),
    ("[.06,.015,.90,.12]", "[.06,.008,.90,.075]"), ("(.025,.145", "(.025,.09"),
    ("legend.text(.65+i*.105,1.02,sp,color=color,fontweight='bold',fontsize=13)",
     # 2026-12-16 author request: species colour key (swatch + full italic name) instead of PAM/PAP/PSA codes
     "fig.patches.append(Rectangle((%g,%g-i*.02-.0055),.011,.011,transform=fig.transFigure,figure=fig,facecolor=color,edgecolor='black',lw=.4));"
     "fig.text(%g,%g-i*.02,{'PAM':'P. amabilis','PAP':'P. aphrodite','PSA':'P. sanderiana'}[sp],style='italic',fontsize=13,va='center')"
     % (inset[0] + inset[2] + 0.017, inset[1] + 0.05, inset[0] + inset[2] + 0.033, inset[1] + 0.05)),
    # new inputs
    ("BASE/f'19_biogeobears/unconstrained_29tip/{cal}/max_range_3'", "BASE/f'29_newtree_reruns/biogeobears/{cal}/all24'"),
    ("HERE/f'revision_oct12/figure_inputs/{cal}_full_node_range_probabilities.tsv'",
     "OUTDIR/f'{cal}_DIVALIKEJ_ADJW_node_range_probabilities.tsv'"),
]
# 2026-12-16 author request: single-region key entries carry full region names (from all24 area_order.tsv);
# multi-region entries stay code-only in one row below.
old_leg = """    for i,(code,color) in enumerate(entries):
        row,col=divmod(i,8);x=col/8;y=.76-row*.25
        legend.add_patch(Rectangle((x,y-.045),.016,.09,color=color,ec='black',lw=.3));legend.text(x+.022,y,code.replace('+',' + '),va='center',fontsize=12)"""
new_leg = """    names=pd.read_csv(folder/'inputs/area_order.tsv',sep='\\t').set_index('code').region_name.to_dict()
    singles=[(c,k) for c,k in entries if '+' not in c]; multis=[(c,k) for c,k in entries if '+' in c]
    cols=[singles[0:3],singles[3:6],singles[6:8],singles[8:]]; xs=[0,.30,.49,.655]
    for x,group in zip(xs,cols):
        for r,(code,color) in enumerate(group):
            y=.88-r*.25;legend.add_patch(Rectangle((x,y-.045),.016,.09,color=color,ec='black',lw=.3))
            legend.text(x+.022,y,code+'  '+names[code].replace('-','–'),va='center',fontsize=12)
    for i,(code,color) in enumerate(multis):
        x=i/len(multis)*.98;y=.88-3*.25
        legend.add_patch(Rectangle((x,y-.045),.016,.09,color=color,ec='black',lw=.3));legend.text(x+.022,y,code.replace('+',' + '),va='center',fontsize=12)"""
rep.append((old_leg, new_leg))
# 2026-12-16 author request: pies as large as the node spacing allows (was 14-pt box, r = 6.8)
PIE_R = float(__import__("os").environ.get("PIE_R", "13"))
rep.append(("DrawingArea(14,14,0,0)", "DrawingArea(%g,%g,0,0)" % (2 * PIE_R + 1, 2 * PIE_R + 1)))
rep.append(("Wedge((7,7),6.8,", "Wedge((%g,%g),%g," % (PIE_R + .5, PIE_R + .5, PIE_R)))
for a, b in rep:
    assert a in code, a; code = code.replace(a, b)
map_code = inspect.getsource(old.draw_map).replace("(108,-1)", "(106,-1)").replace("(108,6)", "(106,6)")
# 2026-12-16 author request: no white box behind region letters on the map
_bb = ",bbox={'facecolor':'white','edgecolor':'none','pad':1}"
assert _bb in map_code; map_code = map_code.replace(_bb, "")
# style consistency with the other map panels (Fig. 1b, Fig. 4): same ocean colour, no lat/long ticks, grey40 frame
for a_, b_ in [("ax.set_facecolor('#EAF4FA')", "ax.set_facecolor('#DCE6EE')"),
               ("ax.set_xticks([110,130,150]);ax.set_yticks([-20,0,20]);ax.tick_params(labelsize=10)",
                "ax.set_xticks([]);ax.set_yticks([]);[sp_.set(color='#666666',lw=.6) for sp_ in ax.spines.values()]")]:
    assert a_ in map_code, a_; map_code = map_code.replace(a_, b_)
# 2026-12-16: final width 17 cm = 0.478 x source; raise every 10-12 pt font to 13.5 pt so text is >= 6.4 pt in print
code = code.replace("xytext=(-.17,-.55)", "xytext=(-.25,-.55)").replace("fontsize=10", "fontsize=13.5").replace("fontsize=12", "fontsize=13.5").replace("labelsize=12", "labelsize=13.5")
ns = dict(old.__dict__); ns["export"] = export; ns["OUTDIR"] = OUT
# 2026-12-21: 1000-km bar in open sea at top right of the inset; length in degrees of
# longitude = km / (111.32 cos(lat)) at the bar latitude (inset is plate carree with equal aspect).
map_code = map_code.rstrip("\n") + """
    import math as _m
    _lat,_km,_x1=22.5,1000,156.0;_x0=_x1-_km/(111.32*_m.cos(_m.radians(_lat)))
    for _xs,_ys in (([_x0,_x1],[_lat,_lat]),([_x0,_x0],[_lat,_lat+.8]),([_x1,_x1],[_lat,_lat+.8])):
        ax.plot(_xs,_ys,color='black',lw=1.2,solid_capstyle='butt',zorder=6)
    ax.text((_x0+_x1)/2,_lat+1.1,f'{_km} km',ha='center',va='bottom',fontsize=13,zorder=6)
"""
exec(compile(map_code, "draw_map", "exec"), ns); exec(compile(code, "tree_figure", "exec"), ns)
for cal, name in [("givnish", "Fig2_newtree"), ("zhang", "FigS5b_newtree_zhang")]:
    ns["tree_figure"](cal, name)
