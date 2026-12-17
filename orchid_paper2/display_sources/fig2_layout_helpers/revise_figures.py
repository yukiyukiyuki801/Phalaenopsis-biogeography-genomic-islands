#!/usr/bin/env python3
"""Revise figure typography/layout without changing fitted models or thresholds."""
from pathlib import Path
import ast
import io
import json
import sqlite3
import struct
import sys

import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Wedge, PathPatch
from matplotlib.path import Path as MPath
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from Bio import Phylo
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
OUT=HERE/'revision_oct12/figures';OUT.mkdir(parents=True,exist_ok=True)
QADIR=HERE/'revision_oct12/figure_qa';QADIR.mkdir(exist_ok=True)
OLD=HERE.parent/'manuscript_display_items/figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'pdf.fonttype':42,'ps.fonttype':42})
COLORS={'divergence_with_gene_flow':'#D73027','allopatric_selection':'#E69F00','recurrent_selection':'#0072B2','balancing_selection':'#7B3294','unclassified':'#999999'}
SP={'PAM':'#D55E00','PAP':'#009E73','PSA':'#7B2CBF'}

def export(fig,name):
    grid_axes=[a for a in fig.axes if a.get_subplotspec() is not None]
    if len(grid_axes)>1:
        sys.path.insert(0,__import__('os').environ.get('NATURE_FIGURE_SCRIPTS', 'nature-figure/scripts'))
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig,axes=grid_axes,json_out=QADIR/f'{name}.alignment.json')
    else:
        (QADIR/f'{name}.alignment-exemption.json').write_text(json.dumps({'figure':name,'reason':'Free-positioned chronogram, map inset, geological bands, and legend have deliberately different spans; no comparable grid panels.'},indent=2))
    fig.savefig(OUT/f'{name}.pdf');fig.savefig(OUT/f'{name}.png',dpi=250);plt.close(fig)

def summary_bars():
    d=pd.read_csv(BASE/'21_angsd_rad_landscapes/peak_classification/old_vcf_new_angsd_peak_ratio_summary.tsv',sep='\t')
    methods=[('Old VCF','Orchid: FST+dXY+pi','VCF\n3-stat 25%'),('New ANGSD','Orchid: FST+dXY+pi','ANGSD\n3-stat 25%'),('New ANGSD','Paper: FST+dXY 5%','ANGSD\n2-stat 5%')]
    for name,conditional in [('composition',True),('prevalence',False)]:
        fig,axes=plt.subplots(1,3,figsize=(12,4.4),sharey=True)
        for ax,pair in zip(axes,['PAM-PAP','PAM-PSA','PAP-PSA']):
            bottom=np.zeros(3)
            for model,color in list(COLORS.items())[:4]:
                vals=[]
                for ds,cl,_ in methods:
                    row=d[(d.dataset==ds)&(d.classifier==cl)&(d.pair==pair)&(d.model==model)].iloc[0]
                    vals.append(row['fraction_classified_loci' if conditional else 'fraction_all_loci']*100)
                ax.bar(range(3),vals,bottom=bottom,color=color,width=.65,label=model.replace('_selection','-like').replace('divergence_with_gene_flow','Divergence-like').replace('_',' ').capitalize())
                bottom+=vals
            ax.set_xticks(range(3),[m[2] for m in methods],fontsize=12)
            ax.text(.5,1.02,pair,transform=ax.transAxes,ha='center',fontsize=14)
            ax.set_ylim(0,110 if conditional else 7)
            for i,(ds,cl,_) in enumerate(methods):
                r=d[(d.dataset==ds)&(d.classifier==cl)&(d.pair==pair)].iloc[0]
                ax.text(i,bottom[i]+(2 if conditional else .12),f'{int(r.n_classified)}/{int(r.n_all_loci)}',ha='center',fontsize=12)
            ax.spines[['top','right']].set_visible(False)
        axes[0].set_ylabel('Classified loci (%)' if conditional else 'All retained loci (%)')
        fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False,fontsize=12)
        fig.subplots_adjust(left=.075,right=.99,top=.9,bottom=.25,wspace=.14)
        export(fig,'summary_'+name)

def event_climate_figure():
    events=pd.read_csv(BASE/'19_biogeobears/unconstrained_29tip/comparison/bsm_event_comparison.tsv',sep='\t')
    climate=pd.read_csv(BASE/'20_divergence_sealevel/tables/isotope_glacial_class_enrichment_summary.tsv',sep='\t')
    codes=['j','a','d','e','v','y','s']
    labels=['Founder-event\ndispersal','Range\nswitching','Range\nexpansion','Local\nextinction','Vicariance','Narrow\nsympatry','Subset\nsympatry']
    colors=['#D95F02','#777777','#777777','#777777','#CC79A7','#1B9E77','#F0E442']
    fig,axes=plt.subplots(2,2,figsize=(16,7.8),sharey=True)
    for ri,cal in enumerate(['zhang','givnish']):
        a,b=axes[ri]
        d=events[events.calibration.str.lower().str.startswith(cal)].set_index('event_code').loc[codes]
        vals=d.percent_all_events.to_numpy();a.bar(range(7),vals,color=colors,width=.7)
        for x,y in enumerate(vals):a.text(x,y+1.1,f'{y:.1f}%',ha='center',fontsize=12)
        a.set_xticks(range(7),labels,fontsize=11);a.set_ylabel('Events (%)',fontsize=13)
        d=climate[(climate.scenario==cal)&(climate.group=='All nodes')].set_index('category').loc[['Glacial','Intermediate','Interglacial']]
        obs=d.observed_mean_fraction.to_numpy()*100;exp=d.circular_shift_null_mean_fraction.to_numpy()*100
        b.bar(np.arange(3)-.18,obs,.34,color=['#2166AC','#BDBDBD','#D6604D'],label='Observed nodes')
        b.errorbar(np.arange(3)-.18,obs,yerr=d.observed_sd_fraction.to_numpy()*100,fmt='none',ecolor='black',capsize=3,lw=.8)
        b.bar(np.arange(3)+.18,exp,.34,color='white',edgecolor='#555555',label='Circular-shift expectation')
        b.errorbar(np.arange(3)+.18,exp,yerr=d.circular_shift_null_sd_fraction.to_numpy()*100,fmt='none',ecolor='black',capsize=3,lw=.8)
        b.set_xticks(range(3),['Glacial','Intermediate','Interglacial'],fontsize=12);b.set_ylabel('Nodes (%)',fontsize=13)
        b.text(0,58,'Holm '+r'$p$'+f' = {0.04488 if cal=="zhang" else 0.04628:.4f}',ha='center',fontsize=12)
        for ax in (a,b):
            ax.set_ylim(0,65);ax.spines[['top','right']].set_visible(False);ax.tick_params(axis='y',labelsize=12)
            ax.text(.5,1.02,cal.capitalize()+' calibration',transform=ax.transAxes,ha='center',fontsize=14,fontweight='bold')
    axes[0,1].legend(loc='upper right',bbox_to_anchor=(1,1.22),ncol=2,frameon=False,fontsize=11)
    fig.text(.018,.95,'a',fontsize=25,fontweight='bold');fig.text(.515,.95,'b',fontsize=25,fontweight='bold')
    fig.subplots_adjust(left=.06,right=.99,bottom=.1,top=.9,wspace=.18,hspace=.4)
    export(fig,'Fig4')

def read_wkb(data,pos=0):
    endian='<' if data[pos]==1 else '>'; pos+=1
    typ=struct.unpack_from(endian+'I',data,pos)[0];pos+=4
    base=typ%1000; dims=3 if 1000<=typ<3000 else 4 if typ>=3000 else 2
    if base==3:
        nr=struct.unpack_from(endian+'I',data,pos)[0];pos+=4;rings=[]
        for _ in range(nr):
            n=struct.unpack_from(endian+'I',data,pos)[0];pos+=4
            vals=struct.unpack_from(endian+'d'*(n*dims),data,pos);pos+=n*dims*8
            # Display-only vertex thinning retains every polygon/island and
            # each ring's closure, while keeping vector export bounded.
            stride=max(1,n//250)
            indices=list(range(0,n,stride))
            if indices[-1]!=n-1:indices.append(n-1)
            rings.append([(vals[j*dims],vals[j*dims+1]) for j in indices])
        return [rings],pos
    if base in (6,7):
        n=struct.unpack_from(endian+'I',data,pos)[0];pos+=4;polys=[]
        for _ in range(n):
            p,pos=read_wkb(data,pos);polys+=p
        return polys,pos
    raise ValueError(f'Unsupported geometry {typ}')

def geometry_rows():
    path=BASE/'17_herodotools/inputs/bioregions/biogeographic_regions.gpkg'
    with sqlite3.connect(path) as db:
        geomcol=db.execute("select column_name from gpkg_geometry_columns where table_name='bioregions'").fetchone()[0]
        rows=db.execute(f'SELECT region_id,"{geomcol}" from bioregions').fetchall()
    parsed=[]
    for name,blob in rows:
        env=(blob[3]>>1)&7;start=8+[0,32,48,48,64][env]
        polys,_=read_wkb(blob,start);parsed.append((name,polys))
    return parsed

def draw_map(ax,regions):
    ax.set_facecolor('#EAF4FA')
    for name,polys in geometry_rows():
        code,label,color,sampled=regions[name]
        for rings in polys:
            vertices=[];codes=[]
            for ring in rings:
                vertices+=ring;codes += [MPath.MOVETO]+[MPath.LINETO]*(len(ring)-2)+[MPath.CLOSEPOLY]
            ax.add_patch(PathPatch(MPath(vertices,codes),facecolor=color if sampled else 'white',edgecolor='#555555',lw=.25))
    positions={'taiwan':((121,23.4),(112,25)),'north_luzon':((120.8,18.1),(111,19)),
       'south_luzon':((123.3,13.9),(132,19)),'greater_negros_panay':((123,10.4),(135,12)),
       'mindoro':((120.6,12.5),(108,12)),'palawan':((118.2,9.4),(108,6)),
       'mindanao':((125.4,7.4),(136,6)),'borneo':((114.7,.7),(108,-1)),
       'java':((110.4,-7.3),(108,-13)),'sulawesi_moluccas_lesser_sunda':((122,-2.3),(130,-13)),
       'new_guinea_queensland':((140.8,-5),(151,-14))}
    for name,(xy,xytext) in positions.items():
        ax.annotate(regions[name][0],xy,xytext=xytext,fontsize=13,fontweight='bold',ha='center',va='center',arrowprops={'arrowstyle':'-','lw':.6},bbox={'facecolor':'white','edgecolor':'none','pad':1})
    ax.set(xlim=(104,158),ylim=(-21,28));ax.set_aspect('equal');ax.set_xticks([110,130,150]);ax.set_yticks([-20,0,20]);ax.tick_params(labelsize=10)

def tree_figure(cal,name):
    folder=BASE/f'19_biogeobears/unconstrained_29tip/{cal}/max_range_3'
    tree=Phylo.read(folder/'inputs/mcc_myr.newick','newick');tree.root.branch_length=0
    probs=pd.read_csv(HERE/f'revision_oct12/figure_inputs/{cal}_full_node_range_probabilities.tsv',sep='\t')
    lookup={frozenset(row.descendants.split(',')):row for row in probs.itertuples(index=False)}
    statecodes=list(probs.columns[2:])
    namespace={}
    for s in ast.parse((BASE/'scripts/98_plot_orchid_bioregions_vector_map.py').read_text()).body:
        if isinstance(s,ast.Assign):
            for t in s.targets:
                if isinstance(t,ast.Name) and t.id=='REGIONS': namespace[t.id]=ast.literal_eval(s.value)
    regions=namespace['REGIONS']; regioncolors={v[0]:v[2] for v in regions.values()}
    from matplotlib.colors import to_rgb,to_hex
    statecols=['#222222' if code=='_' else to_hex(np.mean([to_rgb(regioncolors[c]) for c in code.split('+')],axis=0)) for code in statecodes]
    meta=pd.read_csv(BASE/'17_herodotools/inputs/bioregions/tip_to_thesis_bioregion.tsv',sep='\t').set_index('tip')
    depths=tree.depths();height=max(depths[t] for t in tree.get_terminals());age={c:height-d for c,d in depths.items()}
    tips=tree.get_terminals();ys={t:i+1 for i,t in enumerate(tips)}
    def yy(c): return ys[c] if c.is_terminal() else np.mean([yy(k) for k in c.clades])
    fig=plt.figure(figsize=(14,12.8));ax=fig.add_axes([.08,.40,.82,.55])
    for c in tree.get_nonterminals():
        kids=c.clades;y=[yy(k) for k in kids]
        ax.plot([age[c],age[c]],[min(y),max(y)],color='#333333',lw=.9,zorder=1)
        for k in kids:ax.plot([age[c],age[k]],[yy(k),yy(k)],color='#333333',lw=.9,zorder=1)
        key=frozenset(t.name for t in c.get_terminals()); row=lookup[key]
        vals=np.array(list(row)[2:],dtype=float)
        vals=vals/vals.sum();da=DrawingArea(14,14,0,0);start=0
        for val,color in zip(vals,statecols):
            if val>0:da.add_artist(Wedge((7,7),6.8,start,start+360*val,facecolor=color,edgecolor='none'));start+=360*val
        ax.add_artist(AnnotationBbox(da,(age[c],yy(c)),frameon=False,pad=0,zorder=5))
    for t in tips:
        row=meta.loc[t.name];sp='PSA' if t.name=='MDA' else 'PAM' if row.lineage=='PAM' else 'PAP'
        ax.scatter(-height*.022,yy(t),marker='s',s=60,color=regions[row.region_id][2],edgecolor='black',lw=.4,clip_on=False)
        ax.text(-height*.045,yy(t),t.name,ha='left',va='center',fontsize=14,fontweight='bold',color=SP[sp])
    ax.set(xlim=(height*1.025,-height*.12),ylim=(.2,30));ax.axis('off')
    fig.text(.025,.965,'a',fontweight='bold',fontsize=24)
    # The left-bottom inset follows the author's supplied layout, occupying
    # blank space to the left of the younger southern clade.
    mapax=fig.add_axes([.055,.405,.265,.245]);draw_map(mapax,regions)
    fig.text(.035,.648,'b',fontweight='bold',fontsize=22)
    sea=pd.read_csv(folder/'sea_level_deboer2014_plot_data.tsv',sep='\t')
    sax=fig.add_axes([.08,.28,.715,.09]);sax.plot(sea.Ma,sea.sealev,color='#1769AA',lw=.6);sax.axhline(0,color='grey',ls='--',lw=.6)
    sax.set(xlim=(height,0),ylabel='Sea level (m)');sax.tick_params(axis='x',labelbottom=False);sax.spines[['top','right']].set_visible(False);sax.tick_params(labelsize=12)
    tax=fig.add_axes([.08,.19,.715,.065]);tax.set(xlim=(height,0),ylim=(0,2));tax.set_yticks([])
    periods=[(0,.0117,'Holocene','#FFF3B0'),(.0117,2.58,'Pleistocene','#B7E4C7'),(2.58,5.333,'Pliocene','#F4D35E')]
    stages=[(0,.0117,'Holocene','#FFF3B0'),(.0117,.129,'Late Pleist.','#CCEBC5'),(.129,.774,'Chibanian','#B3CDE3'),(.774,1.8,'Calabrian','#80B1D3'),(1.8,2.58,'Gelasian','#A8DADC'),(2.58,3.6,'Piacenzian','#F6BD60')]
    for y,bands in [(1,periods),(0,stages)]:
        for lo,hi,label,col in bands:
            if lo>=height:continue
            hi=min(hi,height);tax.add_patch(Rectangle((lo,y),hi-lo,1,facecolor=col,edgecolor='white'))
            if hi-lo>.13*height:tax.text((lo+hi)/2,y+.5,label,ha='center',va='center',fontsize=12)
            elif label=='Late Pleist.':tax.annotate(label,((lo+hi)/2,y+.5),xytext=(-.17,-.55),ha='center',fontsize=10,arrowprops={'arrowstyle':'-','lw':.6},annotation_clip=False)
            elif label in ('Pliocene','Piacenzian'):
                tax.annotate(label,((lo+hi)/2,y+.5),xytext=(height+.08,2.1 if y else -.55),ha='center',fontsize=10,arrowprops={'arrowstyle':'-','lw':.6},annotation_clip=False)
    tax.annotate('Holocene',(.006,1.5),xytext=(-.17,2.1),ha='center',fontsize=10,arrowprops={'arrowstyle':'-','lw':.6},annotation_clip=False)
    tax.set_xlabel('Time before present (Ma)',fontsize=14,labelpad=8)
    legend=fig.add_axes([.06,.015,.90,.12]);legend.axis('off');fig.text(.025,.145,'c',fontweight='bold',fontsize=22)
    maxprob=probs.iloc[:,2:].max().to_numpy(); entries=[(c,k) for c,k,m in zip(statecodes,statecols,maxprob) if c!='_' and ('+' not in c or m>=.01)]
    # Compact code-only legend; area names are supplied in the caption/Methods.
    for i,(code,color) in enumerate(entries):
        row,col=divmod(i,8);x=col/8;y=.76-row*.25
        legend.add_patch(Rectangle((x,y-.045),.016,.09,color=color,ec='black',lw=.3));legend.text(x+.022,y,code.replace('+',' + '),va='center',fontsize=12)
    for i,(sp,color) in enumerate(SP.items()):
        legend.text(.65+i*.105,1.02,sp,color=color,fontweight='bold',fontsize=13)
    export(fig,name)

def clean_pdf(path,remove_phrases=()):
    d=fitz.open(path)
    if not remove_phrases:return d
    for page in d:
        for block in page.get_text('blocks'):
            txt=block[4]
            if any(phrase.lower() in txt.lower() for phrase in remove_phrases):
                page.add_redact_annot(fitz.Rect(block[:4]),fill=(1,1,1))
        page.apply_redactions()
    return d

def compose(name,sources,horizontal=False):
    if len(sources)==1 and not sources[0][2] and Path(sources[0][1]).stat().st_size>30_000_000:
        import shutil
        for ext in ['.pdf','.png']:
            shutil.copy2(Path(sources[0][1]).with_suffix(ext),OUT/f'{name}{ext}')
        return
    docs=[clean_pdf(path,phrases) for _,path,phrases in sources]
    # Same-height comparable panels; preserve native vector content.
    clips=[]
    for d in docs:
        page=d[0]
        # Dense geographic vector maps are already tightly exported. Reading
        # every geometry into the PDF renderer merely to find white margins
        # is unnecessary and can exhaust memory on a login node.
        if d.name and Path(d.name).stat().st_size>30_000_000:
            clips.append(page.rect);continue
        pix=page.get_pixmap(matrix=fitz.Matrix(1,1),alpha=False)
        a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,pix.n)
        yy,xx=np.where(np.any(a[:,:,:3]<242,axis=2))
        clips.append(fitz.Rect(max(0,xx.min()-5),max(0,yy.min()-5),min(page.rect.width,xx.max()+6),min(page.rect.height,yy.max()+6)))
    width=1000.;gap=30.;margin=30.
    if horizontal:
        h=450.;ws=[h*c.width/c.height for c in clips]
        factor=(width-2*margin-gap*(len(docs)-1))/sum(ws);h*=factor;ws=[w*factor for w in ws]
        height=h+65;rects=[];x=margin
        for w in ws:rects.append(fitz.Rect(x,40,x+w,40+h));x+=w+gap
    else:
        ws=[width-2*margin]*len(docs);hs=[w*c.height/c.width for w,c in zip(ws,clips)]
        height=sum(hs)+2*margin+gap*(len(docs)-1);rects=[];y=margin
        for w,h in zip(ws,hs):rects.append(fitz.Rect(margin,y,margin+w,y+h));y+=h+gap
    out=fitz.open();page=out.new_page(width=width,height=height)
    for (label,_,_),d,clip,rect in zip(sources,docs,clips,rects):
        page.show_pdf_page(rect,d,0,clip=clip)
        if label:page.insert_text((rect.x0-20,rect.y0+8),label,fontsize=25,fontname='hebo')
    out.save(OUT/f'{name}.pdf',garbage=4,deflate=True)
    # Use source PNG for dense map previews; PDF composition stays vector.
    dense=len(sources)==1 and Path(sources[0][1]).stat().st_size>30_000_000
    if dense and Path(sources[0][1]).with_suffix('.png').exists():
        from PIL import Image
        with Image.open(Path(sources[0][1]).with_suffix('.png')) as im:
            im.convert('RGB').save(OUT/f'{name}.png')
    else:page.get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(OUT/f'{name}.png')
    (QADIR/f'{name}_layout.json').write_text(json.dumps({'figure':name,'horizontal':horizontal,'panel_rectangles_pt':[list(r) for r in rects],
      'exemptions':['Native PDFs have different aspect ratios; intentional unequal panel widths' if horizontal else 'Panels have native aspect ratios; intentional unequal heights']},indent=2))
    for d in docs:d.close()
    out.close()
    fitz.TOOLS.store_shrink(100)
    import gc;gc.collect()

if __name__=='__main__':
    summary_bars()
    if '--composites-only' not in sys.argv:
        for cal,name in [('givnish','Fig2'),('zhang','FigS10')]:tree_figure(cal,name)
    old=BASE/'results/rad_locus_statistics/plots'; bg=BASE/'19_biogeobears/unconstrained_29tip'
    compose('Fig1',[('a',BASE/'results/neighbornet/splitstree_170_individuals_neighbornet_species_colored_native_style.pdf',()),('b',BASE/'18_contemporary_migration/results/pooled_five_chains/figures/ba3_pooled_migration_curved_map.pdf',())],True)
    compose('Fig3',[('',bg/'givnish/max_range_3/modal_range_transition_maps/givnish_modal_ancestral_range_transitions_time_panels_species_psa_retention_loop.pdf',())])
    event_climate_figure()
    compose('Fig5',[('a',old/'rad_four_models_central25_dxy_fst_dxy_scatter.pdf',('Four−model classification','Allopatric selection requires')),('b',OUT/'summary_composition.pdf',())])
    compose('Fig6',[('',BASE/'19_local_genealogy/plots/pap_psa_all650_genealogy_comparison_main.pdf',('local−genealogy distributions','Balancing vs unclassified permutation'))])
    compose('FigS20',[('',OUT/'summary_prevalence.pdf',())])
    # Enlarge explicit assembly panel letters on the remaining supplements.
    for n in range(1,24):
        if n in (10,20):continue
        name=f'FigS{n}'
        source=OLD/f'{name}.pdf'
        if source.exists():
            compose(name,[('',source,())])
    print('Revised all manuscript figures in',OUT)
