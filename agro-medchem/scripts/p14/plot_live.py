"""Side-by-side registered pocket views and the complete Vina score distribution."""
from pathlib import Path
import argparse, csv, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def csvread(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def figure(base,poses,images,out):
    selection=json.loads((base/'selection.json').read_text(encoding='utf8'))
    allrows=csvread(base/'ranking.csv')
    geometry=csvread(base/'target_geometry.csv')
    out.mkdir(parents=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
    fig=plt.figure(figsize=(11,9),facecolor='white')
    ink='#142941'
    note='#476075'
    gold='#ab7004'
    fig.text(.055,.955,'3ABV    /    SDH    •    CHAINS B, C AND D',size=10,color=note,weight='bold')
    fig.text(.055,.908,'Binding poses selected by target hydrogen bonds',size=19,color=ink,weight='bold')
    fig.text(.055,.874,'Matched pocket views   ·   Vina 1.2.5   ·   3 seeds per ligand   ·   9 poses per seed',size=11,color=note)
    for j,(s,color) in enumerate(zip(selection['selected'],['#00786c','#bd4828'])):
        n=s['ligand']
        info=json.loads((poses/'md'/n/'pose.json').read_text(encoding='utf8'))
        if info['pose_id']!=s['pose_id'] or s['status']!='PASS' or s['key_hbonds']!=1:
            raise ValueError('Unexpected pose selection or missing hydrogen bond')
        x=.055+.46*j
        fig.text(x,.822,n,size=17,color=color,weight='bold')
        fig.text(x+.407,.822,f"{s['score_kcal_mol']:.3f} kcal/mol",ha='right',size=14,color=ink,weight='bold')
        fig.text(x,.794,s['pose_id']+'    /    seed '+str(s['seed']),size=10,color=note)
        a=fig.add_axes([x,.415,.409,.37])
        a.imshow(plt.imread(images/(n+'.png')))
        a.axis('off')
        for text,xy,xytext,c in [('Tyr91 · D',(384,576),(60,340),ink),('Trp173 · B',(937,796),(1372,674),ink),
                                ('O16',(670,500),(963,460),ink)]:
            a.annotate(text,xy,xytext=xytext,ha='left' if xytext[0]<800 else 'right',va='center',
                       color=c,size=10,weight='bold',bbox=dict(fc='white',ec='none',alpha=.9,pad=1),
                       arrowprops=dict(arrowstyle='-',color=c,lw=.85,shrinkB=5))
        bond=[r for r in geometry if r['pose_id']==s['pose_id'] and r['counted']=='True']
        if len(bond)!=1 or bond[0]['residue']!='B:173' or bond[0]['acceptor']!='O16':
            raise ValueError('Contact annotation does not match geometry')
        row=bond[0]
        fig.text(x,.388,f"Trp173 NE1 ··· O16    {float(row['DA_A']):.2f} Å     {float(row['DHA_deg']):.1f}°",
                 color=gold,weight='bold',size=11)
        fig.text(x,.357,f"Tyr91 OH ··· O16       {s['min_D:91_A']:.2f} Å     No hydrogen bond",color=note)
        rows=sorted([r for r in allrows if r['ligand']==n],key=lambda r:float(r['score_kcal_mol']))
        hits=[r for r in rows if r['status']=='PASS' and int(r['key_hbonds'])==1]
        passed=[r for r in rows if r['status']=='PASS']
        ax=fig.add_axes([x+.043,.158,.36,.12])
        for i,r in enumerate(rows):
            rejected=r['status']!='PASS'
            active=r['key_hbonds']=='1'
            ax.scatter(i+1,float(r['score_kcal_mol']),s=27 if rejected else 33,marker='x' if rejected else 'o',
                     facecolor='#8999ac' if rejected else color if active else 'white',
                     edgecolor=None if rejected else color if active else '#74879b',linewidth=1)
        ax.set(xlim=(0,28),xticks=[1,5,10,15,20,25,27],ylim=(-8.28,-5.95),yticks=[-8,-7.5,-7,-6.5,-6])
        ax.tick_params(length=0,labelsize=8,colors=note)
        from matplotlib.ticker import AutoMinorLocator
        ax.grid(False, which='both')
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(axis='y', which='major', length=4, width=1, direction='out')
        ax.tick_params(axis='y', which='minor', length=2, width=1, direction='out', colors=note)
        for name, spine in ax.spines.items():
            spine.set_visible(name in ('left','bottom'))
            spine.set_color(note)
        ax.set_ylabel('kcal/mol',size=9,color=note)
        ax.set_xlabel('Pose rank by Vina score',size=9,color=note)
        fig.text(x,.302,f'{len(hits)} poses with one target H-bond   /   {len(passed)} passed QC',color=ink,weight='bold')
    fig.text(.055,.072,'Filled circles   One H-bond        Open circles   No H-bond        Crosses   Outside the box',color=note,size=9)
    fig.text(.055,.041,'Dashed gold lines show accepted hydrogen bonds. A docking score alone cannot establish a difference in binding affinity.',
             color=note,size=9)
    for fmt in ['pdf','png']:
        fig.savefig(out/('docking.'+fmt),dpi=250)
    plt.close(fig)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--dock',type=Path,default=Path('live-dock'))
    cli.add_argument('--pose',type=Path,default=Path('live-pose'))
    cli.add_argument('--images',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args()
    figure(a.dock,a.pose,a.images,a.out)
