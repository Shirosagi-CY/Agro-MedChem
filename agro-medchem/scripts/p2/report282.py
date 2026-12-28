"""Plots and report for sealed P2.8.2 previews. No physical data or trajectory operations."""
from pathlib import Path
import argparse,sys,tempfile,math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import analyze282 as a,surface282 as sf,prep281 as p,view282
from mw import save,require,sha,table
from poses import csvrows

INK='#132f49'
TEAL='#00786b'
SLATE='#4d667c'
AMBER='#c25d1a'
BG='#edf4f6'
COL=['#006f99','#c75921']
MEM={'R-Pyd':COL[0],'S-Pyd':COL[1]}


def style(font):
    if font:
        name=fm.FontProperties(fname=str(font)).get_name()
        if hasattr(fm.fontManager,'addfont'):
            fm.fontManager.addfont(str(font))
        else:
            fm.fontManager.ttflist.insert(0,fm.ttfFontProperty(fm.get_font(str(font))))
    else:
        available={f.name for f in fm.fontManager.ttflist}
        name=next((k for k in ('Microsoft YaHei','Noto Sans CJK SC','Noto Sans CJK JP','SimHei','WenQuanYi Zen Hei') if k in available),None)
    require(name,'Choose a CJK font using --font')
    plt.rcParams.update({'font.family':name,'font.size':9,'axes.unicode_minus':False,
        'figure.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'path','axes.spines.top':False,
        'axes.spines.right':False,'axes.edgecolor':'#b6c7d0','axes.labelcolor':INK,'text.color':INK,
        'xtick.color':SLATE,'ytick.color':SLATE,'xtick.labelsize':8,'ytick.labelsize':8,
        'axes.formatter.useoffset':False,'axes.linewidth':.7,'axes.titlepad':9,'axes.labelpad':4})
    return name


def col(rows,key):
    return np.array([float(r[key]) for r in rows])


def values(rows):
    return {k:col(rows,k) for k in rows[0]}


def num(x):
    if abs(x)<1.e-9:
        return '≈0' if x else '0'
    return '%.4f'%x if abs(x)>.0001 else '%.2g'%x


def join_area(root,doc,series,out):
    area=sf.verify(root)
    require(area['source']==doc['source'],'SASA and motion need the exact same P2.8.1 archive')
    data={}
    summary=[]
    convergence=[]
    for n,q in doc['members'].items():
        meta=area['members'][n]
        require(meta['task']==q['task'],'Wrong SASA task')
        rows=[v for v in csvrows(root/n/'sasa.csv') if doc['start_ps']<float(v['relative_ps'])<=doc['end_ps']]
        mask=(series[n]['row']%area['stride'])==0
        require(rows and len(rows)==mask.sum(),'SASA window has missing points or is empty')
        data[n]=values(rows)
        for k in a.META:
            require(np.array_equal(series[n][k][mask],data[n][k]),'SASA clock mismatch '+k)
        for k,v in data[n].items():
            if k not in a.META:
                summary.append(dict(member=n,metric=k,**a.stats(v)))
        raw=csvrows(root/n/'resolution.csv')
        for k in ('complex_nm2','ligand_bound_nm2','ligand_buried_pct','two_sided_nm2'):
            r={int(v['ndots']):{} for v in raw}
            for v in raw:
                r[int(v['ndots'])][v['relative_ps']]=float(v[k])
            for dots,b in sorted(r.items()):
                require(b.keys()==r[960].keys(),'Inconsistent resolution samples')
                convergence.append(dict(member=n,metric=k,ndots=dots,reference_ndots=960,archive_samples=len(b),
                    max_abs_error=max(abs(x-r[960][t]) for t,x in b.items())))
    table(out/'area-summary.csv',summary)
    table(out/'area-resolution.csv',convergence)
    return area,data


def caption(ax,title,unit=None):
    ax.set_title(title,loc='left',fontsize=11,color=INK)
    if unit:
        ax.set_ylabel(unit)
    from publication_axes import numeric_y
    numeric_y(ax)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))


def curve(ax,t,y,color,window,label,kind='-'):
    if len(t)<2:
        ax.scatter(t,y,color=color,label=label)
        return
    step=int(round(window/np.median(np.diff(t))))
    if step>1 and len(t)>=step*5:
        ax.plot(t,y,color=color,lw=.42,alpha=.23)
        start=np.arange(0,len(t),step)
        size=np.diff(np.r_[start,len(t)])
        t,y=[np.add.reduceat(z,start)/size for z in (t,y)]
    ax.plot(t,y,color=color,lw=1.15,linestyle=kind,label=label)


def trace(ax,data,keys,title,unit='Å',surface=False,zero=False):
    caption(ax,title,unit)
    for k,label,color,ls in keys:
        curve(ax,data['relative_ps']/1000,data[k],color,1.,label,ls)
    ax.margins(x=.005)
    if zero:
        low,high=ax.get_ylim()
        ax.set_ylim(-.025*max(1e-8,high),max(1e-8,high*1.17))
    ax.set_xlabel('生产相对时间 / ns')
    if len(keys)>1:
        ax.legend(fontsize=8,loc='upper right',ncol=len(keys),framealpha=.93,borderpad=.22)


class Book:
    def __init__(self,args,doc,folder):
        self.args=args
        self.folder=folder
        self.doc=doc
        self.names=list(doc['members'])
        self.q=doc['members']
        self.n=len(self.names)
        self.pages=[]
        self.series={n:values(csvrows(args.analysis/n/'timeseries.csv')) for n in self.names}
        self.ca={n:csvrows(args.analysis/n/'residues.csv') for n in self.names}
        self.lig={n:csvrows(args.analysis/n/'ligand.csv') for n in self.names}
        self.surf=None
        if args.surface:
            self.surf,self.area=join_area(args.surface,doc,self.series,folder)
        self.scale=view282.views(args.analysis,folder/'pymol',self.names,args.pymol_python)
        self.overview()

    def overview(self):
        rows=[]
        for n,q in self.q.items():
            for key,r in q['ca_rmsf'].items():
                rows.append(dict(member=n,group=key,**r))
        table(self.folder/'CA-means.csv',rows)
        byref=[]
        for n in self.names:
            for r in self.lig[n]:
                byref.append(dict(member=n,**r))
        table(self.folder/'ligand-crosswalk.csv',sorted(byref,key=lambda x:(int(x['reference_row']),x['member'])))
        table(self.folder/'metrics.csv',[dict(member=n,metric=k,**r) for n,q in self.q.items() for k,r in q['summary'].items()])

    def new(self,key,title,subtitle):
        fig=plt.figure(figsize=(11.7,8.3))
        self.fig=fig
        self.pages.append((key,title))
        fig.text(.062,.948,'3ABV    /    SDH   B + C + D       •       P2.8.2      /      '+str(len(self.pages)).zfill(2),color=TEAL,fontsize=10)
        fig.text(.945,.948,'合成轨迹预演    /    仅验证分析方法',ha='right',fontsize=10,color=AMBER)
        fig.text(.06,.887,title,fontsize=22)
        fig.text(.062,.844,subtitle,color=SLATE,fontsize=10)
        q=self.q[self.names[0]]
        fig.text(.062,.028,'模拟时间标签  %g–%g ps    /    每个体系 %s 帧    /    未执行能量最小化或动力学'%(q['first_ps'],q['last_ps'],format(q['count'],',')),fontsize=8,color=SLATE)
        fig.text(.945,.028,'  +  '.join(self.names),ha='right',fontsize=9,color=TEAL)
        return fig

    def grid(self,rows,cols,top=.763,bottom=.155,h=.59,w=.2):
        return self.fig.subplots(rows,cols,squeeze=False,gridspec_kw=dict(left=.095,right=.953,bottom=bottom,top=top,hspace=h,wspace=w))

    def note(self,s):
        self.fig.text(.062,.074,s,color=SLATE,fontsize=9)

    def finish(self):
        key=self.pages[-1][0]
        self.pdf.savefig(self.fig)
        self.fig.savefig(self.folder/(key+'.png'),dpi=300)
        self.fig.savefig(self.folder/(key+'.svg'))
        plt.close(self.fig)

    def summary(self):
        weights=['质量加权' if self.doc[v] else '等权' for v in ('fit_mass','rmsd_mass')]
        ref='生产起点' if self.doc['reference']=='production' else '自选固定参考'
        self.new('01-rmsd','配体内部形变与结合姿势要分开读',
            '参考为各自的%s。拟合%s，测量%s。浅线为原始值，深线为 1 ns 分块均值，短窗口直接显示原始值。'%(ref,*weights))
        axes=self.grid(2,self.n,top=.755,bottom=.36,h=.8)
        rows=[]
        for j,n in enumerate(self.names):
            s=self.series[n]
            trace(axes[0,j],s,[('protein_A','蛋白主链',COL[0],'-'),('ligand_internal_A','配体重原子',AMBER,'-')],n+'   /   各自拟合后的 RMSD',zero=True)
            trace(axes[1,j],s,[('ligand_pose_A','口袋参考',TEAL,'-'),('ligand_global_A','全蛋白参考',AMBER,'--')],n+'   /   配体姿势 RMSD',zero=True)
            r=self.q[n]['summary']
            rows.append([n]+[num(r[k+'_A']['mean'])+'  /  '+num(r[k+'_A']['last']) for k in ('protein','ligand_internal','ligand_pose','ligand_global','ligand_dock')])
        self.sync(axes)
        self.texttable(['均值 / 末帧  (Å)','主链内部','配体内部','配体 · 口袋参考','配体 · 全局参考','配体 · 原对接参考'],rows,.137,.123)
        self.note('各自拟合消除刚体平移和旋转。即使配体内部 RMSD 接近零，它仍可相对口袋移动。数值次序不代表结合强弱。')
        self.finish()

    def texttable(self,headers,rows,y,height):
        t=self.fig.add_axes([.063,y,.885,height])
        t.axis('off')
        tab=t.table(cellText=rows,colLabels=headers,cellLoc='center',bbox=[0,0,1,1])
        tab.auto_set_font_size(False)
        tab.set_fontsize(9)
        for (i,j),cell in tab.get_celld().items():
            cell.set_edgecolor('white')
            cell.set_facecolor(INK if not i else BG if i%2 else '#f5f8fa')
            cell.get_text().set_color('white' if not i else INK)

    def sync(self,axes):
        if self.n>1:
            for row in axes:
                lo=min(ax.get_ylim()[0] for ax in row)
                hi=max(ax.get_ylim()[1] for ax in row)
                for ax in row:
                    ax.set_ylim(lo,hi)

    def chains(self):
        self.new('02-subunits','各亚基在整体参考与局部参考下的运动',
            '两条曲线测量相同主链原子。全局拟合保留亚基相对移动，局部拟合显示亚基本身的形变。各值为 RMSD。')
        axes=self.grid(2,2,h=.58)
        for i,k in enumerate(['chain_B','chain_C','chain_D','pocket']):
            ax=axes.flat[i]
            name='固定口袋' if k=='pocket' else k[-1]+' 链'
            caption(ax,name+'   /   主链 RMSD','Å')
            for n in self.names:
                s=self.series[n]
                for align,label,color in [('global','全局',COL[0]),('local','局部',AMBER)]:
                    curve(ax,s['relative_ps']/1000,s[k+'_'+align+'_A'],color,1.,n[0]+' '+label,'-' if n[0]=='R' else '--')
            ax.margins(x=.005)
            ax.set_ylim(0,ax.get_ylim()[1]*1.18)
            ax.set_xlabel('生产相对时间 / ns')
            ax.legend(loc='upper right',framealpha=.95,ncol=2,fontsize=7)
        self.note('蓝色为全局拟合，橙色为局部拟合。深线为 1 ns 分块均值。R 与 S 曲线可能重叠。RMSD 差值不能直接换算为位移。')
        self.finish()

    def residues(self):
        self.new('03-rmsf','分链观察 479 个残基的 Cα 波动',
            '先拟合全蛋白主链，再计算每个 Cα 相对本窗口平均位置的 RMSF。点标记关键残基。')
        axes=self.grid(3,1,h=.72,bottom=.16)
        for ax,k,special in zip(axes.flat,'BCD',[173,46,91]):
            caption(ax,k+' 链    /    Cα RMSF','Å')
            for i,n in enumerate(self.names):
                r=[u for u in self.ca[n] if u['chain']==k]
                ids=col(r,'resid')
                for pos,block in enumerate(np.split(np.arange(len(r)),np.where(np.diff(ids)!=1)[0]+1)):
                    ax.plot(ids[block],col(r,'RMSF_A')[block],lw=1.15,color=MEM[n],ls='-' if not i else '--',label=n if not pos else None)
                for row in r:
                    rid=int(row['resid'])
                    if rid==special:
                        ax.scatter([rid],[float(row['RMSF_A'])],s=20,color=MEM[n],zorder=5)
                        if not i:
                            ax.text(rid,.93,row['residue']+str(rid),transform=ax.get_xaxis_transform(),fontsize=8,ha='center',va='top',color=TEAL)
            ax.set_ylim(0,self.scale*1.18)
            ax.margins(x=.01)
            ax.legend(loc='upper right',ncol=2,fontsize=8)
            ax.set_xlabel('3ABV 原残基号')
        self.note('同一纵轴范围。局部拟合见 residues.csv 的 chain_local_A，S 减 R 的逐位点差值见 delta-CA.csv。' if self.n==2 else '同一纵轴范围。局部拟合见 residues.csv 的 chain_local_A。')
        self.finish()

    def pocket(self):
        self.new('04-pocket','口袋残基和配体原子的局部波动',
            '上图显示固定口袋内的 Cα。下图按各成员自身重原子编号作图，取口袋拟合及配体自身拟合两种结果。')
        axes=self.grid(2,1,h=.68,bottom=.205)
        for j,n in enumerate(self.names):
            r=[v for v in self.ca[n] if int(v['in_pocket'])]
            lig=[v for v in self.lig[n] if v['element']!='H']
            labels=[[v['chain']+' '+v['residue']+v['resid'] for v in r],[v['atom'] for v in lig]]
            for i,(u,key1,key2) in enumerate([(r,'RMSF_A','pocket_fit_A'),(lig,'pocket_fit_A','ligand_fit_A')]):
                ax=axes[i,0]
                x=np.arange(len(u))
                if not j:
                    caption(ax,'口袋残基    /    Cα RMSF' if not i else '配体    /    重原子 RMSF','Å')
                    ax.set_xticks(x)
                    ax.set_xticklabels(labels[i],rotation=33,ha='right')
                for key,ls,lbl in [(key1,'-','全局' if not i else '口袋'),(key2,'--','口袋' if not i else '自身')]:
                    ax.plot(x,col(u,key),marker='o' if not j else 's',ms=4 if not j else 2.6,color=MEM[n],ls=ls,lw=1,label=n[0]+' '+lbl)
                ax.legend(ncol=self.n*2,fontsize=8,loc='upper right')
                ax.margins(y=.22,x=.015)
        mapping=[]
        for n in self.names:
            diff=['%s→%s'%(x['member_row'],x['reference_row']) for x in self.lig[n] if x['member_row']!=x['reference_row']]
            if diff:
                mapping.append(n+' 到 R 行  '+'、'.join(diff))
        self.note(('    '.join(mapping) if mapping else '当前成员采用原参考行。')+'    全部 42 个原子见 ligand-crosswalk.csv。')
        self.finish()

    def interactions(self):
        self.new('05-contacts','直接氢键与质量加权回转半径',
            'D···A ≤ %g Å，D–H···A ≥ %g°。每帧按供体与受体原子对去重。仅统计蛋白与配体之间的直接氢键。'%(self.doc['DA_A'],self.doc['DHA_deg']))
        axes=self.grid(2,2,bottom=.315,h=.76)
        ax=axes[0,0]
        caption(ax,'直接氢键数   /   逐帧','个 / 帧')
        site=axes[0,1]
        caption(site,'与 O16 形成氢键的帧占比','%')
        labels=['B · TRP173','C · ARG46','D · TYR91']
        rows=[]
        for i,n in enumerate(self.names):
            s=self.series[n]
            ax.plot(s['relative_ps']/1000,s['nHbond'],lw=1,alpha=.74,color=('#C16150','#51ADB2')[i],label=n,zorder=3-i)
            site.bar(np.arange(3)+(i-(self.n-1)/2)*.36,[100*s[k+'_O16'].mean() for k in ('B173','C46','D91')],width=.35,label=n,color=MEM[n])
            for j,k in enumerate(('Protein','LIG')):
                w=axes[1,j]
                y=s['Rg_'+k+'_A']
                curve(w,s['relative_ps']/1000,y,MEM[n],1.,n)
                caption(w,('蛋白' if not j else '配体')+'   /   含氢 Rg','Å')
                w.set_xlabel('生产相对时间 / ns')
                if float(np.ptp(y))<1e-8:
                    w.set_ylim(min(self.series[q]['Rg_'+k+'_A'].min() for q in self.names)-.03,max(self.series[q]['Rg_'+k+'_A'].max() for q in self.names)+.03)
            rows.append([n,num(s['nHbond'].mean())]+['%.4f'%s['Rg_'+k+'_A'].mean() for k in ('Protein','Chain_B','Chain_C','Chain_D','LIG','Protein_LIG')])
        ax.set_xlabel('生产相对时间 / ns')
        from matplotlib.ticker import MultipleLocator
        ax.yaxis.set_major_locator(MultipleLocator(1))
        ax.set_ylim(0,max(3,1+max(int(self.series[q]['nHbond'].max()) for q in self.names)))
        site.set_xticks(np.arange(3))
        site.set_xticklabels(labels)
        site.set_ylim(0,118)
        for ax in axes.flat:
            ax.legend(ncol=2,fontsize=8,loc='upper right')
        axes[1,0].margins(y=.22)
        self.texttable(['均值','氢键数','蛋白 Rg','B 链','C 链','D 链','配体','复合物'],rows,.128,.097)
        self.note('Rg 均以 Å 为单位，按各组自身质心计算。氢键个数是每帧均值，可超过 1。氢键出现频率本身不能度量结合强度。')
        self.finish()

    def sasa(self):
        self.new('06-sasa','配体的溶剂暴露和界面埋藏面积',
            '水探针 %g nm，每原子 %d 个采样点，每 %g ps 取一帧。浅色为原始值，深色为 1 ns 分块均值。'%(self.surf['probe_nm'],self.surf['ndots'],self.surf['interval_ps']))
        axes=self.grid(2,2,bottom=.316,h=.76)
        for ax,k,title in zip(axes.flat,['complex_nm2','ligand_bound_nm2','ligand_buried_pct','two_sided_nm2'],
                ['复合物总 SASA','结合态配体 SASA','配体埋藏比例','双侧埋藏面积']):
            caption(ax,title,'%' if k.endswith('pct') else 'nm²')
            for n in self.names:
                y=self.area[n]
                curve(ax,y['relative_ps']/1000,y[k],MEM[n],1.,n)
            ax.margins(y=.22)
            ax.legend(ncol=2,fontsize=8,loc='upper right')
            ax.set_xlabel('生产相对时间 / ns')
        rows=[[n]+[num(self.area[n][k].mean()) for k in ('complex_nm2','pocket_bound_nm2','ligand_alone_nm2',
                'ligand_bound_nm2','ligand_buried_pct','two_sided_nm2')] for n in self.names]
        self.texttable(['均值','复合物','口袋贡献','孤立配体','结合态配体','埋藏 %','双侧面积'],rows,.128,.097)
        self.note('双侧面积等于分离蛋白和配体的面积之和减去复合物面积。面积依赖点数和原子半径，采样对照见 area-resolution.csv。')
        self.finish()

    def pymol(self):
        self.new('07-structure','将 Cα 波动映射到蛋白质结构',
            '两种构型共用主链参考、观察方向和色标。每个残基按全局拟合后的 Cα RMSF 着色，配体按元素着色。' if self.n>1 else '生产起点结构按全局拟合后的 Cα RMSF 着色，配体按元素着色。')
        axes=self.grid(1,self.n,top=.765,bottom=.209,w=.02)
        for n,ax in zip(self.names,axes.flat):
            ax.imshow(plt.imread(self.folder/'pymol'/(n+'-rmsf.png')))
            ax.set_axis_off()
            ax.set_title(n,fontsize=13)
        bar=matplotlib.colorbar.ColorbarBase(self.fig.add_axes([.32,.16,.36,.021]),cmap=plt.cm.bwr,
            norm=matplotlib.colors.Normalize(0,self.scale),orientation='horizontal',ticks=np.linspace(0,self.scale,5))
        bar.set_label('Cα RMSF / Å')
        self.note('展示副本的 B 列按残基写入 RMSF，脚本使用未舍入值着色。原始受体、配体坐标与实验 B 因子保持不变。')
        self.finish()

    def delta(self):
        self.new('08-delta','同一残基的波动差值有多大',
            '逐个匹配原链号、残基号和残基名。纵轴为 S-Pyd 减 R-Pyd 的全局拟合 Cα RMSF，正值表示 S-Pyd 在该位点波动更大。')
        rows=csvrows(self.args.analysis/'delta-CA.csv')
        axes=self.grid(3,1,h=.72,bottom=.16)
        top=max(1.e-8,float(np.max(abs(col(rows,'S_minus_R_A')))))*1.15
        for ax,k in zip(axes.flat,'BCD'):
            r=[v for v in rows if v['chain']==k]
            caption(ax,k+' 链    /    S - R','Å')
            ids=col(r,'resid')
            y=col(r,'S_minus_R_A')
            ax.bar(ids,y,width=.88,color=[AMBER if v>0 else COL[0] for v in y])
            ax.set_ylim(-top,top)
            ax.ticklabel_format(style='sci',scilimits=(0,0),axis='y')
            ax.yaxis.get_offset_text().set_x(-.063)
            ax.margins(x=.008)
            ax.set_xlabel('3ABV 原残基号')
        self.note('此图只描述同一时间窗内的算术差。两条合成轨迹没有独立重复，不能据此判断显著性或比较结合强弱。')
        self.finish()

    def write(self):
        with PdfPages(self.folder/'P282-3ABV.pdf') as self.pdf:
            for method in (self.summary,self.chains,self.residues,self.pocket,self.interactions):
                method()
            if self.surf:
                self.sasa()
            if self.args.pymol_python:
                self.pymol()
            if self.n==2:
                self.delta()
        save(self.folder/'index.html','''<!doctype html><html lang="zh"><meta charset="utf-8">
<title>3ABV / 合成轨迹分析</title><style>body{font:16px sans-serif;color:#132f49;background:#edf4f6;max-width:1100px;margin:2em auto}img{width:100%;margin:12px 0}a{color:#006f79}section{margin:2em 0}</style>
<h1>3ABV　合成轨迹分析</h1><p>仅供方法验证　·　<a href="P282-3ABV.pdf">完整 PDF</a>　<a href="metrics.csv">统计表</a>　<a href="ligand-crosswalk.csv">原子对照</a></p>'''+
            ''.join('<section><a href="%s.svg">%s　/　SVG</a><img loading="lazy" alt="%s" src="%s.png"></section>'%(key,title,title,key) for key,title in self.pages)+'</html>')


def run(args):
    sources=[d for d in (args.analysis,args.surface) if d]
    p.fresh(args.out,*sources)
    digests=[sha(d/'manifest.json') for d in sources]
    doc=a.verify(args.analysis)
    font=style(args.font)
    with tempfile.TemporaryDirectory(dir=str(args.out.parent),prefix='plots282_') as tmp:
        out=Path(tmp)/'out'
        out.mkdir()
        book=Book(args,doc,out)
        book.write()
        require(all(p.seal(d) and sha(d/'manifest.json')==h for d,h in zip(sources,digests)),'Changed analysis')
        meta=p.w.r.minimize.publish(out,dict(schema='agro-282-figures-1',**p.FLAGS,inputs=digests,
            pages=[k for k,t in book.pages],members=book.names,font=font))
        require(p.seal(out)==meta,'Report archive validation failed')
        p.commit(out,args.out)
        print('SYNTHETIC ONLY',meta['pages'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    cli.add_argument('--analysis',required=True,type=Path)
    cli.add_argument('--surface',type=Path)
    cli.add_argument('--out',required=True,type=Path)
    cli.add_argument('--font',type=Path)
    cli.add_argument('--pymol-python',type=Path)
    run(cli.parse_args())
