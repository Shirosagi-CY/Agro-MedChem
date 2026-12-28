"""Paired synthetic P2.8.4 report. Optional isolated PyMOL rendering with one shared view."""
import sys,os,argparse,tempfile,shutil
from pathlib import Path
if __name__=='__main__':
    for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ.setdefault(v,'3')
import numpy as np
import ensemble284 as e,prep281 as p,view284,report282 as art
from report282 import plt,matplotlib,INK,SLATE,TEAL,AMBER,MEM,caption,PdfPages
from mw import require,save,read,table,sha
from poses import csvrows

DIVERGE=matplotlib.colors.LinearSegmentedColormap.from_list('motion',['#174477','#4898ba','#f6f7f4','#ed995c','#9e2528'])
HEAT=matplotlib.colors.LinearSegmentedColormap.from_list('land',['#231643','#41438e','#177da1','#40b7ab','#dce455','#ffeaa5'])
HEAT.set_bad('#edf1f5')
CLUSTERS=['#116a91','#d57427','#168674','#80519f','#bb4663','#a78e2c','#556676','#5c8a4e','#b66a90','#82412d','#333e5a','#7e8084']


def row_label(s):
    return s['site'][0]+' '+s['residue'].title()+s['site'].split(':')[1]


def small_chunks(items,size):
    for k in range(0,len(items),size):
        yield items[k:k+size]


def colorbar(fig,mat,rect,label):
    bar=fig.colorbar(mat,cax=fig.add_axes(rect),orientation='horizontal')
    bar.set_label(label,fontsize=9)
    bar.outline.set_visible(False)


class Book(art.Book):
    def __init__(self,args,out,doc):
        self.args=args
        self.folder=out
        self.src=args.analysis
        self.doc=doc
        self.opts=doc['options']
        self.summary=doc['overview']
        self.q=doc['members']
        self.names=list(self.q)
        self.n=2
        self.pages=[]
        self.pdb=out/'pymol'
        self.records=csvrows(self.src/'representatives.csv')
        self.seq=csvrows(self.src/'residues.csv')
        self.reps={n:csvrows(self.src/n/'representatives.csv') for n in self.names}
        self.regions={n:csvrows(self.src/n/'regions.csv') for n in self.names}
        self.rows={n:csvrows(self.src/n/'projections.csv') for n in self.names}
        self.matrix={}
        self.fields={}
        for n in self.names:
            with np.load(self.src/n/'dccm.npz') as file:
                self.matrix[n]=file['correlations']
            for tag in ('pc','site'):
                with np.load(self.src/n/(tag+'-fel.npz')) as file:
                    self.fields[n,tag]={k:file[k] for k in file.files}
        self.x={n:art.col(s,'PC1_A') for n,s in self.rows.items()}
        self.y={n:art.col(s,'PC2_A') for n,s in self.rows.items()}
        self.colors=self.fields[self.names[0],'pc']['x_edges']
        self.fit={'backbone':'全主链','ca':'全蛋白 Cα','pocket':'口袋主链'}[self.opts['fit']]

    def new(self,key,title,subtitle):
        fig=super().new(key,title,subtitle)
        for txt in fig.texts:
            txt.set_text(txt.get_text().replace('P2.8.2','P2.8.4'))
        return fig

    def pca(self):
        s=self.summary
        self.new('01-pca','在同一坐标系中比较 R 与 S',
            '每帧按%s对齐至 R 的生产起点。两成员等量合并，用同一个均值和同一套 %d 个 Cα 的载荷投影。'%(self.fit,s['pca_atoms']))
        f=self.fig
        for pos,title,value in zip((.075,.371,.669),('PC1 解释率','PC2 解释率','总方差中来自两成员均值差异的比例'),
            ('%.6f%%'%s['PC1_pct'],'%.6f%%'%s['PC2_pct'],'%.2f%%'%s['between_pct'])):
            f.text(pos,.757,title,fontsize=10,color=SLATE)
            f.text(pos,.702,value,fontsize=18,color=TEAL)
        left,right=self.grid(1,2,top=.598,bottom=.29,w=.23)[0]
        caption(left,'共同主成分空间','PC2 / Å')
        caption(right,'PC1 的一维相对自由能剖面','相对值（kcal/mol）')
        for n in self.names:
            left.scatter(self.x[n],self.y[n],s=4,alpha=.55,color=MEM[n],lw=0,rasterized=True,label=n)
            rows=csvrows(self.src/n/'pc1-profile.csv')
            val=[float(v['delta_kcal']) if v['delta_kcal'] else np.nan for v in rows]
            right.plot((self.colors[:-1]+self.colors[1:])/2,val,color=MEM[n],marker='o',ms=3,lw=1.4,label=n)
        for ax in (left,right):
            ax.set_xlim(self.colors[0],self.colors[-1])
            ax.set_xlabel('PC1 / Å')
        left.ticklabel_format(style='sci',axis='y',scilimits=(-4,4))
        right.legend(loc='best',fontsize=9)
        f.text(.074,.19,'蓝色为 R-Pyd，橙色为 S-Pyd。各自的 PC1 剖面以最高频格为零点。两图的 PC1 分箱范围一致。',fontsize=10)
        if s['effectively_1D']:
            f.text(.074,.14,'合成蛋白主要沿一个方向形变。PC2 的振幅很小，二维散点的弯曲不能作为存在多个独立状态的证据。',color=AMBER,fontsize=10)
        self.note('各成员均值差异会进入共同方差。全部坐标来自合成溶质，图像用于检验分析方法。')
        self.finish()

    def fel(self,tag):
        pc=tag=='pc'
        title='主成分空间的低值区与代表帧' if pc else '关键距离空间的低值区与代表帧'
        o=self.opts
        self.new('02-pc-fel' if pc else '03-site-fel',title,
            '按 %g K 反演合成计数。共用 %d × %d 网格和色标，各自以最高频格为零。灰色为空格，白边圆点标记提取帧。'%(
             o['temperature_K'],o['bins'],o['bins']))
        mat=None
        high=max(.1,max(np.nanmax(self.fields[n,tag]['dG']) for n in self.names))
        lines=[]
        for j,n in enumerate(self.names):
            ax=self.fig.add_axes([.096+.462*j,.401,.383,.353])
            f=self.fields[n,tag]
            a,b=f['x_edges'],f['y_edges']
            mat=ax.imshow(f['dG'].T,origin='lower',aspect='auto',interpolation='nearest',
                extent=[a[0],a[-1],b[0],b[-1]],vmin=0,vmax=high,cmap=HEAT)
            ax.set_title(n,loc='left',color=MEM[n],fontsize=12)
            ax.set_xlabel('PC1 / Å' if pc else 'B Trp173 NE1 到 O16 / Å')
            ax.set_ylabel('PC2 / Å' if pc else 'D Tyr91 OH 到 O16 / Å')
            loc=[v for v in self.regions[n] if v['field']==tag]
            for v in loc:
                row=self.rows[n][int(v['index'])]
                pt=[float(row[k]) for k in (('PC1_A','PC2_A') if pc else ('B173_O16_A','D91_O16_A'))]
                ax.scatter(*pt,marker='o',s=48,facecolors='#db4333',edgecolors='white',lw=1.3,zorder=4)
                dx=9 if pt[0]<(a[0]+a[-1])/2 else -14
                dy=8 if pt[1]<(b[0]+b[-1])/2 else -12
                ax.annotate(str(v['region']),pt,xytext=(dx,dy),textcoords='offset points',fontsize=8,
                    bbox=dict(boxstyle='round,pad=.15',fc='white',ec='none',alpha=.88))
            first=loc[0]
            lines.append([n,str(int(np.count_nonzero(f['count']))),str(f['regions'].max()),'%.2f%%'%float(first['region_pct']),
                         first['row'],'%.2f'%(float(first['relative_ps'])/1000),first['cluster']])
        colorbar(self.fig,mat,[.356,.301,.31,.016],'相对值（kcal/mol）')
        self.texttable(['成员','有样本网格','低值区数','区域 1 占比','区域 1 帧号','时间 / ns','公共簇'],lines,.125,.095)
        self.note('低值区采用 ≤ %g kcal/mol 且每格至少 %d 帧的八邻域。每个成员单独编号。相对值不能相减得到结合自由能。'%(o['low_kcal'],o['min_hits']))
        self.finish()

    def block(self,ax,m,title,scale=1.):
        v=ax.imshow(m[:479,:479],origin='lower',interpolation='nearest',vmin=-scale,vmax=scale,cmap=DIVERGE)
        ax.set_title(title,loc='left',fontsize=11)
        ticks=[119,307.5,427.5]
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        names=[]
        for ch in 'BCD':
            sites=[r['site'].split(':')[1] for r in self.seq if r['site'][0]==ch]
            names.append(ch+' '+sites[0]+'–'+sites[-1])
        ax.set_xticklabels(names,fontsize=8)
        ax.set_yticklabels(names,fontsize=8,rotation=90,va='center')
        return v

    def dccm(self):
        self.new('04-dccm','蛋白残基的动态交叉相关矩阵',
            '各自减去对应原子的时间均值。红色表示同向，蓝色表示反向，白色表示接近零。黑线划分 B、C、D 亚基。')
        for j,n in enumerate(self.names):
            im=self.block(self.fig.add_axes([.085+.461*j,.312,.379,.448]),self.matrix[n],n)
        colorbar(self.fig,im,[.34,.24,.32,.014],'三维位移相关系数')
        data=csvrows(self.src/'chains.csv')
        self.texttable(['均值','B / B','B / C','B / D','C / C','C / D','D / D'],[[n]+['%.3f'%float(v['mean_correlation']) if v['mean_correlation'] else '—'
            for v in data if v['member']==n] for n in self.names],.099,.077)
        self.note('表中为各链对的平均值。链内排除对角线和重复原子对。合成的共同形变模式会影响相关性。')
        self.finish()

    def diff(self):
        self.new('05-coupling','两成员的相关差异和口袋运动',
            '左图为同一位置的 Cα 相关系数相减。右图比较各口袋 Cα 与配体全氢质量质心的位移相关系数。')
        diff=self.matrix[self.names[1]]-self.matrix[self.names[0]]
        maximum=max(.001,float(np.nanmax(abs(diff[:479,:479]))))
        im=self.block(self.fig.add_axes([.092,.31,.375,.431]),diff,'S-Pyd 减 R-Pyd',maximum)
        colorbar(self.fig,im,[.143,.218,.27,.018],'相关系数差值')
        ids=np.array([i for i,r in enumerate(self.seq) if int(r['pocket'])])
        ax=self.fig.add_axes([.62,.202,.30,.538])
        ax.set_title('配体质心与口袋残基',loc='left',fontsize=11)
        for j,n in enumerate(self.names):
            ax.barh(np.arange(len(ids))-.16+.32*j,self.matrix[n][ids,479],height=.32,label=n,color=MEM[n])
        ax.invert_yaxis()
        ax.set_yticks(np.arange(len(ids)))
        ax.set_yticklabels([row_label(self.seq[i]) for i in ids],fontsize=8)
        cap=max(.1,max(np.nanmax(abs(m[ids,479])) for m in self.matrix.values())*1.15)
        ax.set_xlim(-cap,cap)
        ax.set_xlabel('位移相关系数')
        ax.legend(fontsize=8,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.105),frameon=False)
        self.note('差值面板为单独色标。完整矩阵另含按 R 参考行对齐的配体 26 个重原子。相关性本身不能证明因果关系。')
        self.finish()

    def clusters(self):
        k=self.opts['clusters']
        self.new('06-clusters','统一聚类中心下的构象分布',
            '按未白化的前 %d 个共同 PC 联合聚类。颜色表示公共簇，白边点标示各成员在簇内的实际代表帧。'%self.opts['cluster_pcs'])
        axes=self.grid(2,2,top=.757,bottom=.158,h=.63,w=.245)
        rows={n:csvrows(self.src/n/'clusters.csv') for n in self.names}
        for j,n in enumerate(self.names):
            ax=axes[0,j]
            caption(ax,n+'   /   公共投影','PC2 / Å')
            color=[CLUSTERS[int(v['cluster'])-1] for v in self.rows[n]]
            ax.scatter(self.x[n],self.y[n],s=4,lw=0,c=color,rasterized=True)
            for v in self.reps[n]:
                if v['id'].startswith('cluster'):
                    ax.scatter(float(v['PC1_A']),float(v['PC2_A']),s=68,edgecolors='white',lw=1.2,
                        c=CLUSTERS[int(v['cluster'])-1],zorder=4)
            ax.set_xlim(self.colors[0],self.colors[-1])
            ax.set_xlabel('PC1 / Å')
        self.sync(axes[:1])
        bar,score=axes[1,:]
        caption(bar,'每个成员在各簇的帧占比','占比 / %')
        for j,n in enumerate(self.names):
            bar.bar(np.arange(1,k+1)+(j-.5)*.38,art.col(rows[n],'pct'),width=.38,label=n,color=MEM[n])
        bar.set_xticks(range(1,k+1))
        bar.set_xticklabels(['C%d'%i for i in range(1,k+1)])
        for i,t in enumerate(bar.get_xticklabels()):
            t.set_color(CLUSTERS[i])
        bar.set_ylim(0,bar.get_ylim()[1]*1.27)
        bar.legend(ncol=2,loc='upper center',frameon=False,fontsize=8)
        caption(score,'簇数敏感性   /   抽样轮廓系数','均值')
        trial=csvrows(self.src/'cluster-sensitivity.csv')
        score.plot(art.col(trial,'k'),art.col(trial,'mean_silhouette'),lw=1.5,c=SLATE,marker='o',ms=4)
        score.scatter([k],[float(v['mean_silhouette']) for v in trial if int(v['k'])==k],s=64,color=AMBER,zorder=3)
        score.set_xticks(art.col(trial,'k'))
        score.set_xlabel('联合聚类数 K')
        score.margins(y=.22)
        self.note('选用 K = %d，随机种子 %d。各成员空簇保持为空。轮廓系数只表示样本在所选空间的分隔程度。'%(k,self.opts['seed']))
        self.finish()

    def images(self):
        for tag,key,label in [('pc','07-pc-pocket','共同主成分'),('site','08-distance-pocket','关键距离')]:
            self.new(key,label+'表面的首个低值区代表帧',
                '同一蛋白质参考、视角和缩放。R 配体碳为蓝色，S 为橙色。紫色虚线标记 B173 NE1、D91 OH 到 O16 的距离。')
            rows=[]
            for j,n in enumerate(self.names):
                first=next(v for v in self.reps[n] if v['id']==tag+'-01')
                ax=self.fig.add_axes([.049+.462*j,.307,.439,.433])
                ax.imshow(plt.imread(self.pdb/(n[0]+'_'+tag+'_01.png')))
                ax.set_axis_off()
                ax.set_title('%s    /    第 %s 帧    /    %.2f ns'%(n,first['row'],float(first['relative_ps'])/1000),
                    fontsize=12,color=MEM[n])
                rows.append([n,first['row'],first['step'],first['cluster'],'%.3f'%float(first['B173_O16_A']),
                             '%.3f'%float(first['D91_O16_A'])])
            self.texttable(['成员','来源帧号','来源步号','公共簇','B173 距离 / Å','D91 距离 / Å'],rows,.146,.105)
            self.note('虚线只表示测量距离。模型隐藏氢以便阅读，PDB 与 SDF 保留所有氢。两个编号为 1 的区域未必处于同一构象。')
            self.finish()

    def sensitivity(self):
        fig=self.new('08-grid','分箱变化与首区代表帧叠合',
            '左图比较不同分箱下落入全部低值区的帧比例。右图叠合 PC 表面各自的首区代表帧。两者沿用共同参考，未再次单独拟合配体。')
        records=csvrows(self.src/'grid-sensitivity.csv')
        ax=fig.add_axes([.105,.347,.35,.38])
        caption(ax,'低值区占比的网格敏感性','全部低值区帧占比 / %')
        ticks=sorted(set(int(r['bins']) for r in records))
        rows=[]
        for n in self.names:
            for tag,label,style in [('pc','PC','-'),('site','距离','--')]:
                vals=[100*int(v['low_frames'])/self.q[n]['count'] for v in records if v['field']==tag and v['member']==n]
                ax.plot(ticks,vals,ls=style,marker='o' if tag=='pc' else 's',color=MEM[n],label=n[0]+' '+label)
                rows.append([n,label]+['%.2f%%'%v for v in vals])
        ax.set_xticks(ticks)
        ax.set_ylim(0,105)
        ax.legend(loc='lower left',fontsize=8,ncol=2,frameon=False)
        ax.set_xlabel('每轴分箱数')
        pic=fig.add_axes([.513,.311,.441,.449])
        pic.imshow(plt.imread(self.pdb/'overlay.png'))
        pic.set_axis_off()
        pic.set_title('R-Pyd 蓝色   /   S-Pyd 橙色',fontsize=11)
        self.texttable(['体系','投影']+[str(k)+' × '+str(k) for k in ticks],rows,.119,.133)
        self.note('使用同一相对值阈值与最低计数。分箱会影响区域划分及代表帧，图中差异不能解释为结合稳定性差异。')
        self.finish()

    def index(self):
        for page,batch in enumerate(small_chunks(self.records,18),1):
            self.new('09-frames-%02d'%page,'代表帧索引与来源',
                'pc 代表共同主成分面，site 代表关键距离面。cluster 为各成员在公共簇内到其他帧的距离之和最小的实有帧。')
            entries=[]
            for r in batch:
                entries.append([r['member'],r['id'],r['row'],'%.2f'%(float(r['relative_ps'])/1000),r['cluster'],
                    '%.3f'%float(r['pc_delta_kcal']),'%.3f'%float(r['site_delta_kcal'])])
            h=min(.58,.032*(len(entries)+1))
            self.texttable(['成员','标识','来源帧','时间 / ns','簇','PC 面相对值','距离面相对值'],entries,.775-h,h)
            self.fig.text(.063,.135,'相对值单位为 kcal/mol。簇代表没有低值约束。按成员目录下 representatives 中的同名文件取 PDB、SDF 和双精度 NPZ。',fontsize=9)
            self.note('H28、H29 的体系行分别为 7576、7577。S 的 R 参考行分别为 29、28。结构文件保持成员本地原子顺序。')
            self.finish()

    def write(self):
        spec=view284.build(self.src,self.pdb,self.args.pymol_python,self.args.render_all)
        with PdfPages(self.folder/'P284-3ABV.pdf') as self.pdf:
            self.pca()
            self.fel('pc')
            self.fel('site')
            self.dccm()
            self.diff()
            self.clusters()
            if self.args.pymol_python:
                self.images()
                self.sensitivity()
            self.index()
        for name in ('representatives','spectrum','grid-sensitivity','cluster-sensitivity','ligand-correlations','chains'):
            shutil.copyfile(self.src/(name+'.csv'),self.folder/(name+'.csv'))
        links=[]
        for row in spec:
            png='pymol/'+row['object']+'.png'
            file='pymol/'+row['pdb']
            img='<img loading="lazy" alt="%s" src="%s">'%(row['object'],png) if (self.folder/png).exists() else ''
            links.append('<article><a href="%s">%s · %.2f ns · PDB</a>%s</article>'%(file,row['object'],row['relative_ps']/1000,img))
        save(self.folder/'index.html','''<!doctype html><html lang="zh"><meta charset="utf-8">
<title>3ABV / 配对构象分析</title><style>body{font:16px sans-serif;color:#132f49;background:#edf4f6;max-width:1100px;margin:2em auto}img{width:100%;margin:12px 0}a{color:#006f79}section{margin:2em 0}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:20px}article{background:white;padding:10px}</style>
<h1>3ABV　构象分析预演</h1><p>合成溶质数据　·　<a href="P284-3ABV.pdf">完整 PDF</a>　<a href="representatives.csv">帧索引</a>　<a href="grid-sensitivity.csv">网格敏感性</a>　<a href="cluster-sensitivity.csv">簇数比较</a></p>'''+
            ''.join('<section><a href="%s.svg">%s　/　SVG</a><img loading="lazy" alt="%s" src="%s.png"></section>'%(key,title,title,key) for key,title in self.pages)+
            '<h2>同视角结构与展示 PDB</h2><main>'+''.join(links)+'</main></html>')


def run(args):
    p.fresh(args.out,args.analysis)
    digest=sha(args.analysis/'manifest.json')
    doc=e.verify(args.analysis)
    font=art.style(args.font)
    with tempfile.TemporaryDirectory(dir=str(args.out.parent),prefix='report284_') as wd:
        out=Path(wd)/'out'
        out.mkdir()
        book=Book(args,out,doc)
        book.write()
        require(p.seal(args.analysis)==doc and sha(args.analysis/'manifest.json')==digest,'Analysis changed')
        meta=p.w.r.minimize.publish(out,dict(schema='agro-284-report-1',**p.FLAGS,source=digest,
            pages=[k for k,t in book.pages],members=book.names,font=font,rendered=bool(args.pymol_python)))
        require(p.seal(out)==meta,'Unsealed report')
        p.commit(out,args.out)
        print('SYNTHETIC ONLY',meta['pages'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    cli.add_argument('--analysis',required=True,type=Path)
    cli.add_argument('--out',required=True,type=Path)
    cli.add_argument('--font',type=Path)
    cli.add_argument('--pymol-python',type=Path)
    cli.add_argument('--render-all',action='store_true')
    run(cli.parse_args())
