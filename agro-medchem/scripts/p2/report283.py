"""Paired R/S contact maps, event spans, distance plots and geometry diagnostics."""
from pathlib import Path
import argparse,tempfile,math,shutil
import numpy as np
import report282 as art,interact283 as it,contacts283 as g,prep281 as p
from report282 import plt,matplotlib,INK,SLATE,TEAL,AMBER,MEM,caption,PdfPages
from mw import save,read,require,sha,table
from poses import csvrows

CATS={'HB':'氢键','HP':'疏水','PF':'平行 π','PT':'边面 π','XB':'卤键'}
CM=matplotlib.colors.LinearSegmentedColormap.from_list('sea',['#f4f7fa','#b4e5d7','#46b1ab','#0a7487','#113551'])
DIFF=matplotlib.colors.LinearSegmentedColormap.from_list('delta',['#005f92','#f7f8f9','#bf501d'])


def chunks(items,size):
    for begin in range(0,len(items),size):
        yield items[begin:begin+size]


def image_bar(fig,cmap,low,high,label):
    cb=matplotlib.colorbar.ColorbarBase(fig.add_axes([.325,.145,.37,.015]),cmap=cmap,
        norm=matplotlib.colors.Normalize(low,high),orientation='horizontal',ticks=np.linspace(low,high,5))
    cb.set_label(label,fontsize=9)
    cb.outline.set_visible(False)


def show(v):
    return '·' if v==0 else ('%.2f'%v).rstrip('0').rstrip('.') if abs(v)>=.01 else '%.2g'%v


def dist(ax,x,y,col,label,block):
    ax.plot(x,y,color=col,alpha=.27,lw=.5)
    if len(x)>=4*block:
        i=np.arange(0,len(y),block)
        count=np.diff(np.r_[i,len(y)])
        x,y=np.add.reduceat(x,i)/count,np.add.reduceat(y,i)/count
    ax.plot(x,y,color=col,lw=1.15,label=label)


class Book(art.Book):
    def new(self,key,title,subtitle):
        fig=super().new(key,title,subtitle)
        for t in fig.texts:
            t.set_text(t.get_text().replace('P2.8.2','P2.8.3'))
        return fig

    def __init__(self,args,doc,folder):
        self.args=args
        self.src=args.analysis
        self.doc=doc
        self.st=doc['settings']
        self.cfg=self.st['geometry']
        self.folder=folder
        self.q={n:dict(v,first_ps=v['first']['relative_ps'],last_ps=v['last']['relative_ps']) for n,v in doc['members'].items()}
        self.names=list(self.q)
        self.n=len(self.names)
        self.pages=[]
        self.comp=csvrows(self.src/'comparison.csv')
        self.sites=[r['site'] for r in self.comp]
        self.labels={r['site']:r['site'][0]+'  '+r['residue'].title()+r['site'].split(':')[1] for r in self.comp}
        self.visible=[i for i,r in enumerate(self.comp) if int(r['in_pocket']) or int(r['selected'])
            or any(float(r[n[0]+'_ANY']) for n in self.names)]
        self.catalog={n:read(self.src/n/'features.json') for n in self.names}
        self.fp={}
        self.timeline={}
        self.frames=self.q[self.names[0]]['count']
        self.block=self.st['block_frames']
        self.interval=self.st['interval_ps']
        self.ps=self.block*self.interval
        self.start=np.arange(0,self.frames,self.block)
        self.size=np.diff(np.r_[self.start,self.frames])
        for n in self.names:
            with np.load(self.src/n/'fingerprints.npz') as f:
                self.fp[n]=f['masks']
                self.time=f['relative_ps']/1000
            self.timeline[n]=list(it.gzrows(self.src/n/'distances.csv.gz'))
            require(len(self.timeline[n])==self.frames,'Incomplete distances')
        self.lo=(self.time[0]-self.interval/1000)
        self.hi=self.time[-1]
        self.edges=np.r_[self.time[self.start]-self.interval/1000,self.hi]

    def heat(self,delta=False):
        if delta and self.n==1:
            return
        wanted=self.visible
        if delta:
            wanted=[i for i in wanted if any(float(self.comp[i]['delta_pp_'+k]) for k in CATS)] or wanted
        for page,idx in enumerate(chunks(wanted,21),1):
            tag='delta' if delta else 'occupancy'
            title='哪些残基的接触频率不同' if delta else '口袋残基与配体的相互作用占有率'
            subtitle='按同一残基计算 S 减 R。正值表示 S 的占有率较高，负值表示 R 较高。仅列有差异的行。' if delta else (
                '列出固定口袋、指定残基和口袋外命中位点。同一类型在同一残基每帧最多计一次。平行 π 和边面 π 分列。')
            fig=self.new('%s-%02d'%(tag,page),title,subtitle)
            columns=['delta_pp_'] if delta else [n[0]+'_' for n in self.names]
            if delta:
                axes=[fig.add_axes([.28,.202,.49,.54])]
            elif self.n==1:
                axes=[fig.add_axes([.26,.202,.52,.54])]
            else:
                axes=[fig.add_axes([x,.202,.35,.54]) for x in (.135,.595)]
            for ax,pre in zip(axes,columns):
                data=np.array([[float(self.comp[i][pre+k]) for k in CATS] for i in idx])
                ax.imshow(data,cmap=DIFF if delta else CM,aspect='auto',interpolation='nearest',
                          vmin=-100 if delta else 0,vmax=100)
                ax.set_yticks(range(len(idx)))
                ax.set_yticklabels([self.labels[self.sites[i]] for i in idx],fontsize=8.5)
                ax.set_xticks(range(len(CATS)))
                ax.set_xticklabels(list(CATS.values()),fontsize=9)
                ax.xaxis.tick_top()
                ax.tick_params(length=0,pad=5)
                ax.set_title('S-Pyd   −   R-Pyd' if delta else pre[0]+'-Pyd',color=TEAL,fontsize=13,pad=26)
                for i,line in enumerate(data):
                    for j,v in enumerate(line):
                        ax.text(j,i,show(v),ha='center',va='center',fontsize=8.2,
                            color='white' if abs(v)>=62 else '#98acbc' if not v else INK)
                ax.set_xticks(np.arange(-.5,len(CATS)),minor=True)
                ax.set_yticks(np.arange(-.5,len(idx)),minor=True)
                ax.grid(False,which='both')
                ax.tick_params(which='minor',length=0)
                for sp in ax.spines.values():
                    sp.set_visible(False)
            image_bar(fig,DIFF if delta else CM,-100 if delta else 0,100,'S − R  /  百分点' if delta else '命中帧占比  /  %')
            self.note('点号表示零。每个格子按原始命中统计，不把容许间断的氢键片段填回占有率。全部 479 个残基保留在数据表。')
            self.finish()

    def blockmap(self):
        selected=[(k,i) for k in CATS for i in self.visible if any(
            int(float(self.comp[i][n[0]+'_'+k])>0) for n in self.names)]
        if not selected:
            selected=[('HB',i) for i in self.visible]
        for page,subset in enumerate(chunks(selected,20),1):
            fig=self.new('time-%02d'%page,'各类接触在采样窗口内如何变化',
                '每格为相邻 %g ps 内的命中百分比。末块按实际帧数统计。横轴使用生产相对时间，两个体系独立计数。'%self.ps)
            label=[CATS[k]+'   '+self.labels[self.sites[i]] for k,i in subset]
            for j,n in enumerate(self.names):
                ax=fig.add_axes([.178+j*.407,.245,.366 if self.n==2 else .746,.49])
                grid=np.array([np.add.reduceat(((self.fp[n][:,i]&g.BITS[k])!=0).astype(float),self.start)*100/self.size for k,i in subset])
                ax.pcolormesh(self.edges,np.arange(len(subset)+1),grid,cmap=CM,vmin=0,vmax=100,edgecolors='face',linewidth=.16)
                ax.set_ylim(len(subset),0)
                ax.set_xlim(self.lo,self.hi)
                ax.set_yticks(np.arange(len(subset))+.5)
                ax.set_yticklabels(label if not j else ['']*len(label),fontsize=8.3)
                ax.tick_params(axis='y',length=0)
                ax.set_xlabel('生产相对时间 / ns')
                ax.set_title(n,fontsize=13,color=TEAL)
            image_bar(fig,CM,0,100,'块内占有率  /  %')
            self.note('两体系按相同残基与类别对齐。仅列至少一个成员命中的行。若全程无命中，显示氢键空白对照。')
            self.finish()

    def hydrogen(self):
        records=[]
        for n in self.names:
            curves=csvrows(self.src/n/'survival.csv')
            for r in csvrows(self.src/n/'lifetimes.csv'):
                if r['mode']=='strict' and r['level']=='DA':
                    subset=[v for v in curves if v['level']=='DA' and all(r[k]==v[k] for k in ('donor_row','acceptor_row'))]
                    records.append((n,r,subset))
        for page,subset in enumerate(chunks(records,5) if records else [[]],1):
            fig=self.new('hydrogen-%02d'%page,'直接氢键的连续片段与再接触',
                '供受体对按原子身份跟踪。D···A ≤ %g Å，D–H···A ≥ %g°。每隔 %g ps 才观察一次，无法分辨采样间隔内的短暂断裂。'%(
                  self.st['DA_A'],self.st['DHA_deg'],self.interval))
            axes=self.grid(1,2,top=.719,bottom=.425,w=.2)[0]
            for ax,title in zip(axes,['严格连续   /   中间各帧均命中','端点再命中   /   允许中间断开']):
                caption(ax,title,'条件概率')
                ax.set_ylim(-.035,1.075)
                ax.set_xlabel('滞后时间 / ps')
            lines=[]
            handles=[]
            for j,(n,r,data) in enumerate(subset):
                name=n[0]+'  '+self.labels[r['site']]+'  '+r['donor']+'–'+r['acceptor']
                color=[art.COL[0],art.COL[1],TEAL,'#9c558a','#654327'][j]
                for ax,k in zip(axes,['survival','endpoint_probability']):
                    pts=[(float(u['lag_ps']),float(u[k])) for u in data if u['mode']=='strict' and u[k]]
                    line,=ax.plot(*zip(*pts),lw=1.6,color=color,label=name,marker='.' if len(pts)<4 else None)
                    if k=='survival':
                        handles.append(line)
                complete=r['mean_complete_span_ps']
                status=['无','左端','右端','两端'][int(r['left_censored'])+2*int(r['right_censored'])]
                lines.append([n[0]+'  '+r['site'],r['donor']+'–'+r['acceptor'],r['occupancy_pct']+'%',r['episodes'],
                    r['complete'],status,'%.2f'%float(complete) if complete else '不可估计','%g'%float(r['max_span_ps'])])
            if records:
                fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,.823),ncol=min(3,len(handles)),frameon=False,fontsize=9)
                self.texttable(['成员 / 位点','供体–受体','占有率','严格片段','完整片段','窗口截断','完整均值 ps','最长跨度 ps'],lines,.163,.145)
            else:
                fig.text(.5,.25,'当前窗口没有直接氢键，寿命不可估计。',ha='center')
            fig.text(.065,.115,'片段跨度按末次减首次命中计算。均值只包括两端均未截断的片段。全窗命中只能给出可见跨度的下限。',fontsize=9)
            self.note('允许短中断的结果单列于 lifetimes.csv。曲线只统计具有相应滞后观测的命中起点。没有可用起点时留空。')
            self.finish()

    def distances(self):
        panels=[(k+'|nearest',self.labels[k]+'   /   最近重原子') if not j else
                (k+'|donor-O16',self.labels[k]+'   /   供体到 O16') for k in it.mo.KEYS for j in range(2)]
        panels.extend((key,key.replace('|nearest','   /   最近重原子').replace('|O16','   /   到 O16'))
            for key in self.catalog[self.names[0]]['distances'] if key.split('|')[0] not in it.mo.KEYS)
        for page,items in enumerate(chunks(panels,6),1):
            fig=self.new('distance-%02d'%page,'关键位点到配体的距离' if page==1 else '补充位点与指定原子对距离',
                '浅色为原始值。深线为 %g ps 分块均值，短窗口显示原始值。图例列出全窗口算术平均值，单位 Å。'%self.ps)
            axes=self.grid(max(1,math.ceil(len(items)/2)),2,top=.77,bottom=.15,h=.82,w=.2)
            for ax in axes.flat[len(items):]:
                ax.set_axis_off()
            for ax,(key,label) in zip(axes.flat,items):
                caption(ax,label,'距离 / Å')
                for n in self.names:
                    vals=art.col(self.timeline[n],key+'_A')
                    dist(ax,self.time,vals,MEM[n],'%s   %.3f'%(n[0],vals.mean()),self.block)
                ax.set_xlim(self.lo,self.hi)
                lo,hi=ax.get_ylim()
                ax.set_ylim(lo,hi+(hi-lo)*.3)
                ax.legend(loc='upper right',fontsize=8,ncol=2,frameon=False)
                ax.set_xlabel('生产相对时间 / ns')
            if page>1 and len(items)%2:
                extra=axes.flat[len(items)]
                extra.text(.02,.69,'按原子编号核对',color=TEAL,fontsize=11)
                extra.text(.02,.39,'H28、H29 的体系行分别为 7576、7577，均连接 C9。',color=INK,fontsize=9)
                extra.text(.02,.1,'S 到 R 的参考行依次为 29、28。距离计算保持成员本地顺序。',color=SLATE,fontsize=9)
            self.note('B173 取 NE1，C46 取 NE、NH1、NH2 中最近者，D91 取 OH。仅凭距离不足以判定氢键或卤键。')
            self.finish()

    def geometry(self):
        fig=self.new('geometry','芳环与卤键的距离和方向筛选',
            '灰色为未通过完整判据的候选，彩色为通过的候选。每点是一帧内的一对几何特征。')
        axes=self.grid(2,self.n,top=.76,bottom=.199,h=.68,w=.22)
        cfg=self.cfg
        results=[]
        for j,n in enumerate(self.names):
            pi=[]
            xb=[]
            nearest={}
            all_close=set()
            all_angle=set()
            all_pass=set()
            for r in it.gzrows(self.src/n/'contacts.csv.gz'):
                kind=r['kind']
                if kind in ('HB','HP'):
                    continue
                group=xb if kind=='XB' else pi
                d=float(r['distance_A'])
                v=float(r['angle_deg'])
                group.append((d,v,int(r['hit'])))
                if kind=='XB' and r['ligand'].split('+')[-1]=='7571':
                    i=int(r['row'])
                    if d<=cfg['xb_A']:
                        all_close.add(i)
                        if v>=cfg['cxa_deg']:
                            all_angle.add(i)
                    if int(r['hit']):
                        all_pass.add(i)
                    if i not in nearest or d<nearest[i][0]:
                        nearest[i]=(d,v,int(r['hit']))
            require(len(nearest)==self.frames,'Missing Cl23 evidence')
            z=np.array(list(nearest.values()))
            close=z[:,0]<=cfg['xb_A']
            results.append(dict(member=n,Cl23_row=7571,nearest_closest_A=float(z[:,0].min()),
                mean_nearest_A=float(z[:,0].mean()),within_distance=int(close.sum()),
                within_distance_and_CXA=int((close&(z[:,1]>=cfg['cxa_deg'])).sum()),
                passes_all_nearest=int(z[:,2].sum()),valid=len(z),
                full_distance_frames=len(all_close),full_distance_CXA_frames=len(all_angle),
                full_pass_frames=len(all_pass),full_occupancy_pct=100*len(all_pass)/len(z),
                missed_using_nearest=len(all_pass)-int(z[:,2].sum()),
                max_CXA_within_distance=float(z[close,1].max()) if close.any() else ''))
            for ax,title,data,unit in zip(axes[:,j],['π–π 芳环','C–Cl···A'],[pi,xb],['环平面夹角 / °','C–Cl···A 角 / °']):
                caption(ax,n+'    /    '+title,'环心距 / Å' if data is pi else 'Cl···A 距离 / Å')
                vals=np.array(data)
                for yes,col in [(0,'#a9bbc5'),(1,MEM[n])]:
                    pts=vals[vals[:,2]==yes]
                    if len(pts):
                        ax.scatter(pts[:,1],pts[:,0],s=3,c=col,alpha=.6,lw=0,rasterized=True)
                ax.set_xlabel(unit)
                if data is pi:
                    ax.set_xlim(0,90)
                    ax.set_ylim(max(0,min(vals[:,0].min(),cfg['face_A'])-.5),max(cfg['edge_A'],vals[:,0].max())+.35)
                else:
                    ax.set_xlim(0,180)
                    ax.set_ylim(max(0,min(cfg['xb_A'],vals[:,0].min())-.5),max(cfg['xb_A'],vals[:,0].max())+.35)
        self.sync(axes)
        screen='     '.join('%s   %d / %d'%(r['member'],r['passes_all_nearest'],r['full_pass_frames']) for r in results)
        fig.text(.062,.137,'Cl23 满足全部条件的帧数（只检查最近受体 / 检查全部受体）     '+screen,color=TEAL,fontsize=9)
        table(self.folder/'Cl23-screen.csv',results)
        fig.text(.062,.106,'芳环还要求环心连线方向、侧向偏移与最近原子距离合格。卤键还要求受体侧夹角在 %g° 到 %g° 之间。'%(cfg['xay_low'],cfg['xay_high']),fontsize=9)
        self.note('每帧保留距离阈值内候选及各配体环、各氯的最近候选。近距离或单一角度均不能独立确认相互作用。')
        self.finish()

    def write(self):
        with PdfPages(self.folder/'P283-3ABV.pdf') as self.pdf:
            self.heat()
            self.blockmap()
            self.hydrogen()
            self.distances()
            self.geometry()
            self.heat(delta=True)
        shutil.copyfile(self.src/'comparison.csv',self.folder/'comparison.csv')
        for n in self.names:
            for f in ('lifetimes','pairs','distance-summary'):
                shutil.copyfile(self.src/n/(f+'.csv'),self.folder/(n+'-'+f+'.csv'))
        save(self.folder/'index.html','''<!doctype html><html lang="zh"><meta charset="utf-8">
<title>3ABV / 动态相互作用</title><style>body{font:16px sans-serif;color:#132f49;background:#edf4f6;max-width:1100px;margin:2em auto}img{width:100%;margin:12px 0}a{color:#006f79}section{margin:2em 0}</style>
<h1>3ABV　动态相互作用预演</h1><p>仅验证分析方法　·　<a href="P283-3ABV.pdf">完整报告</a>　<a href="comparison.csv">残基占有率</a>　<a href="Cl23-screen.csv">Cl23 几何筛查</a></p>'''+
            ''.join('<p>%s　'%n+'　'.join('<a href="%s-%s.csv">%s</a>'%(n,k,v) for k,v in [('lifetimes','氢键片段'),('pairs','接触原子对'),('distance-summary','距离统计')])+'</p>' for n in self.names)+
            ''.join('<section><a href="%s.svg">%s　/　SVG</a><img loading="lazy" alt="%s" src="%s.png"></section>'%(key,title,title,key) for key,title in self.pages)+'</html>')


def run(args):
    p.fresh(args.out,args.analysis)
    digest=sha(args.analysis/'manifest.json')
    doc=it.verify(args.analysis)
    font=art.style(args.font)
    with tempfile.TemporaryDirectory(dir=str(args.out.parent),prefix='report283_') as wd:
        out=Path(wd)/'out'
        out.mkdir()
        book=Book(args,doc,out)
        book.write()
        require(p.seal(args.analysis)==doc and sha(args.analysis/'manifest.json')==digest,'Input changed')
        meta=p.w.r.minimize.publish(out,dict(schema='agro-283-report-1',**p.FLAGS,source=digest,
            pages=[k for k,t in book.pages],members=book.names,font=font))
        require(p.seal(out)==meta,'Report archive verification failed')
        p.commit(out,args.out)
        print('SYNTHETIC ONLY',meta['pages'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    cli.add_argument('--analysis',required=True,type=Path)
    cli.add_argument('--out',required=True,type=Path)
    cli.add_argument('--font',type=Path)
    run(cli.parse_args())
