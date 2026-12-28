"""ReportLab vector panels for the sealed P2.6.4 preview, with matched R/S axes."""
from pathlib import Path
import math
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas
from mw import require

W,H=A4
L,R=34,W-34
INK='#123047'
MUTED='#425D70'
TEAL='#006E68'
BLUE='#0065AB'
RED='#B34512'
PALE='#ECF6F3'
GRID='#D6E2E8'
NAMES=('R-Pyd','S-Pyd')
ROUTE={'simple':'两段简化','standard':'四阶段'}
def font(name,path,extra):
    candidates=[Path(path)] if path else [Path(x) for x in extra]
    for f in candidates:
        if f.is_file():
            font=TTFont(name,str(f))
            require(all(ord(c) in font.face.charToGlyph for c in '平衡原子氢模拟温度检查'),'Font needs Chinese glyphs')
            pdfmetrics.registerFont(font)
            return str(f)
    raise ValueError('Specify a Chinese TrueType font with --font')


class Page:
    def __init__(self,file,args):
        regular=font('Reg',args.font,['C:/Windows/Fonts/msyh.ttc','/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc',
                '/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf'])
        font('Bold',args.font_bold,([regular] if args.font else ['C:/Windows/Fonts/msyhbd.ttc',regular]))
        self.c=Canvas(str(file),pagesize=A4,pageCompression=1,invariant=1)
        self.c.setTitle('3ABV · R-Pyd / S-Pyd | 平衡预演验收与交接')
        self.c.setAuthor('agro-medchem   /   P2.6.4')
        self.count=0
        self.figures=[]
    def text(self,x,y,s,size=9,color=INK,b=False,align='left',limit=None):
        c=self.c
        face='Bold' if b else 'Reg'
        s=str(s)
        if limit:
            size=min(size,size*limit/max(.1,pdfmetrics.stringWidth(s,face,size)))
        c.setFont(face,size)
        c.setFillColor(HexColor(color))
        {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,H-y,s)
    def rect(self,x,y,w,h,color):
        self.c.setFillColor(HexColor(color))
        self.c.rect(x,H-y-h,w,h,fill=1,stroke=0)
    def line(self,x,y,r,t,color=GRID,width=.6,dash=()):
        self.c.setDash(list(dash))
        self.c.setStrokeColor(HexColor(color))
        self.c.setLineWidth(width)
        self.c.line(x,H-y,r,H-t)
        self.c.setDash()
    def y_ticks(self,x,marks):
        for i,y in enumerate(marks):
            self.line(x-4,y,x,y,MUTED,1)
            if i:
                mid=(marks[i-1]+y)/2
                self.line(x-2,mid,x,mid,MUTED,1)
    def header(self,title,right):
        if self.count:
            self.c.showPage()
        self.count+=1
        k='p'+str(self.count)
        self.c.bookmarkPage(k)
        self.c.addOutlineEntry(title+'   /   '+right,k)
        self.rect(L,30,4,11,TEAL)
        self.text(L+11,39,'3ABV    /    SDH   B · C · D        +        R-Pyd    &    S-Pyd',8.7,TEAL,True)
        self.text(R,39,right,9,MUTED,True,'right',220)
        self.text(L,77,title,21,INK,True)
        self.line(L,796,R,796)
        self.text(L,813,'P2.6.4     /     合成数据预演     ·     实际积分 0 步     ·     禁止用于生产模拟',8.5,RED,True)
        self.text(R,813,'%02d'%self.count,9,INK,True,'right')
    def head(self,y,s):
        self.text(L,y,s,12,TEAL,True)
    def notes(self,y,lines,step=16):
        for s in lines:
            self.text(L,y,s,9,MUTED,limit=R-L)
            y+=step
        return y
    def table(self,y,labels,rows,widths,dy=20):
        x0=L
        wid=[(R-L)*x/sum(widths) for x in widths]
        for i,row in enumerate([labels]+rows):
            self.rect(L,y,R-L,dy,INK if not i else ('#F0F5F8' if i%2 else '#F9FBFC'))
            x=x0
            for j,(w,val) in enumerate(zip(wid,row)):
                flag=str(val) in ('PASS','EXTEND','FAILED','REVIEW','BLOCKED','PENDING','INTERRUPTED')
                color=('#FFFFFF' if not i else (TEAL if val=='PASS' else RED) if flag else INK)
                self.text(x+5 if j==0 else x+w/2,y+dy/2+3,val,8.5,color,i==0 or flag,
                        'left' if j==0 else 'center',w-7)
                x+=w
            y+=dy
        return y
    def plot(self,a,key,axes,curves,top):
        title,unit,fields,scale,ref=axes
        cfg=a['protocol']
        phases=a['phases']
        duration=sum(cfg[p]['duration_ps'] for p in phases)
        vals=[float(u[field])*scale for rows in curves.values() for u in rows for field in fields]
        if key=='pressure':
            vals.extend(float(u[f])*scale for rows in curves.values() for u in rows for f in ('pressure_bar_lo','pressure_bar_hi'))
        if ref is not None:
            vals.append(ref)
        if not vals:
            vals=[0,1]
        low,high=min(vals),max(vals)
        span=max(high-low,.001,abs(high)*1.e-5)
        wanted=span/3.8
        mag=10.**math.floor(math.log10(wanted))
        step=next(s*mag for s in (1,2,2.5,5,10) if s*mag>=wanted)
        lo=math.floor((low-.03*span)/step)
        hi=math.ceil((high+.03*span)/step)
        if low>=0 and key in ('restraint','rmsd','pocket'):
            lo=max(lo,0)
        self.text(L,top,title+'   /   '+unit,10,INK,True)
        if key=='pressure':
            self.text(R,top,'浅蓝色带表示各采样区间内的原始压力范围',8,MUTED,align='right')
        for member,x in zip(NAMES,(L+39,345)):
            w=211
            y=top+23
            h=92
            data=curves[member]
            def X(t):
                return x+w*t/duration
            def Y(v):
                return y+h-h*(v/step-lo)/(hi-lo)
            start=0.
            for phase in phases:
                stop=start+cfg[phase]['duration_ps']
                self.text((X(start)+X(stop))/2,y-5,phase,7.4,MUTED,True,'center',X(stop)-X(start)-1)
                start=stop
            if key=='pressure':
                width=float(cfg['common']['trajectory_ps'])
                for u in data:
                    end=float(u['time_ps'])
                    local=float(u['stage_ps'])
                    left=X(end-local+max(0,math.ceil((local-1.e-7)/width)-1)*width)
                    low,high=(Y(float(u[k])) for k in ('pressure_bar_lo','pressure_bar_hi'))
                    self.rect(left,high,X(end)-left,low-high,'#D7E9F5')
            self.y_ticks(x,[Y(i*step) for i in range(lo,hi+1)])
            for i in range(lo,hi+1):
                v=i*step
                label=('{:.7f}'.format(v)).rstrip('0').rstrip('.')
                self.text(x-7,Y(v)+2.5,label,7.6,MUTED,align='right',limit=32)
            for i in range(6):
                t=duration*i/5.
                self.text(X(t),y+h+12,'%g'%t,7.8,MUTED,align='center')
            self.line(x,y,x,y+h,MUTED,1)
            self.line(x,y+h,x+w,y+h,MUTED,1)
            for i,field in enumerate(fields):
                for phase in phases:
                    pts=[(X(float(r['time_ps'])),H-Y(scale*float(r[field]))) for r in data if r['phase']==phase]
                    if not pts:
                        continue
                    c=self.c
                    c.setStrokeColor(HexColor((BLUE,RED)[i]))
                    c.setLineWidth(1)
                    c.setDash([3,1.6] if i else [])
                    path=c.beginPath()
                    path.moveTo(*pts[0])
                    for point in pts[1:]:
                        path.lineTo(*point)
                    c.drawPath(path)
                    c.setDash()
            if not data:
                self.text(x+w/2,y+h/2,'无可用样本',9,MUTED,align='center')
    def charts(self,a,curves,serial,thermo):
        com=a['protocol']['common']
        if thermo:
            plots=[
             ('temperature',('温度','K',['T_Protein_LIG_K','T_Water_and_ions_K'],1,com['temperature_K'])),
             ('pressure',('压力','bar',['pressure_bar'],1,com['pressure_bar'])),
             ('density',('密度','kg/m³',['density_kg_m3'],1,None)),
             ('volume',('体积','nm³',['volume_nm3'],1,None))]
            title='热力学时序'
            legend=('温度实线为蛋白与配体','虚线为水与离子')
            caption='目标温度 %g K，NPT 目标压力 %g bar。NVT 只记录压力。均压的分块不确定度见交接页。'%(com['temperature_K'],com['pressure_bar'])
        else:
            plots=[
             ('rmsd',('配体重原子 RMSD 与质心位移','Å',['ligand_A','com_A'],1,None)),
             ('pocket',('口袋与蛋白骨架 RMSD','Å',['pocket_A','backbone_A'],1,None)),
             ('energy',('势能','MJ/mol',['potential_kJ_mol'],.001,None)),
             ('restraint',('位置约束能','kJ/mol',['posres_kJ_mol'],1,None))]
            title='结构与能量时序'
            legend=('实线为配体 RMSD 或口袋 RMSD','虚线为质心位移或骨架 RMSD')
            caption='用共同口袋主链拟合后测量配体和口袋相对起点的位移，蛋白骨架独立拟合。能量单位按纵轴换算。'
        self.header(title,serial+'   /   '+ROUTE[a['route']]+'   /   '+a['source_case'])
        self.figures.append((self.count,serial+'-'+('thermodynamics' if thermo else 'structure')))
        for x,color,txt,dash in [(L,BLUE,legend[0],()),(235,RED,legend[1],(3,1.6))]:
            self.line(x,100,x+15,100,color,1.5,dash)
            self.text(x+21,103,txt,8.7,color)
        for member,x in zip(NAMES,(178.5,450.5)):
            self.text(x,125,member,11,INK,True,'center')
        for i,(key,axes) in enumerate(plots):
            self.plot(a,key,axes,curves,143+i*150)
        self.text(W/2,744,'累计时间  /  ps',9,INK,True,'center')
        self.notes(766,[caption,
          '热力学量按每 %g ps 分段取均值，结构按帧显示。横轴采用各区间终点。阶段边界与缺测区域均不跨段连线。'%com['trajectory_ps']])
