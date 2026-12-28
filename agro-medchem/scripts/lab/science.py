"""Static scientific action catalogue shared by the workbench and its agent bridge.

Only this module builds a request. The worker revalidates it after local approval.
No model, agent or command line is taken from a project.
"""
import json
import math
import os
from pathlib import Path
import re
import stat
import sys
import tempfile

if __package__:
    from .science_schema import SCHEMA
else:
    from science_schema import SCHEMA

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
LABELS = {
    'md_queue': '通用 TPR 串行队列', 'p0': 'Open Babel 分子扫描与预优化',
    'p11/main': '结构配对、原子映射与 Gaussian', 'p12/ligands': 'Vina 配体与全氢恢复',
    'p13/receptor': 'Vina 受体与对接盒', 'p14/dock': 'Vina 批量对接与筛选',
    'p14/live': '3ABV 对接与 B173、D91 筛选', 'p14/draw_live': '3ABV PyMOL 结构图',
    'p14/plot_live': '3ABV 对接组图', 'p14/target_geometry': '3ABV 目标氢键几何',
    'p15/electronic': '单相轨道与福井函数', 'p15/prepare': '全氢姿势转量化输入',
    'p152/esp_rebin': 'ESP 分箱', 'p152/live': '两相电荷与电子结构流程',
    'p152/recover_opt': '重新验收优化检查点', 'p152/workflow': 'Gaussian 与 RESP2、ESP',
    'p153/electronic': '前线轨道、福井函数与双描述符', 'p153/fd_integral': '三态积分复核',
    'p153/finite': '三态有限差分', 'p153/live_plots': '轨道与双描述符组图',
    'sar/main': '结构登记续接、改号、勘误与分层讨论',
}
LABELS.update({'p2/'+k:v for k,v in {
    'accept':'全体系验收', 'amber_live_energy':'正式 Amber 拓扑', 'amber_versions':'GAFF 版本比较',
    'ambercheck':'parmchk2 交叉核验', 'analyze282':'RMSD、RMSF、Rg 与氢键',
    'audit264':'平衡阶段验收', 'audit_live_energy':'端点能量独立核验', 'balance':'平衡队列',
    'challenge281':'轨迹异常用例', 'charge_view_live':'R/S 电荷交互图',
    'charges':'RESP2 写入与回读', 'contacts_live_analysis':'动态接触', 'convert292':'Amber 与 1–4 静态检查',
    'em':'分阶段位置约束', 'ensemble284':'PCA、FEL、DCCM 与聚类', 'equilibrate':'四阶段平衡模板',
    'evaluate230':'GAFF 2.2.30 参数', 'export281':'轨迹展示副本', 'finish274':'生产终点验收',
    'handoff291':'端点能环境与映射', 'import281':'轨迹副本核验', 'interact283':'相互作用与寿命',
    'ligands':'Sobtop 配体拓扑', 'live_analysis':'正式双体系轨迹', 'live_energy':'MM/PBSA、MM/GBSA 与分解',
    'live_md':'正式串行分子动力学', 'metrics_live_analysis':'运动与 SASA', 'minimize':'分阶段最小化',
    'planes_live':'芳环平面与几何', 'prep281':'周期边界与拟合', 'prepare':'正式电荷重建与审核',
    'preview':'蛋白质、力场与复合物', 'production':'生产 MDP 与静态编译',
    'quality_live_report':'阶段质量报告', 'readiness':'GPU 与生产准备', 'repair':'几何修复',
    'report264':'平衡报告', 'report274':'生产报告', 'report282':'波动与姿势报告',
    'report283':'相互作用报告', 'report284':'构象空间报告', 'report291':'编号查询页',
    'report_live_energy':'端点能统计图', 'segments274':'轨迹片段核验', 'simple264':'100 ps NVT + 100 ps NPT',
    'slice_live_energy':'按时间窗提取历史能量', 'states':'平衡状态与 CPT', 'surface282':'SASA',
    'target_overlay':'轨迹和对接氢键对照', 'wet':'装盒、溶剂化与加盐',
    'window_live_energy':'推荐末 10 ns 或指定时窗', 'worker273':'生产队列与断点',
}.items()})
ACTIONS = dict(s.split('=') for s in (
    'plan=规划 preview=预演 verify=复验 apply=写入 run=执行 check=检查 build=构建 '
    'inspect=验收 prepare=准备 scan=扫描 doctor=环境探测 benchmark=小体系验证 '
    'verify-benchmark=小体系复验 restore=全氢恢复 box=只算盒子 collect=重建结果 select=重筛 '
    'export=导出姿势 analyze=分析 import=导入 format=转存 surface=静电势表面 render=绘图 '
    'condensed=逐原子指数 charges=拟合电荷 prepare-ions=离子输入 ions=离子计算 '
    'esp=静电势 fields=轨道场 fd=三态 all=全流程 convert=转换 resume=续接 status=状态 '
    'probe=预检 compare=比较 map=编号映射 cache=轨迹缓存 metrics=运动 contacts=接触 modes=构象空间 '
    'pilot=试算 pack=封装 assemble=装配 extract=提取 rebuild=重建 options=可用选项 '
    'advance=下一阶段 recover=恢复 add=提交 list=列表 work=执行 mark-stopped=确认停机'
).split())

NODE = {
    'assay.template': ('抑制率简表', 'assay', 'template', 'groups:int rows:int'),
    'assay.detailed': ('抑制率详细模板', 'assay', 'detailed', 'groups:int rows:int'),
    'assay.demo': ('抑制率示例', 'assay', 'demo', 'plots:bool'),
    'assay.detailed_demo': ('抑制率详细示例', 'assay', 'detailed-demo', 'plots:bool'),
    'assay.legacy': ('原始模板换算', 'assay', 'legacy', '!input:path plots:bool'),
    'assay.analyze': ('抑制率与误差统计', 'assay', 'analyze', '!input:path plots:bool'),
    'ec50.diameter_template': ('EC50 直径录入空表', 'diameter', 'template', 'blocks:int rows:int'),
    'ec50.diameter_demo': ('EC50 直径示例 · 模拟数据', 'diameter', 'demo', ''),
    'ec50.review': ('EC50 第一步 · 直径换算与核对', 'diameter', 'review', '!input:path'),
    'ec50.diameter_fit': ('EC50 第二步 · 按化合物拟合', 'diameter', 'fit', '!input:path !method:str[linear|sigmoid] group:int digits:int plots:bool'),
    'ec50.template': ('EC50 模板', 'ec50', 'template', 'groups:int rows:int method:str[linear|sigmoid] unit:str digits:int'),
    'ec50.fit': ('EC50 拟合或 Prism 换算', 'ec50', 'fit', '!input:path method:str[linear|sigmoid] group:int unit:str digits:int plots:bool'),
    'plots.draw': ('论文图与离线预览', 'plots', '',
        'assay:path:append ec50:path:append md:series esp:series method:str[linear|sigmoid] '
        'group:str ref:str show:str adjust:str direction:str[vertical|horizontal|both] error:str dpi:int digits:int '
        'view:str[radar|line|both] fungi:str colors:str bin:int[5|10] window:str demo:bool profile-demo:bool'),
}
PREFIX = {'p11/main':'p11', 'p12/ligands':'p12', 'p13/receptor':'p13', 'p14/dock':'p14',
          'p152/workflow':'p152', 'md_queue':'md.queue', 'sar/main':'sar.project'}
TOOLS = {}
for _key in SCHEMA:
    _mod, _act = _key.split(':')
    _id = PREFIX.get(_mod, _mod.replace('/', '.')) + ('.'+_act.replace('-', '_') if _act else '')
    TOOLS[_id] = (_mod, _act)
assert len(TOOLS) == len(SCHEMA) and not TOOLS.keys() & NODE.keys()

# CLI options that have input-looking names but actually modify a previous tree.
IN_PLACE = {
    'p14.collect':'batch', 'p14.select':'results', 'p14.export':'results',
    'p152.recover_opt':'attempt', 'p2.live_md.run':'root',
}
NEED_PREVIOUS = {
    'p14.target_geometry', 'p2.minimize.verify', 'p2.contacts_live_analysis.verify',
    'p2.metrics_live_analysis.verify', 'p2.live_energy.verify',
    'p152.live.prepare_ions', 'p152.live.ions', 'p152.live.esp', 'p152.live.fields',
    'p152.live.fd', 'p152.live.verify',
}
OPTIONAL_PREVIOUS = {
    'p0.run', 'p14.run', 'p14.live', 'p2.minimize.run', 'p2.minimize.preview',
    'p2.live_energy.pilot', 'p2.live_energy.run', 'p2.live_analysis.all',
    'p2.live_analysis.contacts', 'p2.live_analysis.metrics', 'p2.live_analysis.modes',
    'p2.quality_live_report', 'p2.planes_live', 'p152.live.all', 'p152.run',
}
SPECIAL = {
    'p14.live':'!p11:path !p12:path !receptor:path !r_mol2:path !s_mol2:path',
    'p14.plan':'!p11:path !p12:path !receptor:path ligands:str:+ receptor_id:str',
    'p14.run':'!p11:path !p12:path !receptor:path ligands:str:+ receptor_id:str',
    'md.queue.add':'previous:path', 'md.queue.list':'!previous:path',
    'md.queue.mark_stopped':'!previous:path', 'md.queue.work':'!previous:path',
    'p2.quality_live_report':'read_edr:bool', 'p2.report282':'render:bool', 'p2.report284':'render:bool',
    'p152.live.all':'render:bool', 'p152.live.fields':'render:bool', 'p152.live.esp':'render:bool',
    'p152.live.fd':'render:bool',
}
MANDATORY = {
    'p14/live':'pdb', 'p14/plot_live':'dock pose', 'p152/live':'job', 'p153/fd_integral':'root',
    'p2/live_analysis':'raw md', 'p2/charge_view_live':'root csv',
    'p2/live_energy':'raw md analysis', 'p2/slice_live_energy':'source analysis',
    'p2/target_overlay':'dock analysis', 'p2/window_live_energy':'analysis',
    'p2/audit_live_energy':'root', 'p2/planes_live':'md raw analysis',
    'p2/live_md':'dry draft assets job root analysis', 'p2/amber_live_energy':'src',
}
# Examples of an actual shape. All paths are relative to the current request.
EXAMPLES = {
    'p0.run':dict(smiles=['CCO ethanol'], formats=['sdf','mol2']),
    'p0.scan':dict(input='inputs',recursive=True),
    'p13.box':dict(center=[0,0,0], size=[20,20,20]),
    'p13.prepare':dict(pdb='inputs/3ABV.pdb', center=[0,0,0], size=[20,20,20]),
    'p14.plan':dict(p11='inputs/b01/data',p12='inputs/b02/data',receptor='inputs/b03/data'),
    'p14.collect':dict(batch='inputs/data'),
    'p14.export':dict(results='inputs/data/results',pose=['L001-vina-01-m001'],preview=True),
    'p15.prepare':dict(handoff='inputs/data/results/confirmed/handoff.json'),
    'p152.surface':dict(wave=['inputs/gas.fchk'],unit='kcal/mol',grid='medium'),
    'p152.import':dict(job='inputs/b01/data/qm',results='inputs/b02'),
    'p152.live.charges':dict(job='inputs/b01/data/qm',results='inputs/b02',profile='pyd'),
    'p152.live.all':dict(job='inputs/b01/data/qm',results='inputs/b02',
                         plus=['inputs/b03/plus.log','inputs/b03/plus.fchk'],
                         minus=['inputs/b03/minus.log','inputs/b03/minus.fchk']),
    'p152.analyze':dict(job='inputs/b01/data/qm', results='inputs/b02', protect=[9],unit='kcal/mol'),
    'p153.electronic.analyze':dict(wave='inputs/gas.fchk',frontier=True,no_render=True),
    'p153.electronic.inspect':dict(wave='inputs/gas.fchk'),
    'p153.electronic.condensed':dict(wave='inputs/gas.fchk',fukui=['frozen','ow']),
    'p153.finite.prepare':dict(wave='inputs/gas.fchk',phase=['gas']),
    'sar.project':dict(previous='inputs/b01/sar',edit='inputs/b02/edit.json', mode='medium'),
    'ec50.diameter_template':dict(blocks=2,rows=24),
    'ec50.review':dict(input='inputs/原始直径.xlsx'),
    'ec50.diameter_fit':dict(input='inputs/原始直径.xlsx',method='sigmoid',group=1,plots=True),
    'assay.template':dict(groups=3, rows=10), 'ec50.template':dict(groups=3,rows=8,method='sigmoid'),
    'plots.draw':dict(assay=['inputs/screen.xlsx'],view='both',colors='#369F97;#CA7664'),
    'p2.window_live_energy':dict(analysis='inputs/data',duration_ns=10),
    'p2.live_md.assemble':dict(assets='inputs/b01/data',job='inputs/b02/data/qm',
                               analysis='inputs/b03/data/charges',route='short'),
    'p2.live_md.run':dict(root='inputs/b01/data',review='inputs/b02/review.json',execute=True,until='em1'),
}
EXAMPLES['p14.run']=EXAMPLES['p14.plan']
NOTES = {
    'ec50.diameter_template':'默认空白表，一种真菌一个 CK 区，本区内可录入多个化合物及其各浓度的直径。',
    'ec50.template':'旧版模板，适合已有逐次抑制率。只有直径读数时选 ec50.diameter_template。',
    'ec50.review':'仅按各区 CK 计算逐次抑制率、均值与标准差。先核对结果，再由学生选择拟合方法。',
    'ec50.diameter_fit':'原始直径表或核对表。group 对应核对表从 1 起的真菌和化合物组合号，省略则全部。linear 直线，sigmoid 为 4PL。',
    'plots.draw':'assay、ec50 是路径数组，md、esp 是体系名到路径的对象。colors 用分号隔开多组 HEX 或 RGB。多图选择先给 group，show、fungi 用逗号分隔的 1 起始序号。输出离线 preview.html、SVG、PNG。',
    'sar.project':'previous 指向含 project.json 和 receipt.json 的目录。edit 是编辑页下载的 JSON。替换同一样品结构必须核实 confirm_correction，编号改名保留原 key。deep 会运行 xTB。',
    'p14.live':'仅限已验证的 3ABV 和 R/S-Pyd。p11、p12 选择整个批次，receptor 为含 manifest.json 的受体目录。plan 为 true 时只建立任务。新搜索与断点续接均需授权。',
    'p14.plan':'选取完整 P1.1、P1.2 输出与 P1.3 受体子目录。config 可调度、筛选和配置搜索，文件中的历史路径被替换。此动作不启动搜索。',
    'p14.run':'输入同 p14.plan，实际运行 Vina，断点恢复必须给 previous 和 resume。请勿自动选择最终构象。',
    'p14.collect':'batch 包含 plan.json 与 raw。analysis 可按 ["pair-0001=inputs/..."] 提供。只在副本中恢复全氢。',
    'p14.select':'results 是包含 dataset.json 的目录，必须同时选择其父批次。config 为筛选 YAML。',
    'p14.export':'results 是包含 dataset.json 的目录，必须同时选择父批次。pose 为姿势 ID 数组，qm 为代表姿势 ID。没有用户确认时使用 preview=true。',
    'p152.run':'启动 Gaussian 和 formchk。需要用户要求实算。已有结果改用 p152.import。previous 为同批次中断输出。',
    'p152.analyze':'results 目录中提供 opt、gas、water 同名 LOG/FCH 或逐阶段提供路径数组。protect 是参考原子行，不同体系不得照用 Pyd 的 9。',
    'p2.live_md.run':'仅接收本批正式装配以及匹配的用户审核文件，resume 恢复同批 CPT。until 可指定截止阶段。不得将预演输入用于任何正式步骤。',
    'p2.window_live_energy':'analysis 指向真实分析输出。默认推荐共同末 10 ns，window_ns=[起点,终点] 或 duration_ns 可改窗，只选时间不求解。',
    'md.queue.work':'仅限已独立审核的通用正式 TPR。禁止将 P2.5、P2.6、P2.7 分阶段或预演 TPR 单独入队。',
}

def _fields(tool):
    if tool in NODE:
        spec=NODE[tool][-1]
    else:
        mod,act=TOOLS[tool]
        spec=SCHEMA[mod+':'+act]+' '+SPECIAL.get(tool,'')
        if tool in NEED_PREVIOUS:
            spec+=' !previous:path'
        elif tool in OPTIONAL_PREVIOUS:
            spec+=' previous:path'
    result={}
    for word in spec.split():
        raw,kind,*arity=word.lstrip('!').split(':')
        if raw=='out':
            continue
        if tool in ('p14.plan','p14.run') and raw=='config':
            word=word.lstrip('!')
        req=word.startswith('!') or tool not in NODE and raw in MANDATORY.get(mod,'').split()
        if (tool,raw) in (('p152.run','execute'),('p2.live_energy.run','execute'),('p2.live_energy.pilot','execute')):
            req=True
        if tool=='p2.amber_live_energy.check' and raw in ('model','com','rec','lig'):
            req=True
        base,_,enum=kind.partition('[')
        result[raw.replace('-','_')]=(raw,base,enum.rstrip(']').split('|') if enum else [],arity,req)
    return result

def _risk(tool,mod,act):
    if tool in ('md.queue.list','p0.scan','p0.doctor','p152.live.check','p2.live_md.status',
                'p2.balance.status','p2.worker273.status'):
        return 'read'
    if tool in ('md.queue.work','sar.project','p0.run','p14.run','p14.live','p11.run','p11.analyze',
                'p152.run','p152.analyze','p152.surface','p15.electronic','p152.esp_rebin',
                'p153.fd_integral','p153.electronic.analyze','p153.electronic.condensed',
                'p153.finite.analyze','p2.minimize.run','p2.live_md.run','p2.live_md.assemble',
                'p2.live_md.extract','p2.ligands.build','p2.ambercheck.run','p2.evaluate230.build',
                'p2.live_energy.pilot','p2.live_energy.run','p2.charges.apply','p2.charges.benchmark',
                'p2.planes_live','p2.wet.preview','p2.surface282.preview','p2.preview.preview'):
        return 'compute'
    if mod=='p2/live_analysis' or mod=='p152/live' and act not in ('verify','prepare-ions'):
        return 'compute'
    return 'write'

def _scope(mod):
    if mod.startswith('p14/') and mod!='p14/dock':
        return '仅限 3ABV 简化 B 与 R/S-Pyd'
    if mod=='p152/live':
        return '默认 R/S-Pyd，其他体系需 profile=general'
    if mod.startswith('p2/') and mod.split('/')[1] not in (
            'ligands','ambercheck','charges','amber_versions','evaluate230'):
        return '3ABV 简化 B 与 R/S-Pyd 专用，合成数据只能用于预演'
    return '按输入数据校验'
    
def catalog():
    out={}
    for tool,(mod,act) in TOOLS.items():
        title=LABELS[mod]+(' · '+ACTIONS.get(act,act) if act else '')
        risk=_risk(tool,mod,act)
        desc=_scope(mod)+'。'+('须在本机确认实际计算。' if risk=='compute' else '保留原始数据。')
        out[tool]=dict(title=title,risk=risk,description=desc)
    for tool,(title,_,__,___) in NODE.items():
        out[tool]=dict(title=title,risk='write',description='在当前课题导出 Excel、统计表或 SVG/PNG。')
    return out

def _check(test,detail):
    if not test:
        raise ValueError(detail)

def _link(path):
    info=path.lstat()
    return (stat.S_ISLNK(info.st_mode) or getattr(info,'st_file_attributes',0)&0x400
            or stat.S_ISREG(info.st_mode) and info.st_nlink>1)

def safe_path(value,roots):
    _check(isinstance(value,str) and len(value)<=1024 and not re.search(r'[\x00-\x1f:\\*?"<>|]',value),
           '文件路径只可用 inputs/ 或 results/ 开头的相对路径')
    parts=value.split('/')
    _check(parts[0] in roots and all(p and p.rstrip(' .')==p and not re.fullmatch(
           r'(?i)(?:con|prn|aux|nul|com\d|lpt\d)(?:\..*)?',p) for p in parts),
           '路径越界或含有不支持的文件名')
    root=path=roots[parts[0]]
    for name in parts[1:]:
        path=path/name
        _check(path.exists() and not _link(path),'缺少文件或检测到链接，无法使用 '+value)
    _check(root==path or root in path.resolve().parents,'路径超出当前任务')
    return path

def _scalar(key,kind,choices,value,roots):
    if kind=='int':
        _check(type(value) is int and -(2**31)<value<2**31,key+' 需要整数')
    elif kind=='float':
        _check(type(value) in (int,float) and math.isfinite(value),key+' 需要有限数值')
    elif kind=='path':
        return str(safe_path(value,roots))
    elif kind=='series':
        _check(type(value) is dict and 1<=len(value)<=50,key+' 使用 {体系名: 相对路径}')
        return {_scalar('label','str',[],k,roots):str(safe_path(v,roots)) for k,v in value.items()}
    elif kind=='str':
        if type(value) in (int,float) and math.isfinite(value):
            value=str(value)
        _check(type(value) is str and 0<len(value)<=2048 and value.strip()==value and
               not value.startswith('-') and not re.search(r'[\x00-\x1f\x7f]',value),key+' 需要单行参数')
        if key in ('mdp','analysis'):
            label,eq,path=value.partition('=')
            _check(eq and re.fullmatch('[A-Za-z0-9_.-]+',label),key+' 应为名称=相对路径')
            return label+'='+str(safe_path(path,roots))
        if key=='colors':
            _check(all(re.fullmatch(r'(?i)(?:#?[a-f\d]{6}|(?:rgb\()?\d{1,3}([ ,，]+\d{1,3}){2}\)?)',
                                    x.strip()) for x in value.split(';')),'颜色用分号分隔的 HEX 或 RGB')
        elif key=='smiles':
            _check('..' not in value and not re.search(r'(^[/\\]|[;&\x60]|\s[/\\]|[A-Za-z]:[/\\])',value),'SMILES 不可包含外部路径')
        elif not choices:
            stripped=re.sub(r'/(?:mol|mL|L|ml|l)\b','',value) if key in ('unit','dose') else value
            _check('..' not in value and not re.search(r'[/\\;&\x60$<>|]',stripped),
                   '参数含有非法路径或控制字符 '+key)
        if key in ('label','name','pair','receptor_id','ligands'):
            _check(re.fullmatch(r'[\w .()@+-]+',value) is not None,'使用简短名称 '+key)
        if key.endswith('_route'):
            _check(not re.search(r'(?i)%|@|external|--link|\b(?:substitute|include)\b',value),'不支持外部脚本或链接指令')
    else:
        raise ValueError('未识别参数类型')
    _check(not choices or str(value) in choices,key+' 应选 '+', '.join(choices))
    return str(value)

def normalize(tool,params,inputs,results):
    _check(type(params) is dict and (tool in TOOLS or tool in NODE),'未知工具或参数对象')
    roots={}
    for name,folder in [('inputs',inputs),('results',results)]:
        p=Path(folder)
        _check(p.is_dir() and not _link(p),'需要独立的 '+name+' 目录')
        roots[name]=p.resolve()
    a,b=roots.values()
    _check(a!=b and a not in b.parents and b not in a.parents,'输入、输出目录不可重叠')
    fields=_fields(tool)
    extra=set(params)-set(fields)
    _check(not extra,'不支持的参数 '+','.join(map(str,extra)))
    data={}
    for k,(raw,kind,choices,arity,req) in fields.items():
        if k not in params:
            _check(not req,'缺少参数 '+k)
            continue
        v=params[k]
        if kind=='bool':
            _check(type(v) is bool and (v or not req),k+' 需要布尔值，必要确认须为 true')
            if v:
                data[raw]=True
            continue
        if arity:
            _check(type(v) is list and 0<len(v)<=1000 and
                   (arity[0] in ('+','append','*') or len(v)==int(arity[0])),k+' 数组长度错误')
            data[raw]=[_scalar(k,kind,choices,x,roots) for x in v]
        else:
            data[raw]=_scalar(k,kind,choices,v,roots)
    if tool=='ec50.diameter_template':
        blocks=params.get('blocks',2)
        rows=params.get('rows',24)
        _check(1<=blocks<=50 and 3<=rows<=200 and blocks*rows<=2000,'1 至 50 区，每区 3 至 200 行，共计不超过 2000 行')
    if tool=='ec50.fit' and 'group' in params:
        _check(params['group']>=1,'组合编号从 1 开始')
    if tool=='ec50.diameter_fit':
        _check(params.get('digits',3) in (3,4),'小数位数请选 3 或 4')
        _check('group' not in params or params['group']>=1,'组合编号从 1 开始')
        if params.get('plots',True):
            data['plots']=True
    if tool in ('p0.scan','p0.run'):
        _check('input' in data or 'smiles' in data,'需要 input 或 smiles')
    if tool.startswith('p14.') and (data.get('verify') or data.get('resume')):
        _check('previous' in data,'复核或恢复需选择 previous 批次')
    if tool in ('p0.run','p14.run','p14.live','p2.minimize.run','p2.minimize.preview'):
        _check(('previous' in data)==bool(data.get('resume') or data.get('verify')),'续接上次完成或中断的任务需要 previous 与 resume，复验需 previous 与 verify')
    if tool in ('p14.select','p14.export'):
        _check(Path(data['results']) not in (a,b),'请选择上次对接批次中的结果子目录')
    if tool=='sar.project' and 'edit' in data:
        _check('previous' in data and 'structures' not in data,'请同时选择 previous 与 edit，不可使用另一份结构登记表')
    if tool in ('p2.quality_live_report','p2.planes_live'):
        _check(('previous' in data) if data.get('verify') else ('root' in data or 'md' in data),'请提供对应来源')
    if tool in ('p152.live.all','p152.live.charges'):
        _check('results' in data or 'gaussian-root' in data,'需要外部 results 或 gaussian_root')
    if tool.startswith('p152.live.') and data.get('execute'):
        _check(tool in ('p152.live.ions','p152.live.all','p152.live.fd'),'该动作不允许执行 Gaussian')
    if tool in ('p2.live_energy.prepare','p2.live_energy.verify'):
        _check(not data.get('execute'),'准备或复验不允许启动求解器')
    if tool in ('p2.readiness.import','p2.readiness.prepare'):
        file=Path(data['inputs'])
        _check(file.is_file() and file.stat().st_size<=1048576,'请提供本批次的输入描述 JSON')
        doc=json.loads(file.read_text(encoding='utf-8-sig'))
        for v in [*doc['paths'].values(),*doc['runs'].values(),doc['protocol'],doc['seeds']]:
            _check(isinstance(v,str) and not Path(v).is_absolute() and ':' not in v and
                   roots['inputs'] in (file.parent/v).resolve().parents,'平衡清单中的路径必须位于 inputs 内')
    return data

def plan(tool_id,params,inputs,results):
    """Prepare a private parameter file. Never expose research data in process listings."""
    normalize(tool_id,params,inputs,results)
    raw=json.dumps(params,ensure_ascii=False,separators=(',',':'),allow_nan=False)
    _check(len(raw)<=32000,'参数过长，请改为批量文件输入')
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf8',prefix='.params-',suffix='.json',
                                     dir=str(Path(results).resolve().parent),delete=False) as handle:
        handle.write(raw)
    return [sys.executable,'-I','-B','-X','utf8',str(HERE/'science_runner.py'),
            tool_id,str(handle.name),str(Path(inputs).resolve()),str(Path(results).resolve())]

def help_text(tool_id):
    item=catalog()[tool_id]
    example={}
    rows=[item['title']+' ('+tool_id+')',item['description'],
          '用 JSON 对象传参。! 为必填，path 仅为本任务 inputs/... 或 results/...。输出由系统分配。']
    for k,(_,kind,choices,arity,req) in _fields(tool_id).items():
        name='|'.join(choices) if choices else kind
        rows.append(('! ' if req else '  ')+k+' '+(name if not arity else '['+name+' × '+(arity[0] if arity[0].isdigit() else 'n')+']'))
        if req:
            val={'bool':True,'int':1,'float':1.0,'str':choices[0] if choices else 'value','path':'inputs/'+k}[kind]
            if arity:
                val=[val]*(int(arity[0]) if arity[0].isdigit() else 1)
            example[k]=val
    if tool_id in TOOLS:
        mod,act=TOOLS[tool_id]
        rows.append('底层入口 '+mod+'.py '+act)
    if tool_id in NOTES:
        rows.append(NOTES[tool_id])
    rows.append('示例参数 '+json.dumps(EXAMPLES.get(tool_id,example),ensure_ascii=False))
    rows.append('previous 指向上次完整输出。续算要核对同批证据，禁止代填审核或更换原子映射。')
    return '\n'.join(rows)

