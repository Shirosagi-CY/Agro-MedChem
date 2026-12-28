"""Create a new local measurement/structure snapshot, or continue a named previous one."""
import argparse
import tempfile
from pathlib import Path
from rdkit import rdBase

from registry import project, table, digest, read, write, require
from analysis import import_evidence, comparisons
from view import render


def publish(a, out):
    require(not a.recompute or a.mode=='deep','重新运行 xTB 需要 --mode deep')
    doc=project(a)
    import_evidence(doc,a)
    result=comparisons(doc,a,out)
    doc['rdkit']=rdBase.rdkitVersion
    write(out/'project.json',doc)
    base=digest(out/'project.json')
    es=doc['entries']
    names={e['key']:e['label'] for e in es}
    changes=[dict(key=e['key'],compound=e['compound'],label=e['label'],smiles=e['smiles'],
                 reference=names.get(e['reference'],''),note=e['note'],confirm='') for e in es]
    table(out/'structures.csv',['compound','smiles','label','reference','note','confirm','key'],changes)
    table(out/'history.tsv',['key','compound','revision','label','smiles','canonical','note'],
          [dict(h,key=e['key'],compound=e['compound']) for e in es for h in e['history']])
    result.update(mode=doc['mode'],explain=doc['explain'],rdkit=doc['rdkit'],lead=doc['lead'],
                  entries=[{k:v for k,v in e.items() if k!='history'} for e in es],
                  measurements=[dict(m,label=names[m['key']]) for m in doc['measurements']])
    table(out/'measurements.tsv','key compound label target endpoint value qualifier unit direction dose condition sd low high demo review warning source batch input_revision'.split(),
          result['measurements'])
    if result['calculations']:
        table(out/'calculations.tsv','key label revision canonical method metric value unit protocol status warning source'.split(),result['calculations'])
    if result['descriptors']:
        desc=[dict({k:v for k,v in d.items() if k!='xtb'},key=kid,label=names[kid],**d.get('xtb',{}))
              for kid,d in result['descriptors'].items()]
        table(out/'descriptors.tsv',['key','label']+sorted(set().union(*(z.keys() for z in desc))-{'key','label'}),desc)
    if result['pairs']:
        table(out/'comparisons.tsv','a b kind demo target context endpoint left right unit difference ratio polarity source_a source_b batch'.split(),
              [dict(z,a=p['left'],b=p['right'],kind=p['kind']) for p in result['pairs'] for z in p['observations']])
    write(out/'evidence.json',result)
    sha=digest(out/'evidence.json')
    notes={'evidence_sha256':sha}
    if doc['mode']!='off':
        notes['sar']=''
    if doc['explain']:
        notes['calculation']=''
    if len(notes)>1:
        write(out/'notes-template.json',notes)
    if a.notes:
        n=read(a.notes)
        require(a.previous and len(notes)>1 and set(n)==set(notes) and n['evidence_sha256']==sha,
                '分析依据或开关已改变，请按本次的 notes-template.json 重新撰写。')
        require(all(isinstance(s,str) for s in n.values()),'模型讨论应为纯文本')
        notes=n
    options=dict(base=base,schema='agro-sar-edit-1',entries=changes,lead=doc['lead'],mode=doc['mode'],explain=doc['explain'])
    render(out,result,notes,options)
    write(out/'receipt.json',dict(project_sha256=base,evidence_sha256=sha,mode=doc['mode'],explain=doc['explain'],
        files={p.relative_to(out).as_posix():digest(p) for p in sorted(out.rglob('*')) if p.is_file()}))
    print('样品 %d，已填结构 %d，活性记录 %d，结构配对 %d，已纳入计算记录 %d'%(
           len(es),sum(bool(x['canonical']) for x in es),len(doc['measurements']),len(result['pairs']),len(result['calculations'])))
    for s in result['notes']:
        print(s)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--previous',type=Path,help='Previous result directory containing project.json and receipt.json')
    change=p.add_mutually_exclusive_group()
    change.add_argument('--structures',type=Path,help='CSV of compound,smiles with optional label,reference,note')
    change.add_argument('--edit',type=Path,help='JSON exported from edit.html, requires --previous')
    p.add_argument('--confirm-correction',action='append',default=[],metavar='KEY',help='Confirm a correction for this sample key from structures.csv')
    p.add_argument('--lead',help='Current or previous identifier of the lead compound')
    p.add_argument('--activity',type=Path,action='append',default=[],help='Existing assay XLSX/TSV or long CSV')
    p.add_argument('--replace-activity',action='store_true')
    p.add_argument('--dose',default='',help='Confirmed common dose including unit for missing screening doses')
    p.add_argument('--demo',action='store_true',help='Mark newly imported measurements as synthetic')
    p.add_argument('--mode',choices=['off','simple','medium','deep'],help='SAR discussion only. Use off --explain for calculations alone, off --no-explain for neither.')
    p.add_argument('--xtb',help='Executable path for the explicitly requested deep mode')
    p.add_argument('--recompute',action='store_true',help='Recalculate xTB instead of using matching project values')
    explain=p.add_mutually_exclusive_group()
    explain.add_argument('--explain',action='store_true',default=None)
    explain.add_argument('--no-explain',dest='explain',action='store_false')
    p.add_argument('--calculations',type=Path,action='append',default=[],help='CSV containing compound,smiles,method,metric,value,unit,protocol,status,source')
    p.add_argument('--pyd-results',type=Path,help='Root with live-dock, live-dft, live-pose and live-analysis')
    p.add_argument('--notes',type=Path,help='Optional reviewed Codex notes bound to the exact evidence hash')
    a=p.parse_args()
    if a.out.exists():
        p.error('请选择新的输出目录')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    try:
        with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='sar-') as tmp:
            folder=Path(tmp)/'draft'
            folder.mkdir()
            publish(a,folder)
            folder.rename(a.out)
    except (ValueError,RuntimeError,TypeError,KeyError,OSError,OverflowError) as exc:
        p.error(str(exc))
    print(a.out/'index.html')


if __name__=='__main__':
    main()
