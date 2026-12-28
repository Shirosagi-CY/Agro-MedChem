"""Verify a single external tool handoff. Run before opening its data in a fresh project chat."""
import argparse
import hashlib
import json
from pathlib import Path
from vault import check, link, filename


def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for part in iter(lambda:f.read(1048576),b''):
            h.update(part)
    return h.hexdigest()


def verify(root):
    root=Path(root).absolute()
    check(not any(link(p) for p in (root,*root.parents)),'拒绝目录联接')
    manifest=root/'.agro-scope.json'
    check(manifest.is_file() and not link(manifest),'缺少课题交接单')
    for folder in [root/'inputs',root/'results']:
        check(not link(folder) and folder.is_dir(),'交接目录缺失或被替换')
    files=list(root.rglob('*'))
    for obj in files:
        check(not link(obj) and root.resolve() in obj.resolve().parents and
              (obj.is_dir() or (obj.is_file() and obj.stat().st_nlink==1)),'不允许外链、硬链接或特殊文件')
        check(obj.name!='.agro-scope.json' or obj==manifest,'不能嵌套其他课题交接目录')
    check({p.name for p in root.iterdir()}=={'inputs','results','context.json','.agro-scope.json'},
          '额外材料请从课题库导入，输出只能放在 results')
    obj=json.loads(manifest.read_text('utf8'))
    check(digest(root/'context.json')==obj['context_sha256'],'课题讨论摘要已改变')
    check(set(obj['inputs'])=={x.name for x in (root/'inputs').iterdir()},'输入清单不一致')
    for name,h in obj['inputs'].items():
        check(digest(root/'inputs'/filename(name))==h,'原始文件有变化')
    return obj


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--project',help='Require the project ID already attached to this chat')
    args=p.parse_args()
    doc=verify(args.folder)
    check(not args.project or doc['project']==args.project,'切换课题必须另开新对话')
    print(json.dumps({k:doc[k] for k in ('project','title','job','inputs')},ensure_ascii=False))
