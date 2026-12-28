"""Offline copy of an existing lab. Does not initialize or upgrade the source."""
import argparse
from contextlib import closing
import hashlib
from pathlib import Path
import shutil
import sqlite3
from vault import check,link,external


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.digest()


def copy_lab(home,to):
    home=Path(home).expanduser().absolute()
    check(not any(link(d) for d in (*home.parents,home,home/'lab.sqlite3')))
    home=home.resolve()
    check(not (home/'INCOMPLETE').exists(),'不能备份未完成的工作库')
    check((home/'lab.sqlite3').is_file(),'未找到已有工作库')
    dest=external(home,Path(to).expanduser())
    check(not dest.exists(),'请指定尚不存在的新目录')
    check(not (home/'desktop.lock').exists(),'请先退出工作台')
    with closing(sqlite3.connect(str(home/'lab.sqlite3'),timeout=3)) as guard:
        guard.execute('begin immediate')
        if guard.execute("select 1 from sqlite_master where name='tasks'").fetchone():
            check(not guard.execute("select 1 from tasks where state in ('running','stopping','queued','lost')").fetchone(),
                  '请等待任务结束或恢复意外中断的任务')
        check(not (home/'work').exists() or not any((home/'work').iterdir()),'请先核查残留的临时工作目录')
        files=list(guard.execute('select p.owner,a.pid,a.id from assets a join projects p on a.pid=p.id'))
        import re
        check(len(files)==guard.execute('select count(*) from assets').fetchone()[0])
        dest.mkdir(mode=0o700,parents=True)
        incomplete=dest/'INCOMPLETE'
        incomplete.touch()
        with closing(sqlite3.connect(str(home/'lab.sqlite3'))) as src,closing(sqlite3.connect(str(dest/'lab.sqlite3'))) as dst:
            src.backup(dst)
            check(dst.execute('pragma quick_check').fetchone()[0]=='ok')
        for chunks in files:
            path=home
            for name in chunks:
                check(re.fullmatch('[0-9a-f]{32}',name))
                path=path/name
                check(not link(path))
            out=dest.joinpath(*chunks)
            out.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(path,out)
            check(digest(out)==digest(path),'文件核对失败')
        incomplete.unlink()
    return len(files)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--home',type=Path,default=Path.home()/'AgroMedChem-Lab')
    ap.add_argument('--to',required=True,type=Path)
    opts=ap.parse_args()
    print('已核对数据库与 %d 个密文文件'%copy_lab(opts.home,opts.to))
