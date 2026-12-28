"""Only built-in workflows, with fresh folders and no user-supplied command strings."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from vault import check

SCRIPTS=Path(__file__).resolve().parents[1]
TASKS=('抑制率统计与绘图','EC50 直线拟合与绘图','EC50 S 型拟合与绘图','分子预处理','结构登记','简单构效','中等构效','深入构效 · xTB')


def node():
    home=Path.home()/'.cache'/'codex-runtimes'/'codex-primary-runtime'/'dependencies'/'node'/'bin'
    binary='node.exe' if os.name=='nt' else 'node'
    path=os.environ.get('SAR_NODE') or (str(home/binary) if (home/binary).is_file() else shutil.which(binary))
    check(path and Path(path).is_file(),'未找到 Node.js。请核对运行环境或指定 SAR_NODE。')
    return path


def command(mode,files,result):
    check(mode in TASKS and files,'请选择当前课题的输入')
    py=[sys.executable,'-B','-X','utf8']
    if mode in TASKS[:3]:
        check(len(files)==1 and files[0].suffix.lower()=='.xlsx','请选择一份原始 Excel 工作簿')
        assay=mode==TASKS[0]
        script=SCRIPTS/'assays'/('assay.mjs' if assay else 'ec50.mjs')
        cmd=[node(),str(script),'analyze' if assay else 'fit',str(result/('screen.xlsx' if assay else 'ec50.xlsx')),
             str(files[0]),'--plots']
        if not assay:
            cmd.append('--method='+('linear' if mode==TASKS[1] else 'sigmoid'))
    elif mode==TASKS[3]:
        check(all(f.suffix.lower() in ('.sdf','.mol2','.mol','.smi','.pdb','.gjf','.xyz','.com') for f in files),
              '请选择分子文件')
        cmd=py+[str(SCRIPTS/'p0.py'),'run','--input',str(files[0].parent),'--out',str(result/'molecules')]
    else:
        import csv
        cmd=py+[str(SCRIPTS/'sar'/'main.py'),'--mode',('off','simple','medium','deep')[TASKS.index(mode)-4],
                '--out',str(result/'sar')]
        for f in files:
            check(f.suffix.lower() in ('.xlsx','.tsv','.csv'),'请选结构 CSV、实验结果表或实验长表')
            option='--activity'
            if f.suffix.lower()=='.csv':
                with f.open(encoding='utf-8-sig',newline='') as fp:
                    keys={v.lower() for v in next(csv.reader(fp),[])}
                if 'smiles' in keys or '结构' in keys:
                    check('--structures' not in cmd and not keys.intersection({'protocol','方案'}),'请只选一份结构登记表，其他计算用课题助手')
                    # This quick action starts a new register. Never discard prior keys silently.
                    check('key' not in keys,'续接已有结构登记表请使用助手的高级分析')
                    option='--structures'
            cmd.extend([option,str(f)])
    return cmd


def execute(mode,files,result):
    cmd=command(mode,files,result)
    flags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0
    env={k:v for k,v in os.environ.items() if k not in ('ASSAY_PREVIEW','EC50_PREVIEW','PYTHONPATH','NODE_OPTIONS')}
    env['PYTHONUTF8']='1'
    proc=subprocess.run(cmd,cwd=str(result.parent),capture_output=True,stdin=subprocess.DEVNULL,
                        shell=False,env=env,creationflags=flags)
    log=(proc.stdout+b'\n'+proc.stderr).decode('utf8','replace').replace(str(result.parent),'<工作目录>')
    check(proc.returncode==0,log[-820:] or '计算未完成')
    (result/'运行记录.txt').write_text(log,encoding='utf8')
