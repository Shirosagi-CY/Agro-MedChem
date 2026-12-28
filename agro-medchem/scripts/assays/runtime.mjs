// Resolve only from the installed application, a configured module directory,
// the per-user runtime, or the Node distribution. Never load from input files.
import {existsSync} from 'node:fs';
import {homedir} from 'node:os';
import {createRequire} from 'node:module';
import path from 'node:path';
import {pathToFileURL} from 'node:url';

const require=createRequire(import.meta.url);
const home=path.join(homedir(),'.agro-medchem','runtime','node_modules');
const bundled=path.resolve(path.dirname(process.execPath),'../node_modules');

function resolve(name){
  const configured=process.env.ASSAY_MODULES;
  if(configured&&!path.isAbsolute(configured))throw Error('ASSAY_MODULES 请指定 node_modules 的绝对路径。');
  for(const dir of [configured,home,null,bundled]){
    if(dir===null){
      try{return require.resolve(name);}
      catch(e){if(e.code!=='MODULE_NOT_FOUND')throw e;}
    }else if(dir&&existsSync(path.join(dir,name))){
      const from=createRequire(path.resolve(dir,'..','assay.mjs'));
      // npm directories support package exports. Custom module roots may have a different name.
      return from.resolve(path.basename(dir)==='node_modules'?name:path.join(dir,name));
    }
  }
}

export function dependency(name){
  const resolved=resolve(name);
  if(!resolved)throw Error('缺少 '+name+'，请按照 references/portable-analyses.md 安装或设置 ASSAY_MODULES。');
  return require(resolved);
}

export async function spreadsheet(){
  const mode=process.env.ASSAY_BACKEND||'auto';
  if(!['auto','portable','artifact'].includes(mode))throw Error('ASSAY_BACKEND 仅支持 auto、portable 或 artifact。');
  if(mode!=='portable'){
    const entry=resolve('@oai/artifact-tool');
    if(entry)return import(pathToFileURL(entry).href);
    if(mode==='artifact')throw Error('未找到 @oai/artifact-tool。可改用 ASSAY_BACKEND=portable，见 references/portable-analyses.md。');
  }
  return import('./portable-xlsx.mjs');
}
