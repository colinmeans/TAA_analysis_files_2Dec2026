"""Batch orchestration only; numerical calculations remain in original scripts."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import xml.etree.ElementTree as ET

def coefficient(root,tag):
    nodes=root.findall('.//material/'+tag)
    if len(nodes)!=1:raise ValueError(f'Expected one {tag}')
    text=' '.join((nodes[0].text or '').split())
    m=re.match(r'^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\*',text)
    if not m:raise ValueError(f'{tag}: no unambiguous leading coefficient in {text[:100]}')
    return float(m[1])

def inspect(folder,apex_stride=1,spreadsheet_stride=20,mode='both'):
    groups={}
    for p in folder.glob('*.vtk'):
        m=re.fullmatch(r'(.+)\.(\d+)\.vtk',p.name)
        if m:groups.setdefault(m[1],[]).append(int(m[2]))
    if len(groups)!=1:raise ValueError('Expected exactly one VTK filename series')
    stem,steps=next(iter(groups.items()))
    feb=folder/(stem+'.feb')
    if not feb.exists():
        candidates=list(folder.glob('*.feb'))
        if len(candidates)!=1:raise ValueError('Cannot uniquely choose FEB file')
        feb=candidates[0]
    root=ET.parse(feb).getroot()
    config_path = folder / 'configuration.txt'
    try:
        config_text = config_path.read_text()
    except FileNotFoundError:
        dt = 0.5
        ts_source = 'default (configuration.txt missing)'
    else:
        dt = float(config_text.split()[0])
        ts_source = 'configuration.txt'
    if not math.isfinite(dt) or dt<=0:raise ValueError('Invalid configuration timestep')
    apex_steps=list(range(1,max(steps)+1,apex_stride))
    sheet_steps=sorted(n for n in steps if n>=1 and (n-1)%spreadsheet_stride==0)
    if mode in ('appex','both') and set(apex_steps)-set(steps):
        raise ValueError('Missing required apex snapshots: '+str(sorted(set(apex_steps)-set(steps))[:20]))
    if mode in ('spreadsheet','both'):
        if not sheet_steps:raise ValueError('No spreadsheet snapshots at selected steps')
        names=[f'{(n-1)*dt:04.0f}' for n in sheet_steps]
        if len(set(names))!=len(names):raise ValueError('Original rounded spreadsheet filenames would collide')
    return dict(folder=str(folder),feb=str(feb),prefix=stem+'.',ts=dt,ts_source=ts_source,apex_stride=apex_stride,spreadsheet_stride=spreadsheet_stride,
                kp_val=coefficient(root,'production_mechanosensitivity_injury_val'),
                kd_val=coefficient(root,'degradation_mechanosensitivity_injury_val'),
                ke_val=coefficient(root,'elastin_injury_val'),apex_steps=apex_steps,spreadsheet_steps=sheet_steps)

def main(default='both'):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/home/cwm49/project_pi_jdh24/cwm49/TAA_analysis'))
    p.add_argument('--output',type=Path)
    p.add_argument('--case',action='append')
    p.add_argument('--apex-stride',type=int,default=1)
    p.add_argument('--spreadsheet-stride',type=int,default=20)
    p.add_argument('--stride',type=int,help='Single-output override only; prohibited with --mode both')
    p.add_argument('--mode',choices=['appex','spreadsheet','both'],default=default)
    p.add_argument('--dry-run',action='store_true');p.add_argument('--overwrite',action='store_true')
    a=p.parse_args()
    if a.stride is not None:
        if a.mode=='both':p.error('Use --apex-stride and --spreadsheet-stride for combined runs')
        if a.mode=='appex':a.apex_stride=a.stride
        else:a.spreadsheet_stride=a.stride
    if not a.root.is_dir() or min(a.apex_stride,a.spreadsheet_stride)<1:p.error('Root must exist and strides must be positive')
    a.output=a.output or a.root/'Analysis_outputs_original'
    folders=sorted(f for f in a.root.iterdir() if f.is_dir() and f.name.startswith('TAA_') and (not a.case or f.name in a.case))
    if not folders or (a.case and set(a.case)-{f.name for f in folders}):p.error('Requested run folders missing')
    ids=[re.sub(r'^TAA_(?:rerun_|aneurysm_)?','',f.name) for f in folders]
    if a.mode in ('appex','both') and len(set(ids))!=len(ids):p.error('Folder names would produce duplicate apex output names; process separately with distinct --output directories')
    failed=[]
    for f in folders:
        try:
            info=inspect(f,a.apex_stride,a.spreadsheet_stride,a.mode);print(json.dumps(info),flush=True)
            if a.dry_run:continue
            ident=re.sub(r'^TAA_(?:rerun_|aneurysm_)?','',f.name)
            apex=a.output/'random_appex_360';sheet=a.output/'Processed'/(f.name+'_processed')
            targets=([apex/f'appex_data_{ident}.csv'] if a.mode in ('appex','both') else [])+([sheet/f'{f.name}_{(n-1)*info["ts"]:04.0f}.csv' for n in info['spreadsheet_steps']] if a.mode in ('spreadsheet','both') else [])
            if not a.overwrite and any(t.exists() for t in targets):raise ValueError('Outputs exist; --overwrite required')
            def args(stride):return (str(f)+os.sep,info['kp_val'],info['kd_val'],info['ke_val'],stride,info['ts'],info['prefix'])
            if a.mode in ('appex','both'):
                from make_appex_random import plot_data_over_time
                plot_data_over_time(*args(a.apex_stride),apex,f.name,ident)
            if a.mode in ('spreadsheet','both'):
                from make_spreadsheet_cwm2 import plot_data_over_time
                plot_data_over_time(*args(a.spreadsheet_stride),sheet,f.name,ident)
            meta=a.output/'metadata';meta.mkdir(parents=True,exist_ok=True)
            (meta/f'{f.name}_{a.mode}.json').write_text(json.dumps(info,indent=2))
        except Exception as e:
            failed.append(f.name);print(f'FAILED {f.name}: {e}',flush=True)
    if failed:raise SystemExit(1)

if __name__=='__main__':main()
