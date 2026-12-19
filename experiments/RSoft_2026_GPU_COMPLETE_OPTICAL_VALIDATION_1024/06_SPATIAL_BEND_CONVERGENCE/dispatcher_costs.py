"""Census of queued and staged jobs. No launch and no results modified."""
import sys,math,json,os,csv
from prepare_migration import S,P,R,V,sha
sys.dont_write_bytecode=True
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import read,table,load
from collections import Counter
B=R/'07_COMPLETE_ROUTE_PROPAGATION'
def grid_size(cfg):
    dx=float(cfg['dx'])
    if 'x_min' in cfg:
        nx=round((cfg['x_max']-cfg['x_min'])/dx)+1;ny=round((cfg['y_max']-cfg['y_min'])/dx)+1
    else:
        nx=ny=round(cfg['pad']*2/dx)+1
    if cfg.get('bc')=='BC_PML':
        width=cfg.get('pml_width_x',cfg.get('pml_width_um',2.5))
        nx+=round(2*width/dx);ny+=round(2*width/dx)
    return nx,ny
def fft_steps(item,nref=None,phase=False):
    cfg=item['cfg'];n=2*round(cfg['half']/cfg['dx'])
    if phase:
        seq=item['seq'];suffix=sum(v[0] for v in seq[len(seq)//2+1:])
        samples=sum(v[0] for v in seq)+2*cfg['lead']+3*(suffix+cfg['lead'])
    else:
        samples=item['length_mm']*1000+2*cfg['lead']
        if item.get('type') not in ['one','prefix']:samples*=2
    points=(n*n if not item.get('type') else n*n*.5)
    return samples/cfg['ds']*points*math.log2(points)/(160**2*math.log2(160**2))
def gather():
    rows=[];batches=[]
    changed=P/'kbar/replacements.csv'
    superseded={r['original_id']:r['replacement_id'] for r in read(changed)
                if r['original_status']=='BLOCKED_SUPERSEDED'} if changed.exists() else {}
    for base in [P,B]:
        for suffix in ['queue','reserve']:
            for f in sorted(base.glob('*.'+suffix+'.jsonl')):
                specs=[json.loads(s) for s in f.read_text(encoding='utf-8-sig').splitlines() if s.strip()]
                for job in specs:
                    key=job['id'];d=R/job['cwd']
                    if not key.startswith(('bpm_','bnum_','phase_bend_','bfit_kbar_fft_')):continue
                    row=dict(id=key,cwd=job['cwd'],lane=job['lane'],priority=job['priority'],source=f.relative_to(R).as_posix(),
                          stage='READY' if suffix=='queue' else 'RESERVE',requested_threads=job['threads'],ram_mib=job['ram'],
                          m_equivalent_steps=None,fft_m_equivalent_steps=None)
                    if key.startswith('bpm_'):
                        if not (d/'case.json').exists():
                            row.update(category='migration',tier='migration',model='native_compatibility')
                        else:
                            q=load(d/'case.json');c=q['settings']
                            nx,ny=grid_size(c);nz=math.ceil(c['length_um']/c['dz'])+1
                            n=nx*ny*nz/193**2
                            method='vector' if c.get('vector') else ('vertical' if q['group']=='vertical' else 'scalar')
                            if c.get('order'):method=method+'_pade'+str(c['order'])+'_'+str(c.get('wa_solve','ADI'))
                            row.update(category=q['group'],name=q['name'],tier=q['tier'],model=method,
                                refid=q['reference'],dx_um=c['dx'],dz_um=c['dz'],z_length_um=c['length_um'],
                                nx_est=nx,ny_est=ny,nz_est=nz,m_equivalent_steps=n,points_per_step=nx*ny)
                    elif key.startswith('phase_bend_'):
                        x=load(d/'input.json');q=load(S/x['fft_folder']/'input.json')
                        row.update(category='phase_replay',tier='FFT_F',model='FFT',fft_m_equivalent_steps=fft_steps(
                                dict(cfg=q['options'],seq=q['sequence']),phase=True))
                    elif key.startswith('bfit_kbar_fft_'):
                        x=load(d/'input.json');short=x['mode']=='straight'
                        q=load(R/x['source']/'case.json')
                        if short:
                            count=2*q['settings']['length_um'];n=192
                        else:
                            c=load(S/x['legacy']/'input.json');z=c['sequence'];opt=c['options']
                            count=(2*q['settings']['length_um']+opt['lead']+sum(v[0] for v in z[:len(z)//2]))/opt['ds']
                            n=2*round(opt['half']/opt['dx'])
                        row.update(category='kbar_short' if short else 'kbar_bend',tier=q['tier'],model='FFT',
                           fft_m_equivalent_steps=count*n*n*math.log2(n)/(160**2*math.log2(160)),outputs=2)
                    else:
                        items=load(d/'input.json')['items']
                        row.update(category=items[0]['family'],tier=items[0]['scenario'],
                           model='DCT' if items[0].get('type') else 'FFT',fft_m_equivalent_steps=sum(fft_steps(v) for v in items),
                           outputs=sum(len(v['members']) for v in items))
                    if key in superseded:row.update(stage='SUPERSEDED',replacement=superseded[key])
                    rows.append(row)
                batch=[r for r in rows if r['source']==f.relative_to(R).as_posix()]
                for stage in sorted(set(q['stage'] for q in batch)):
                    eligible=[q for q in batch if q['stage']==stage]
                    batches.append(dict(source=f.relative_to(R).as_posix(),stage=stage,n=len(eligible),
                        native_m_steps=sum(r['m_equivalent_steps'] or 0 for r in eligible),
                        independent_fft_m_steps=sum(r['fft_m_equivalent_steps'] or 0 for r in eligible)))
    assert len(rows)==len({a['id'] for a in rows})
    table(P/'dispatcher_costs.csv',rows);table(P/'dispatcher_panels.csv',batches)
    print('tasks',Counter((a['lane'],a['stage']) for a in rows))
    for s in ('READY','RESERVE'):
        print(s,'M BPM steps',round(sum(r['native_m_steps'] for r in batches if r['stage']==s)),
             'equivalent FFT M steps',round(sum(r['independent_fft_m_steps'] for r in batches if r['stage']==s)))
if __name__=='__main__':gather()
