"""Repeat the historical vertical S-bend decks with verified global file launch.
The physical inputs are archived beside the script inputs; no private paths.
"""
from xt_native import execute_aux
from postbeam import *
from history_check import raw_projection
from beam import exact_source
import argparse
DECKS=ROOT/'02_native_rsoft_models'/'lab'
V1={int(r['height_um']):r for r in cread(RF/'optical_database/s_bend_loss_final.csv')}
def extract(src):
    DECKS.mkdir(exist_ok=True,parents=True)
    for h,r in V1.items():
        for kind in ['bend','straight']:
            f=r['path_'+kind].split(':')
            d=src/('RSoft_OPTICAL_VALIDATION_PHASE'+('2' if len(f)>1 else '3'))/f[-1]
            s=(d/'design.ind').read_text(encoding='ascii')
            assert not any(q in s for q in ['\\',':','/'])
            assert all(sha(BASIS/b)==sha(d/b) for b in BFILES)
            design=exact_source((s.rstrip()+'\n').encode())
            (DECKS/f'{h}_{kind}.ind').write_bytes(design)

def evaluate(folders,h):
    r=V1[h];vals=[]
    for tag in ('bend','straight'):
        d=folders[tag]
        mon=np.loadtxt(d/'out.mon',skiprows=5)
        assert mon.shape[1] in (5,8) and np.all(np.isfinite(mon)) and np.all(np.diff(mon[:,0])>0) and mon[:,1:5].min()>=0
        power=powers(mon)
        assert mon[0,1]>.9999 and np.ptp(mon[:,0])>1700
        assert np.max(power[:,1]-power[:,2])<.002,(h,np.max(power[:,1]-power[:,2]))
        a,b,win,z=raw_projection(d/'out.fld',h if tag=='bend' else 0.)
        assert abs(z-mon[-1,0])<.01
        g=np.flatnonzero(mon[:,0]>=z-75)
        assert len(g)==76
        matched=np.searchsorted(mon[:,0],float(r[tag+'_z_last']))
        vals.append(dict(end=power[-1],launch=power[0],raw=[a,b,win],z=z,tail=power[g],last=power[matched],
               field_sha256=sha(d/'out.fld'),mon_sha256=sha(d/'out.mon')))
    x,y=vals
    v=db(x['end']/x['launch'],y['end']/y['launch'])
    w=db(x['raw'],y['raw'])
    t=db(x['last'],y['last'])
    span=np.ptp(db(x['tail'],y['tail']),axis=0)
    assert max(abs(w[:2]-v[:2]))<.001
    res=dict(id=f'V{h}',height_um=h,dx_um=r['dx_um'],dz_um=r['dz_um'],pad_um=r['pad_um'],launch=x['launch'][0],
         ref_launch=y['launch'][0],z_um=x['z'],ref_z_um=y['z'],window_db=v[2],
         folder=folders['bend'].relative_to(S).as_posix(),ref_folder=folders['straight'].relative_to(S).as_posix(),
         mon_sha256=x['mon_sha256'],reference_sha256=y['mon_sha256'],field_sha256=x['field_sha256'],ref_field_sha256=y['field_sha256'])
    for i,sc in enumerate(['fund','guided']):
        legacy=float(r['l'+sc+'_db'])
        res.update({sc+'_db':v[i],sc+'_v1_db':legacy,sc+'_change_from_v1_db':v[i]-legacy,
            sc+'_same_plane_change_db':t[i]-legacy,sc+'_projection_delta_db':w[i]-v[i],sc+'_tail_span_db':span[i]})
    return res

def run():
    results=[]
    for h in [50,100,200,300,150,400,250,350,450,700]:
        paths={}
        for tag in ('straight','bend'):
            raw=(DECKS/f'{h}_{tag}.ind').read_bytes()
            path,r=execute_aux(f'V{h}_{tag}',raw,dict(height=h,geometry=tag),args=['monitor_step_size=1'],label='lab')
            if not r['success']:
                print('failure',h,tag,r['errors'],flush=True);break
            paths[tag]=path
        if len(paths)==2:
            try:
                record=evaluate(paths,h)
                print(h,record['fund_db'],record['guided_db'],record['fund_change_from_v1_db'],flush=True)
                results.append(record)
                cwrite(NR/'vertical_laboratory.csv',results)
            except Exception:
                import traceback
                print(traceback.format_exc(),flush=True)
                if len(results)==0:raise
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--extract',type=Path);p.add_argument('--run',action='store_true')
    a=p.parse_args()
    if a.extract:extract(a.extract)
    if a.run:run()

