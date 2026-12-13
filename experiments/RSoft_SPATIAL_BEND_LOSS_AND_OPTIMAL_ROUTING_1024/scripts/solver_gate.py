"""Discover and verify the *actual* 3D wide-angle solver selected in CAD.
'Direct' in the old directory label does not imply the use of a direct solver.
wa_solve is the selector written by 2020.03 CAD, verified in a scratch project.
"""
from xt_native import execute_aux
from postbeam import *
from beam import make,exact_source
import cross_verified as cv
import argparse
DEST=CV/'solver_selection'
def draw(case,mode,h,pad,dz):
    if isinstance(case,(int,float)) or case=='reference':
        if case=='reference':L=1000.;raw=exact_source(make([[L,0,0]],dx=h,dz=dz,pad=pad,lead=0,order=2,pade_form='PADE_DIRECT'))
        else:
            cv.SET['local']=(h,dz,pad,0.)
            raw,L=cv.draw(float(case),'local')
    else:
        L=dz*24
        raw=exact_source(make([[L,1./15000,0.]],dx=h,dz=dz,pad=pad,lead=0,order=2,pade_form='PADE_DIRECT'))
    raw=raw.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    assert raw.count(b'pade_form = PADE_DIRECT')==1
    if mode=='alias':return raw,L
    key={'ADI':b'','Direct':b'wa_solve = PADE_DIRECT\n'}[mode]
    return raw.replace(b'pade_form = PADE_DIRECT\n',key),L

def do(case,mode,h,pad,dz,limit=None,reserve=.2):
    raw,L=draw(case,mode,h,pad,dz)
    if limit:
        assert case=='reference' and limit<=L
        L=math.ceil(limit/dz)*dz
        raw=raw.replace(b'1000.000000000000',f'{L:.12f}'.encode())
    desc=dict(case=case,mode=mode,dx=h,pad=pad,dz=dz,length_um=L,reserve_GiB=reserve)
    d,m=execute_aux(f'{mode}_{case}',raw,desc,label='bpm_logic',args=[f'monitor_step_size={dz}'])
    assert m['success'],(case,mode,m['rc'])
    report=(d/'log.txt').read_text(errors='replace').lower()
    adi='default 3d implementation' in report
    direct='direct solver is very computationally intensive' in report
    iters=all('kstep='+x+', average iterations =' in report for x in ('1','2'))
    p=read_monitor(d)
    assert abs(p[-1,0]-L)<dz+.01 and p[0,1]>.9999 and p.shape[1]==8
    row=dict(**desc,nxy=round(2*pad/h)+1,generic_warning=adi,direct_warning=direct,kstep=iters,seconds=m['elapsed_s'],
         rss_MB=m['rss_max']/2**20,steps=len(p)-1,launch=p[0,1],output=p[-1,1],output_oddx=p[-1,3],
         monitor_sha=sha(d/'out.mon'),field_sha=sha(d/'out.fld'),design_sha=sha(d/'design.ind'),local_dir=d.relative_to(S).as_posix())
    print(utc(),mode,case,'warnings',adi,direct,'sec',row['seconds'],'MiB',round(row['rss_MB'],1),flush=True)
    DEST.mkdir(exist_ok=True,parents=True)
    name=f'{mode}_{case}_{h}_{pad}_{dz}_{L:.2f}'
    (DEST/(name+'.ind')).write_bytes(raw)
    return row,d,p

def pilot():
    data=[];probes=[]
    for mode in ['alias','ADI','Direct']:
        r,d,m=do('index_ramp',mode,.35,17.5,.5)
        data.append(r);probes.append(m)
        cwrite(DEST/'cli_selector.csv',data)
    # The quick-start generic warning occurs even for a Direct file. CAD,
    # the input deck and the two solver iteration records identify this engine.
    for a in data[:2]:assert not a['kstep']
    assert data[2]['kstep']
    assert data[0]['monitor_sha']==data[1]['monitor_sha'] and data[0]['field_sha']==data[1]['field_sha']
    assert data[2]['monitor_sha']!=data[1]['monitor_sha']
    diff=[np.max(abs(a[:,1:5]-probes[0][:,1:5])) for a in probes[1:]]
    assert diff[0]==0 and diff[1]>0
    jwrite(DEST/'solver_gate.json',dict(software='BeamPROP 2020.03',deck_control='pade_order = 2',
        label_remapping={'direct22':'ADI (2,2)','direct (xyz)':'ADI (2,2)','crossing F/M/U':'ADI (2,2)'},
        cad_path='Run > Go > Advanced > Pade / Wide-Angle Order > Opts > Wide-Angle Solver (3D)',
        alias='pade_form = PADE_DIRECT',actual_symbol='wa_solve = PADE_DIRECT',alias_identical_to_omission=True,
        max_powers_delta_with_default=diff[0],max_powers_delta_with_direct=diff[1]))
    return data

def panel(h,pad,dz,angles):
    rows=[];full=[];results=[];p0={}
    for mode in ['ADI','Direct']:
        reserve=max(.19,.12*((2*pad/h+1)/101.)**2.7)
        length=max(draw(i,mode,h,pad,dz)[1] for i in angles)
        for case in ['reference',*angles]:
            a,d,x=do(case,mode,h,pad,dz,length if case=='reference' else None,reserve)
            assert a['kstep']==(mode=='Direct')
            full.append(a)
            if case=='reference':ref=x;key=a['monitor_sha'];continue
            rr=ref[:len(x)];assert np.max(abs(x[:,0]-rr[:,0]))<1.e-6
            vals={}
            for scope,cols in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
                v=x[:,cols].sum(1);w=rr[:,cols].sum(1)
                y=-10*np.log10(v/v[0]*w[0]/w)
                vals.update({scope+'_db':y[-1],scope+'_tail_db':np.ptp(y[x[:,0]>=x[-1,0]-5])})
                if mode=='ADI':p0[case,scope]=y[-1]
                else:vals[scope+'_minus_ADI_db']=y[-1]-p0[case,scope]
            obs=dict(**a,**vals,ref_sha=key)
            rows.append(obs)
            cwrite(DEST/f'observations_{h}_{pad}_{dz}.csv',rows)
            cwrite(DEST/f'runs_{h}_{pad}_{dz}.csv',full)
            print('through',mode,case,vals,flush=True)
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--panel',nargs='+',type=float)
    a=p.parse_args()
    if a.panel:panel(*a.panel[:3],a.panel[3:])
    else:pilot()

