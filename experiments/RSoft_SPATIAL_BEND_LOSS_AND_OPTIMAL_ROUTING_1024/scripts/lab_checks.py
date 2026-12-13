"""Grid, boundary, and transverse reflection tests of the high-frequency C anchors."""
from lab import *
import re,psutil
SUB=DECKS/'checks'
TESTS=[
  (50,'reflected',.2,1.,24.),(50,'half_step',.2,.5,24.),(100,'half_step',.2,.5,24.),
  (50,'wide',.2,1.,32.),(50,'grid',.125,1.,24.),(100,'grid',.125,1.,24.),
  (150,'alternate',.2,1.,24.),(200,'alternate',.2,1.,24.),
  (50,'both',.125,.5,24.),(100,'both',.125,.5,24.)]
def specimen(h,label,dx,dz,pad,bend):
    raw=(DECKS/f'{h}_{"bend" if bend else "straight"}.ind').read_text()
    direction=-1. if label=='reflected' and bend else 1.
    offset=h*direction if bend else 0.
    if direction==-1.:
        def turn(m):return m[1]+str(-float(m[2]))
        raw,n=re.subn(r'((?:(?:begin|end)\.x|arc_[if]angle) = )([-0-9.]+)',turn,raw)
        assert n==12
    for k,v in dict(grid_size=dx,grid_size_y=dx,step_size=dz,
                 boundary_min=min(offset,0)-pad,boundary_max=max(offset,0)+pad,
                 boundary_min_y=-pad,boundary_max_y=pad,slice_output_format='OUTPUT_NONE').items():
        raw,n=re.subn(r'^'+k+' = .*$',k+' = '+str(v),raw,flags=re.M)
        assert n==1
    return raw.encode('ascii'),offset
def charge(t,run=False):
    h,label,dx,dz,pad=t
    vals=[];data={};base=next(r for r in cread(NR/'vertical_laboratory.csv') if r['id']=='V'+str(h))
    for bent in [False,True]:
        kind='bend' if bent else 'straight'
        name=f'V{h}_{label}_{kind}'
        if label=='reflected' and not bent:
            d=S/base['ref_folder'];m=jread(d/'execution.json')
            raw=(DECKS/f'{h}_straight.ind').read_bytes()
            center=0.
        else:
            raw,center=specimen(*t,bent)
            (SUB/(name+'.ind')).write_bytes(raw)
            if run:
                d,m=execute_aux(name,raw,dict(id=h,case=label,bend=bent,h=dx,dz=dz,pad=pad),
                         label='lab_checks',args=[f'monitor_step_size={dz}'])
            else:
                files=[p for p in (S/'lab_checks'/name).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(raw) and jread(p)['success']]
                if not files:return None
                m=jread(files[-1]);d=files[-1].parent
        assert m['success'] and sha(raw)==m['design_sha256']
        assert all(sha(d/f)==m['outputs'][f] for f in ['design.ind','out.fld','out.mon'])
        q=np.loadtxt(d/'out.mon',skiprows=5)
        assert np.isfinite(q).all() and q[0,1]>.9999 and np.all(np.diff(q[:,0])>0)
        pp=powers(q)
        assert np.max(pp[:,1]-pp[:,2])<.002
        a=project(d/'out.fld',center)
        filep=np.array([a['file_'+k] for k in ('fund','guided','window')])
        data[kind+'_sha256']=sha(d/'out.mon')
        data[kind+'_field_sha256']=sha(d/'out.fld')
        data[kind+'_local']=d.relative_to(S).as_posix()
        data[kind+'_port_um']=float(q[-1,0])
        vals.append((pp[-1]/pp[0],filep,pp[-1-round(75/dz):]/pp[0]))
    a,b=vals
    loss=db(b[0],a[0]);raw=db(b[1],a[1]);tail=np.ptp(db(b[2],a[2]),axis=0)
    assert max(abs(raw[:2]-loss[:2]))<.001
    row=dict(id='V'+str(h),test=label,dx=dx,dz=dz,pad=pad,**data)
    for j,k in enumerate(['fund','guided','window']):
        row[k+'_db']=loss[j];row[k+'_difference_db']=loss[j]-float(base[k+'_db'])
        row[k+'_tail_span_db']=tail[j];row[k+'_file_delta_db']=raw[j]-loss[j]
    print(h,label,loss[0],row['fund_difference_db'],loss[1],row['guided_difference_db'],flush=True)
    return row

def main(args):
    if args.wait:
        while len(cread(NR/'vertical_laboratory.csv'))<10:time.sleep(35)
    SUB.mkdir(parents=True,exist_ok=True)
    rows=[]
    for t in TESTS:
        q=charge(t,args.run)
        if q:
            rows.append(q)
            cwrite(CV/'vertical_controls.csv',rows)
        elif args.final:raise AssertionError(t)
    if args.final:assert len(rows)==len(TESTS)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['run','wait','final']:p.add_argument('--'+k,action='store_true')
    main(p.parse_args())

