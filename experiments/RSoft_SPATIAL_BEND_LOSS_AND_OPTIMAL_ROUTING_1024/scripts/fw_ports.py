"""Follow-up local FDTD sweep. A single straight reference is used per
grid/polarization; all compact monitors are fixed in the laboratory frame.
"""
from fw_checked import *
from collections import Counter
from postbeam import db

def read(desc,run):
    d=run_case(desc,not run)
    if d is None:return None
    t=native_tmn(d)
    axes=np.loadtxt(d/'out.tmn',skiprows=3)
    assert len(t)==13 and axes[-1,0]>=desc.get('stop',150.)-.5 and np.isfinite(axes).all()
    log=(d/'log.txt').read_text(errors='replace')
    assert not any(x in log.lower() for x in ('error:','cannot open','file not found'))
    step=float(re.search(r'FDTD Auto Time Step = ([\d.]+)',log)[1])
    info=jread(d/'execution.json')
    p={j:t[i,m] for i,(j,m) in enumerate(zip([9,19,20,11,12,31,32,49,50,61,62,63,64],[1024,1024,128,1024,128]+[1024]*8),1)}
    assert min(p[19][0],p[61][0],p[49][0]+p[50][0])>.10
    stats=dict(tag=label(desc),**desc,raw=d.relative_to(S).as_posix(),cdt_um=step,final_ct_um=axes[-1,0],n_rows=len(axes),
             input_tm=p[61][0],input_odd=p[62][0],input_fund_pair=p[49][0]+p[50][0],input_launch=p[19][0],
             p2_tm=p[63][0],p2_odd=p[64][0],p2_fund_pair=p[31][0]+p[32][0],p2_launch=p[11][0],
             input_flux=p[20][0],p2_flux=p[12][0],elapsed_s=info['elapsed_s'],peak_rss=info['rss_max'],
             design_sha256=sha(d/'design.ind'),tmn_sha256=sha(d/'out.tmn'))
    (DEST/(label(desc)+'.ind')).write_bytes((d/'design.ind').read_bytes())
    print(utc(),label(desc),stats['input_tm'],stats['p2_tm'],flush=True)
    return stats,p
def tasks(limit):
    for grid,full,mode,angles in [(.24,False,'tm',[90.,40.,60.]),(.24,False,'wg',[90.]),
                         (.18,False,'tm',[90.,60.,40.]),(.24,True,'tm',[90.]),
                         (.15,False,'tm',[90.,60.,40.]),(.12,False,'tm',[90.,60.,40.]),
                         (.10,False,'tm',[90.,60.,40.])]:
        if grid<limit-1.e-6:continue
        case=dict(grid=grid,full=full,mode=mode,compact=True)
        yield [dict(case,angle=90.,pair=False)]+[dict(case,angle=a,pair=True) for a in angles]
def results(lim=.1,run=False):
    tests=cread(DEST/'attempts.csv')
    controls={t['mode']:t for t in tests if t['pair']=='False' and t['grid']=='0.24' and t['full']=='False'}
    assert set(controls)>={'odd','tm'}
    tm=controls['tm'];odd=controls['odd']
    # A y-half-domain integral is not an orthogonal six-vector projection. The
    # independent x-odd reference is orthogonal even in the half-domain.
    assert float(tm['input_tm'])>.1 and float(tm['input_odd_fraction'])<1.e-4
    assert abs(float(tm['input_tm'])-float(tm['input_fund_pair']))<.001
    assert float(odd['input_odd'])>.05 and float(odd['input_odd_fraction'])>.99
    assert float(odd['input_fund_pair'])<.001
    rows=[];observables=[]
    old={(float(r['angle_deg']),float(r['grid_um'])):float(r['excess_il_db'])
          for r in cread(RC/'03_fullwave_angle_sweep/p1_same_grid_center_observables.csv') if r['scope']=='fund' and r['port']=='P2'}
    for group in tasks(lim):
        ref=None
        for cfg in group:
            r=read(cfg,run)
            if not r:continue
            m,val=r;rows.append(m)
            cwrite(DEST/'compact_runs.csv',rows)
            if not cfg['pair']:
                ref=val;control=m
                if cfg['grid']==.24 and not cfg['full'] and cfg['mode']=='tm':
                    for k in ('input_tm','p2_tm','input_fund_pair','p2_fund_pair'):
                        assert abs(m[k]-float(tm[k]))<3.e-5,(k,m[k],tm[k])
                continue
            if ref is None:continue
            for label1,p_in,p_out in [('TM_overlap',[61],[63]),('fund_pair',[49,50],[31,32]),('launch_overlap',[19],[11]),('net_flux',[20],[12])]:
                def ratio(pack,k):return sum(pack[i][k] for i in p_out)/sum(pack[i][k] for i in p_in)
                def deembed(k):return float(db(ratio(val,k),ratio(ref,k)))
                ell=deembed(0);historical=old.get((cfg['angle'],cfg['grid']))
                observables.append(dict(angle_deg=cfg['angle'],grid_um=cfg['grid'],mode=cfg['mode'],full_y=cfg['full'],
                    port='P2',distance_um=10,observable=label1,relative_db=ell,
                    tail_change_db=abs(ell-deembed(2)),pair_ratio=ratio(val,0),ref_ratio=ratio(ref,0),
                    previous_default_fund_db=historical,difference_from_previous_db=None if historical is None or label1=='net_flux' else ell-historical,
                    pair_sha256=m['tmn_sha256'],ref_sha256=control['tmn_sha256']))
            print('through',cfg['angle'],cfg['grid'],cfg['mode'],observables[-4]['relative_db'],flush=True)
            cwrite(DEST/'fullwave_through.csv',observables)
    return rows,observables
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--through',type=float,default=.12);p.add_argument('--run',action='store_true')
    args=p.parse_args()
    with (HOME/'lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        results(args.through,args.run)

