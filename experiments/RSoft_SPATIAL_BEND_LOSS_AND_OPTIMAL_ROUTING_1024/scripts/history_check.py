"""Independent local replay of the ten v1 C records and board support inventory.
Only a relative hash index is exported. Source trees are read-only.
"""
from postbeam import *
from legacy import *
import re
from itertools import islice
import argparse

AUD=ROOT/'00_baseline_audit'

def raw_projection(f,offset):
    bases=[]
    for b in BFILES:
        assert sha(f.parent/b)==sha(BASIS/b)
        x,y,v,z=read_field(BASIS/b)
        bases.append(RegularGridInterpolator((x,y),v.T,bounds_error=False,fill_value=0))
    with f.open() as stream:
        stream.readline();stream.readline()
        nx,xmin,xmax,z,kind,*_=stream.readline().split()
        ny,ymin,ymax,*_=stream.readline().split()
        assert kind=='OUTPUT_AMP_PHASE_3D'
        x=np.linspace(float(xmin),float(xmax),int(nx));y=np.linspace(float(ymin),float(ymax),int(ny))
        dA=(x[1]-x[0])*(y[1]-y[0])
        gram=np.zeros((3,3));c=np.zeros(3,complex);win=0.
        for i in range(0,len(x),80):
            seg=x[i:i+80]
            vals=np.loadtxt(islice(stream,len(seg)),ndmin=2)
            assert vals.shape==(len(seg),len(y)*2)
            w=(vals[:,::2]*np.exp(1j*np.radians(vals[:,1::2]))).ravel()
            win+=np.vdot(w,w).real*dA
            if max(seg)<offset-24 or min(seg)>offset+24:continue
            xx,yy=np.meshgrid(seg-offset,y,indexing='ij')
            B=np.array([b((xx,yy)).ravel() for b in bases])
            c+=B@w*dA
            gram+=B@B.T*dA
        assert not stream.read().strip()
    eig,u=np.linalg.eigh(gram)
    assert min(eig)>.90 and np.isfinite(win)
    p=abs((u/np.sqrt(eig))@u.T@c)**2
    return p[0],p.sum(),win,float(z)

def verify_reuse(history):
    assert history.is_dir()
    rows=[];raw=[]
    for r in cread(RF/'optical_database/s_bend_loss_final.csv'):
        h=int(r['height_um']);sample=[]
        for kind in ['bend','straight']:
            f=r['path_'+kind].split(':')
            path=history/('RSoft_OPTICAL_VALIDATION_PHASE'+('2' if len(f)>1 else '3'))/f[-1]
            design=(path/'design.ind').read_text()
            p={k.strip():v.strip() for line in design.splitlines() if ' = ' in line and not line.startswith('\t') for k,v in [line.split(' = ',1)]}
            for k,v in dict(width=7,height=7,free_space_wavelength=1.31,delta=.0065,background_index=1.5,dimension=3,vector=0).items():
                assert abs(float(p[k])-v)<1e-10
            for n in ['design.ind',*BFILES,'out.fld','out.mon','log.txt']:
                x=path/n
                raw.append(dict(id=f'V{h}_{kind}',source='local_phases',relative_path=x.relative_to(history).as_posix(),bytes=x.stat().st_size,sha256=sha(x)))
            mon=np.loadtxt(path/'out.mon',skiprows=5)
            u=mon[-1,[1,3,4]]
            pf,pg,w,z=raw_projection(path/'out.fld',h if kind=='bend' else 0.)
            sample.append(np.array([u[0],sum(u),pf,pg,mon[-1,0],z,w]))
        a,b=sample
        m=db(a[:4],b[:4])
        expected=[float(r[k]) for k in ['lfund_db','lguided_db','lfund_final_field_db','lguided_final_field_db']]
        err=max(abs(m-expected))
        assert err<1.e-8 and abs(a[4]-float(r['bend_z_last']))<1.e-7 and abs(b[4]-float(r['straight_z_last']))<1.e-7,(h,m,expected)
        # v1 records global z (projected span for the bend), with monitors every 25 um.
        beta=math.acos(1-h/30000.)
        assert max(abs(a[5]-200-30000*math.sin(beta)),abs(b[5]-200-30000*beta))<float(r['dz_um'])+.12
        assert max(abs(a[5]-a[4]),abs(b[5]-b[4]))<25.1
        rows.append(dict(height_um=h,fund_db=m[0],guided_db=m[1],field_fund_db=m[2],field_guided_db=m[3],
                    monitor_z_um=a[4],ref_monitor_z_um=b[4],field_z_um=a[5],ref_field_z_um=b[5],max_replay_error_db=err,field_minus_monitor_db=m[2]-m[0]))
        print('V',h,round(m[0],7),round(m[1],7),err,flush=True)
    cwrite(AUD/'v1_field_replay.csv',rows)
    cwrite(AUD/'local_historical_hashes.csv',raw)
def support():
    old=old_boards(); legacy=old_budgets()
    vertical={int(r['height_um']):r for r in cread(RF/'optical_database/s_bend_loss_final.csv')}
    inventory=cread(G/'planar_domains.csv')
    rows=[];histcheck=[]
    for tag in [*HIST,*BOARDS,'LIB']:
        pool=old[tag] if tag in HIST else routes(BOARDS[tag]) if tag in BOARDS else [r for g in lib() for r,src in g]
        types=Counter();groups=0;hs=Counter();gaps=[];special=set()
        for r in pool:
            groups+=len(list(planar_groups(r)))
            for p in r['parts']:
                k=p['kind'];types[k]+=1
                if k=='transition':
                    v=abs(p['z0']-p['z1'])*1000;h=round(v);hs[h]+=1
                    if h not in vertical or abs(v-h)>1e-5 or abs(p['radius_mm']-15)>1.e-8:gaps.append([r['route_id'],h])
                if k not in ['flat','transition']:special.add(key(p))
        assert not gaps
        b=[r for r in inventory if r.get(tag)]
        assert sum(int(r[tag]) for r in b)==groups
        row=dict(board=tag,n_routes_or_options=len(pool),**{k:types[k] for k in ('flat','transition','skew_turn','through_ramp','long_ramp')},
              distinct_special=len(special),exact_v1_C=types['transition']-len(gaps),unmatched_C=len(gaps),vertical_histogram=dict(sorted(hs.items())),
              planar_blocks=groups,distinct_planar_groups=len(b),v1_planar='radiation_envelope_only',
              v1_v2_special_support='none' if special else 'not_applicable')
        if tag in HIST:
            budgets=[legacy[tag,r['route_id'],'fund'] for r in pool]
            for key1 in ['crossing_event_count','v2_replaced_events','v2_angle_uncovered_events','v2_geometry_native_candidate_events']:
                row[key1]=sum(int(v[key1]) for v in budgets)
            for sc in ['fund','guided']:
                for r in pool:
                    v=legacy[tag,r['route_id'],sc]
                    d=sum(part_length(q) for q in r['parts'])*.005-float(v['propagation_db'])
                    vloss=sum(float(vertical[round(1000*abs(p['z0']-p['z1']))]['l'+sc+'_db']) for p in r['parts'] if p['kind']=='transition')
                    histcheck.append((d,vloss-float(v['complete_lift_db'])))
        else:row.update(crossing_event_count=0,v2_replaced_events=0,v2_angle_uncovered_events=0,v2_geometry_native_candidate_events=0)
        rows.append(row)
    err=np.max(abs(np.array(histcheck)),axis=0)
    assert max(err)<1.e-7,err
    cwrite(AUD/'coverage_before.csv',rows)
    jwrite(AUD/'legacy_component_check.json',dict(records=len(histcheck),max_abs_propagation_error_db=err[0],max_abs_vertical_error_db=err[1]))
    print('component parity',len(histcheck),err,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--history',type=Path)
    a=p.parse_args()
    if a.history:verify_reuse(a.history)
    support()

