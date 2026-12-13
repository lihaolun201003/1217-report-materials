"""Sweeps of native index slices, reference planes and solver settings."""
from study_jobs import *
from postbeam import read_field,CV
import traceback
def sections(h,seq,tier='M'):
    lead=CONFIGS[tier].get('lead',100.)
    physical=[(lead,0.,0.),*seq,(lead,0.,0.)]
    z=0
    for i,(L,kx,ky) in enumerate(physical):
        cut=z+.5*L
        a=job(f'idx_{h}_{i}',seq,tier,kind='slice',output='index',args=['index_profile=1',f'domain_min={cut:.9f}',f'domain_max={cut:.9f}','slice_display_mode=DISPLAY_CONTOURMAPXY'])
        a['plane']=dict(index=i,z=cut,kx=kx,ky=ky,source=h)
        yield a
        z+=L
def indices():
    db,core=selection()
    return [a for h in core for a in sections(h,db[h]['sequence'])]

def index_stats(a,d):
    x,y,n,z=read_field(d/'out.ipf');c=a['settings']; p=a['plane']
    xx,yy=np.meshgrid(x,y)
    gx=-1.503*p['kx'];gy=-1.503*p['ky']
    core=(abs(xx)<3.5-1.e-6)&(abs(yy)<3.5-1.e-6)
    cl=(abs(xx)>3.5+.00001)|(abs(yy)>3.5+.00001)
    mat=np.column_stack([np.ones(cl.sum()),xx[cl],yy[cl]])
    bg,fx,fy=np.linalg.lstsq(mat,n[cl],rcond=None)[0]
    n0=n-gx*xx-gy*yy
    eps=np.max(abs(n0[core]-1.5065)); dev=np.max(abs(n0[cl]-1.5))
    frac=(n0-1.5)/.0065
    area=np.sum(frac)*(x[1]-x[0])*(y[1]-y[0])
    width=frac[len(y)//2].sum()*(x[1]-x[0]);height=frac[:,len(x)//2].sum()*(y[1]-y[0])
    passed=bool(abs(z-p['z'])<.12 and abs(fx-gx)<8.e-8 and abs(fy-gy)<8.e-8
               and max(eps,dev)<.000006 and abs(width-7)<.008 and abs(height-7)<.008 and abs(area-49)<.05)
    return dict(id=p['source'],index=p['index'],tier=a['tier'],z_request_um=p['z'],z_output_um=z,expected_dn_dx=gx,expected_dn_dy=gy,fit_dn_dx=fx,fit_dn_dy=fy,
            cladding=bg,max_dn_core=eps,max_dn_clad=dev,width_um=width,height_um=height,area_um2=area,passed=passed,
            ipf_sha256=sha(d/'out.ipf'))

def serial(plan,tag,slot=8,solver_cap=9,cpu_threshold=90,preload=False):
    q=S/'queues'/tag;q.mkdir(exist_ok=True,parents=True)
    jwrite(q/'plan.json',plan,None)
    slot_for_worker[threading.get_ident()]=slot
    done=0;failed=[];rows=[]
    for a in plan:
        d=complete(a)
        if not d:
            while True:
                cpu=psutil.cpu_percent(interval=.5)
                mem=psutil.virtual_memory().available/2**30
                disk=shutil.disk_usage(S).free/2**30
                # Drop stale names after PID recycling during multi-hour Windows queues.
                if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
                active=sum(p.info['name'].lower() in ['bsimw32.exe','femsim.exe','fullwave.exe'] for p in psutil.process_iter(['name']))
                with (q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,active,done,len(plan),len(failed)])
                if (q/'stop').exists():return
                if preload:
                    state=jread(S/'queues/beam_mode/checkpoint.json')
                    if state['pending']<190 or state['failed'] or (S/'queues/beam_mode/stop').exists():
                        jwrite(q/'handoff.json',dict(utc=utc(),completed=done,failed=failed,total=len(plan),
                           pending_for_extension=len(plan)-done-len(failed)))
                        return
                if cpu<cpu_threshold and mem>1.55 and disk>10 and active<solver_cap and not (q/'pause').exists():break
                time.sleep(10)
            jwrite(q/'checkpoint.json',dict(utc=utc(),completed=done,failed=failed,total=len(plan),active=[a['name'],a['tier']]))
            state=execute(a)
            with (q/'journal.jsonl').open('a') as f:f.write(json.dumps([utc(),a['name'],a['tier'],state])+'\n')
            d=complete(a)
            if not d:
                failed.append([a['name'],a['tier'],state])
                print('failed',failed[-1],flush=True)
                if len(failed)>=3:break
                continue
        if a['kind']=='slice':
            r=index_stats(a,d);rows.append(r)
            if not r['passed']:
                print('check index',r,flush=True)
        done+=1
        if done%10==0 or done<8 or a['kind']!='slice':
            print(utc(),done,len(plan),a['name'],a['tier'],flush=True)
            if rows:cwrite(CV/'native_planes.csv',rows)
    if rows:cwrite(CV/'native_planes.csv',rows)
    jwrite(q/'checkpoint.json',dict(utc=utc(),completed=done,total=len(plan),failed=failed,active=[]))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--keys',nargs='+',default=['simcheck','anchors','reference_check','symmetries'])
    p.add_argument('--label',default='beam_controls')
    p.add_argument('--skip-indices',action='store_true')
    a=p.parse_args()
    probes=[] if a.skip_indices else indices()
    items=panel(a.keys)
    serial(items[:6]+probes+items[6:],a.label)

