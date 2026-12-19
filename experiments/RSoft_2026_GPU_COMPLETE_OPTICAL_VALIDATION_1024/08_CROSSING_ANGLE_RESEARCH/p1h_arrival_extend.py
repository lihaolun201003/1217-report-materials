"""Near-cutoff H experiment. Retain primitive, source, mesh, and all scalar monitors."""
from p1h_arrival import *
TARGET_CT=340.
CASES=('fw_35_g270t190p2h1d81875','fw_40_g270t190p2h1d81875','fw_64.32071138_g270t190p2h1d81875','fw_90_g270t190p2h1d81875')
def plan():
    current=load_jobs();native={r['id']:r for r in rows(GL/'p1h_all_native.csv')}
    refs={r['case_id']:r for r in rows(GL/'p1h_all_pairs.csv')if r['family']=='H'}
    meta={(r['case_id'],r['role']):r for r in rows(GL/'p1h_all_input_references.csv')if r['family']=='H'}
    jobs={};rows0=[];registry={}
    for i,cid in enumerate(CASES):
        c=refs[cid]
        prior=refs.get(cid.replace('t190','t240'))
        for role in ROLES:
            j=c[role];d=ROOT/native[j]['cwd'];old=(d/'design.ind').read_bytes()
            row=meta[cid,role]
            assert sha(old)==native[j]['design_2026_sha256'] and j==row['task']
            data,n=re.subn(rb'(?m)^fdtd_stop_time = 190\s*$',b'fdtd_stop_time = 340',old)
            assert n==1 and data.replace(b'fdtd_stop_time = 340',b'fdtd_stop_time = 190')==old
            v=info(data.decode('ascii'),{})
            assert v['ct']==TARGET_CT and v['conservative_margin']>150+2*8*1.31
            md={p.name:sha(p)for p in d.glob('mode_*.m00')}
            assert len(md)==6 and uid(md)==native[j]['auxiliary_set_sha256']
            name='p1h_delay_'+('blank'if role=='control'else f"a{round(float(c['angle_deg'])*1000)}")
            wd=TIME/'runs'/name
            signature=uid(dict(ind=sha(data),modes=md,cmd=ARG))
            record=dict(id=name,cwd=wd.relative_to(ROOT).as_posix(),old_task=j,role=role,new_ct_um=TARGET_CT,
              original_ct_um=190.,original_sha=sha(old),new_sha=sha(data),basis_sha=uid(md),physical_key=signature)
            if name not in jobs:
                once(wd/'design.ind',data)
                for file in md:
                    if not (wd/file).exists():os.link(d/file,wd/file)
                    assert sha(wd/file)==md[file]
                once(wd/'meta.json',json.dumps(dict(**record,timing=v),indent=2)+'\n')
                assert current[j][1]['cmd']==ARG
                jobs[name]=dict(id=name,lane='gpu',cmd=ARG,cwd=record['cwd'],expects=['out.tmn','log.txt','out.txt'],
                     priority=19.48+len(jobs)*.0005,ram=290,vram=425,threads=1,native_threads=1,profile='home',
                     timeout=32000,group='p1h_delay',limit=3,gpu_limit=3,physical_input_key=signature,
                     precision_requested='single',launch_scope='global_and_local',deps=[])
                registry[name]=record
            else:assert record==registry[name]
            rows0.append(dict(**record,case_id=cid,angle_deg=float(c['angle_deg']),h=.27,dt=.081875,
              predicted_delay_um=v['estimated_ct'],high_delay_um=v['conservative_ct'],margin=v['nominal_margin'],
              initial_cutoff=190.,second_cutoff=240.,second_task=prior[role]if prior else None,
              aperture_clearance_um=row['min_modal_other_core_gap_um'],
              edit_scope='fdtd_stop_time only',no_absolute_xt=True))
    assert len(jobs)==5 and len(set(t['physical_input_key']for t in jobs.values()))==5
    assert not any(v[1].get('physical_input_key')==q['physical_input_key']and k!=q['id']for k,v in current.items()for q in jobs.values())
    output(TIME/'extended_roles.csv',rows0)
    print('H time only',len(jobs),'jobs',len(rows0),'roles')
    if '--register'in sys.argv:emit('p1h_delay',list(jobs.values()))
if __name__=='__main__':plan()

