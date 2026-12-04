"""After run_complex.py, refine the selected 10 um diagnostic and its parallel calibration."""
import run_complex as m
import hashlib,json,numpy as np
ROOT=m.HERE
def main():
    c=m.cases()[0]
    par=dict(c,id='parallel_h10',angle=0)
    todo=[(c,.5,.75,26,False),(c,.5,.375,26,False),(c,.5,.75,32,False),(c,.35,.5,28,False),(c,.35,.5,28,True),(par,.5,.75,26,False)]
    records=[]; basis={}
    deps=hashlib.sha256((ROOT/'run_complex.py').read_bytes()+__file_bytes()).hexdigest()+m.scipy.__version__+np.__version__
    for g,h,dz,pad,reverse in todo:
        sig=hashlib.sha256((deps+json.dumps([g,h,dz,pad,reverse],sort_keys=True)).encode()).hexdigest()
        path=ROOT/'cases'/(g['id']+'_ref_'+sig[:16]+'.json')
        if path.exists():v=json.loads(path.read_text())
        else:
            if h not in basis:basis[h]=m.basis(h)
            v=m.sim(g,h,dz,pad,reverse,*basis[h])
            v.update(input_sha256=sig,utc=m.utc(),numpy=np.__version__,scipy=m.scipy.__version__)
            m.dump(path,v)
        v['file']=str(path.relative_to(m.L));records.append(v)
    tab=m.read_csv(m.L/'vertical_crossing_coupling.csv')
    row=next(r for r in tab if r['case']==c['id'])
    old=json.loads((m.L/row['source_fine']).read_text())
    a,b,d,f,rec,p=records
    db=lambda x,y:abs(10*np.log10(x/y))
    val=lambda r:r['cross_00_pair_control'][0]
    back=lambda r:r['cross_00_pair_control'][1]
    runset=[old,a,b,d,f,rec]
    sens=[val(r) for r in runset]
    cal_db=[]
    for ht in [0.0006289420529239154,0.0006296579043798367]:
        cal_db.append(db(val(p),np.sin(500*ht)**2))
    gdiff=db(val(a),val(f));zcheck=db(val(a),val(b));padcheck=db(val(a),val(d))
    bgr=min(10*np.log10(val(r)/back(r)) for r in runset);spread=db(max(sens),min(sens))
    accepted=(spread<=3 and bgr>=10 and val(f)>=1e-12 and max(cal_db)<=1)
    row.update(evidence='B' if accepted else 'D',record_type='refined independent scalar propagation engineering candidate' if accepted else 'refined independent scalar numerical diagnostic',power_pair_00=val(f),power_control_00=back(f),power_pair_odd_x=f['cross_odd_x_pair_control'][0],power_pair_odd_y=f['cross_odd_y_pair_control'][0],power_control_odd_x=f['cross_odd_x_pair_control'][1],power_control_odd_y=f['cross_odd_y_pair_control'][1],
        source_coarse=a['file'],source_fine=f['file'],source_reciprocal=rec['file'],p_00_engineering_candidate=val(f) if accepted else '',p_00_numerical_sensitivity_low=min(sens) if accepted else '',p_00_numerical_sensitivity_high=max(sens) if accepted else '',grid_step_padding_change_db=gdiff,reciprocal_change_db=db(val(f),val(rec)),min_pair_over_control_db=bgr)
    m.write_csv(m.L/'vertical_crossing_coupling.csv',tab)
    m.dump(ROOT/'refinement.json',dict(utc=m.utc(),case=c['id'],accepted=bool(accepted),power_00=val(f),power_range_refinement=sens,spread_07_to_035_db=spread,discretization_fine_db=gdiff,step_only_db=zcheck,padding_only_db=padcheck,min_pair_over_control_db=bgr,
        parallel_500um_BPM_power=val(p),deviation_from_historical_FemSIM_split_db=cal_db,refinement_paths=[r['file'] for r in records],count=6,max_rss_mib=max(r['rss_mib'] for r in records),min_free_gib=min(r['free_gib'] for r in records),min_disk_free_gib=min(r['disk_free_gib'] for r in records),sum_wall_s=sum(r['elapsed_seconds'] for r in records)))
    print((ROOT/'refinement.json').read_text(),flush=True)
def __file_bytes():return (ROOT/'refine_complex.py').read_bytes()
if __name__=='__main__':main()
