"""Re-extract old scalar power ratios and receiver-window diagnostics. No simulation is launched."""
from audit_common import *
for name in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
import numpy as np
NR=S/'03_real_geometry_simulations'
BASIS=EX/'RSoft_OPTICAL_VALIDATION_PHASE3/00_baseline_audit/reference_fields'
EDGE=S/'06_physical_mechanism/escape'
def selected_mon(path,indices=()):
    with path.open('rb') as f:
        header=[f.readline().strip() for _ in range(5)]
        assert b'FILE_POWER' in header[2] and b'TOTAL_POWER' in header[2]
        def decode(row):
            v=[float(s) for s in row.split()]
            assert len(v) in (5,8) and min(v[1:5])>=0 and all(math.isfinite(i) for i in v)
            return v
        start=f.tell()
        first=decode(f.readline())
        assert first[0]==0
        f.seek(0,2);f.seek(max(start,f.tell()-4096))
        tail=f.read().strip().splitlines()
        last=decode(tail[-1])
        selected={}
        if indices:
            f.seek(start)
            for j,line in enumerate(f):
                if j in indices:
                    selected[j]=decode(line)
                    if len(selected)==len(indices):break
            assert set(selected)==indices
    return first,last,selected
def powers(v):return [v[1],v[1]+v[3]+v[4],v[2]]
def read_pairs():
    mat={}
    for file in ['beam_pairs.csv','supplement/monitor_pairs.csv','vertical_laboratory.csv']:
        for r in rows(NR/file):
            key=(r['id'],r.get('tier','lab'));assert key not in mat
            mat[key]=r
    requests=defaultdict(set);joined=[]
    for kind in ['all_pairs_join','supplement_pairs_join']:
        for r in rows(S/f'evidence/audit/{kind}.csv'):
            k=(r['id'],r['tier'])
            record=mat[k]
            if r['tier']!='lab':requests[r['straight']].add(int(record['ref_row']))
            else:requests[r['straight']]
            assert r['case'].casefold()==record.get('path',record.get('folder')).casefold()
            assert r['straight'].casefold()==record.get('ref_path',record.get('ref_folder')).casefold()
            assert sha(RAW/r['case']/'design.ind')==r['deck']
            assert sha(RAW/r['straight']/'design.ind')==r['reference_deck']
            joined.append((kind,k,r))
    assert len(mat)==len(joined)==629
    refs={key:selected_mon(RAW/key/'out.mon',ind)for key,ind in requests.items()}
    data=[]
    for kind,k,r in joined:
        src=mat[k]
        a,b,_=selected_mon(RAW/r['case']/'out.mon')
        c,d,x=refs[r['straight']]
        if k[1]!='lab':
            d=x[int(src['ref_row'])]
            assert b[0]==d[0]==float(src['z_end_um'])
        else:assert b[0]==float(src['z_um']) and d[0]==float(src['ref_z_um'])
        assert abs(a[1]-c[1])<1e-6
        row=dict(id=k[0],tier=k[1],pair_source=kind,sample_dir=r['case'],reference_dir=r['straight'],
                 monitor_sha256=r['monitor'],reference_sha256=r['reference_monitor'],sample_z_um=b[0],reference_z_um=d[0],
                 normalization='endpoint normalized to own launch' if k[1]=='lab' else 'same z in matching straight')
        for j,scope in enumerate(['fund','guided','window']):
            ratio=powers(b)[j]/powers(d)[j]
            if k[1]=='lab':ratio*=powers(c)[j]/powers(a)[j]
            loss=-10*math.log10(ratio)
            original=float(src[scope+'_db'])
            row.update({scope+'_ratio':ratio,scope+'_replay_db':loss,scope+'_difference_db':loss-original})
        data.append(row)
    cwrite('historical_pair_replay_629.csv',data)
    checks={s:max(abs(r[s+'_difference_db'])for r in data)for s in ['fund','guided','window']}
    assert max(checks.values())<1e-9,checks
    return dict(verified_pairs=len(data),main_pairs=609,main_cartesian_vertical_pairs=10,supplemental_pairs=10,unique_reference_dirs=len(refs),max_abs_replay_error_db=checks)
def scalar(p):
    with p.open('r',encoding='ascii') as f:
        f.readline();f.readline()
        nx,l,u,z,kind,*_=f.readline().split()
        ny,b,t,*_=f.readline().split()
        assert (nx,ny)==('193','193') and (float(l),float(u),float(b),float(t))==(-24.,24.,-24.,24.)
        v=np.loadtxt(f).reshape(193,193,-1).transpose(1,0,2)
    if kind=='OUTPUT_REAL_3D':return v[:,:,0].astype(complex),float(z)
    assert kind=='OUTPUT_AMP_PHASE_3D'
    return v[:,:,0]*np.exp(1j*np.deg2rad(v[:,:,1])),float(z)
def receiver_window():
    # All nine files are on the same 193 x 193 grid as the real scalar basis.
    # Weighted QR removes modal non-orthogonality independently of the archived Gram implementation.
    phi=np.column_stack([scalar(BASIS/f'basis{j}.dat')[0].ravel() for j in range(3)])
    weights={}
    for choice,end_weight in [('uniform',1.),('trapezoid',.5),('inner',0.)]:
        v=np.ones(193);v[[0,-1]]=end_weight
        w=np.sqrt(np.outer(v,v)).ravel()
        q,rr=np.linalg.qr(w[:,None]*phi,mode='reduced')
        assert np.max(abs(q.conj().T@q-np.eye(3)))<1.e-12 and np.linalg.cond(rr)<1.1
        weights[choice]=(w,q)
    originals={(r['name'],r['case']):r for r in rows(EDGE/'edges/balance.csv')}
    records=[r for p in [EDGE/'trials.csv',EDGE/'edges/trials.csv'] for r in rows(p)if r['name'] in ('Z1778_741','Z1778_235') and r['grid']=='F']
    for r in list(records):
        if r['mode']=='handoff':records.append(dict(name=r['name'],mode='original',path=r['parent'],field_sha=r['parent_field'],
              monitor_sha=r['original_monitor'],scale=1.,parent_field=r['parent_field'],added_um=0))
    out=[]
    for r in records:
        p=RAW/r['path']
        assert sha(p/'out.fld')==r['field_sha'] and sha(p/'out.mon')==r['monitor_sha']
        v,z=scalar(p/'out.fld')
        start,end,_=selected_mon(p/'out.mon')
        assert abs(z-end[0])<.12
        scale=float(r['scale']);power=scale*end[2];residual=scale*(end[2]-sum(end[j]for j in [1,3,4]))
        v=v.ravel()
        row=dict(name=r['name'],case=r['mode'],attempt=r['path'],parent_field_sha256=r['parent_field'],field_sha256=r['field_sha'],monitor_sha256=r['monitor_sha'],
                 power_scale=scale,window_power=power,residual_monitor=residual,end_um=end[0])
        for kind,(w,q) in weights.items():
            b=v*w
            c=b-q@(q.conj().T@b)
            norm=power*np.vdot(c,c).real/np.vdot(b,b).real
            row[kind+'_projection']=float(norm);row[kind+'_minus_monitor']=float(norm-residual)
        src=originals.get((r['name'],r['mode']))
        row['old_balance_row']=src is not None
        if src is not None:
            for k,new in [('residual_monitor','residual_monitor'),('residual_projection','uniform_projection'),('R_trapezoid','trapezoid_projection'),('R_inner','inner_projection')]:
                assert abs(float(src[k])-row[new])<2e-12,(r['name'],r['mode'],k,float(src[k]),row[new])
        row['legacy_best_of_uniform_inner_pass']=min(abs(row[k+'_minus_monitor'])for k in ['uniform','inner'])<5e-6
        row['all_quadratures_pass_5e_6']=all(abs(row[k+'_minus_monitor'])<5e-6 for k in weights)
        row['interpretation']='difference of total and three scalar projections, no absolute radiation claim'
        row['status']='PARTIALLY_VALIDATED' if row['legacy_best_of_uniform_inner_pass'] else 'UNCONVERGED'
        out.append(row)
    assert len(out)==9 and sum(r['old_balance_row'] for r in out)==7
    cwrite('receiver_window_replay_9.csv',out)
    return dict(historical_balance_rows=7,existing_terminal_fields_reextracted=9,missing_native_controls=7,original_gate_pass=sum(r['legacy_best_of_uniform_inner_pass']for r in out),
                all_weightings_pass=sum(r['all_quadratures_pass_5e_6']for r in out),additional_rows=[r for r in out if not r['old_balance_row']])
if __name__=='__main__':
    if os.name=='nt':
        import ctypes
        k=ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(),0x4000)
    meta=dict(historical_window=receiver_window(),historical_pairs=read_pairs())
    jwrite('POSTPROCESS_REPLAY.json',meta)
    print(json.dumps(meta,indent=2))

