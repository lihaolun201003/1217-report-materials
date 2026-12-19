"""Read P4 packet arrival and H near-cutoff timing. No additional propagation."""
from p1h_arrival import *
from p1h_arrival_extend import TARGET_CT,CASES
import traceback
def half_response(t,y,portion=.5):
    gate=t>=.82*t[-1];ref=float(np.median(y[gate]))
    if ref<1.e-4:return None
    hits=np.flatnonzero(y>=portion*ref)
    if not len(hits):return None
    j=int(hits[0])
    return float(t[0]if not j else t[j-1]+(portion*ref-y[j-1])*(t[j]-t[j-1])/(y[j]-y[j-1]))
def check(d,k,source_sha=None):
    q=jread(d/'task.json')
    assert q['id']==k and q['state']=='COMPLETED'and not q['missing']and q['rc']==0
    assert q['inputs']['design.ind']==sha(d/'design.ind')
    if source_sha:assert source_sha==q['inputs']['design.ind']
    for f in ['out.tmn','log.txt']:assert q['outputs'][f]==sha(d/f)
    return q
def p4(t,jobs,refresh):
    k=t['task'];d=ROOT/jobs[k][1]['cwd']
    p=TIME/'cache'/(k+'.json');key=[sha(Path(__file__)),sha(d/'task.json'),uid(t)]
    if not refresh and p.is_file():
        x=jread(p)
        if x['key']==key:return x['rows']
    rec=check(d,k,t['ind_sha']);s=(d/'design.ind').read_text();nm=monitor_names(s)
    hdr,trace_data=trace(d/'out.tmn',3)
    assert len(nm)==len(hdr[0])==trace_data.shape[1]-1
    grid=float(t['h']);u=trace_data[:,0]
    assert abs(u[-1]-float(t['ct']))<.7
    dt=log_metadata((d/'log.txt').read_text(errors='replace'))['dt_auto']
    assert dt and abs(dt-float(t['dt']))<1.e-6
    v=ng(grid,dt,NEFF);records=[]
    for start,label in [(1,'default_overlap'),(2,'net_flux')]:
        def probe(i):
            j,q=nm[i-1]
            assert int(hdr[2][i-1])==j and int(hdr[0][i-1])==i and int(hdr[1][i-1])==int(q['monitoroutputmask'])
            assert float(q['begin.x'])==0 and float(q.get('phi','0'))==0
            z=float(q['begin.z']);a=trace_data[:,i]
            values=a**2 if start==1 else a*abs(a)
            return z,values
        for j in range(3):
            source=start+10*j+8;out=start+10*j
            z_in,y_in=probe(source);z_out,y_out=probe(out)
            assert z_in<0 and z_out>0
            launch=float(t['source_z'])
            first=half_response(u,y_in);last=half_response(u,y_out);delay=delta(last,first)
            predicted=(z_out-z_in)*v;time_defect=delta(delay,predicted)
            stop_margin=delta(float(u[-1]),last)
            status='UNRESOLVED' if delay is None else 'PARTIALLY_VALIDATED'if abs(time_defect)<=.05*predicted and stop_margin>=150 else 'UNCONVERGED'
            records.append(dict(id=k,case_id=t['case_id'],role=t['role'],angle_deg=t['angle'],h=grid,dt=dt,ng=v,
              sample_step=float(np.median(np.diff(u))),samples=len(u),definition=label,plane=j,output_column=out,input_column=source,
              z0_um=launch,z1_um=z_in,z2_um=z_out,expected_from_source=(z_out-launch)*v,
              expected_slab_ct=predicted,input_50pct_ct=first,output_50pct_ct=last,half_lag_ct=delay,lag_error_ct=time_defect,
              relative_lag_error=time_defect/predicted if time_defect is not None else None,
              final_input_median=float(np.median(y_in[u>=.82*u[-1]])),final_output_median=float(np.median(y_out[u>=.82*u[-1]])),
              actual_stop_ct=float(u[-1]),measured_margin_ct=stop_margin,nominal_margin_ct=t['nominal_margin'],
              head_at_65pct=delta(.65*float(u[-1]),last),head_at_82pct=delta(.82*float(u[-1]),last),
              threshold='Half of final 18% median at each axial probe, first linear crossing. Lag tolerates 5%; trailing guard 150.',
              timing_status=status,power_accepted=False,raw_monitor_sha=rec['outputs']['out.tmn'],design_sha=rec['inputs']['design.ind']))
    save(p,dict(key=key,rows=records));return records
def clipped(t,v,ct):
    # Clipping of scalar histories only. No accumulated DFT changed.
    mask=t<=ct+1.e-7
    assert np.count_nonzero(mask)>20
    return [eight(t[mask],v[mask],j)for j in (0,1)],float(t[mask][-1])
def h_case(c,p,ref,folder,task):
    w=read_role(folder,dict(ref,stop_ct_um=TARGET_CT),True)
    hd,y=trace(folder/'out.tmn',3);t=y[:,0]
    x={}
    for ct in (190.,240.,TARGET_CT):
        x[ct]=dict(meta=dict(w['meta']),loc=w['loc'],powers={})
        for j in range(1,len(w['loc'])+1):
            arr=y[:,j];z=arr**2 if w['loc'][str(j)]['mask']==1024 else arr*abs(arr)
            vals,stop=clipped(t,z,ct+.7 if ct==TARGET_CT else ct)
            x[ct]['powers'][str(j)]=vals
        x[ct]['meta']['end_coordinate']=stop
        if ct==TARGET_CT:
            assert max(abs(v-t0)for k,a in x[ct]['powers'].items()for v,t0 in zip(a,w['powers'][k]))<1.e-10
    return x,hd,y
def older(r,jobs,current,y,header):
    out=[]
    strip=lambda p:re.sub(rb'(?m)^fdtd_stop_time = .*$',b'',p.read_bytes())
    for target,old_id in [(190,r['old_task']),(240,r.get('second_task'))]:
        if not old_id or jobs.get(old_id,('missing',))[0]!='COMPLETED':continue
        d=ROOT/jobs[old_id][1]['cwd'];q=check(d,old_id)
        src=ROOT/r['cwd']
        same=strip(src/'design.ind')==strip(d/'design.ind')
        old_hd,old=trace(d/'out.tmn',3)
        n=min(len(old),len(y))
        overlap=bool(old_hd==header and old.shape[1]==y.shape[1]and np.array_equal(y[:n,0],old[:n,0]))
        maxdiff=float(np.max(abs(old[:n,1:]-y[:n,1:])))if overlap else None
        out.append(dict(case_id=r['case_id'],role=r['role'],cut_ct=target,old_job=old_id,extended=r['id'],same_except_stop=same,
            headers_and_axes_match=overlap,previous_stop=float(old[-1,0]),prefix_stop=float(y[n-1,0]),overlap_samples=n,
            peak_sample_delta=maxdiff,scalar_identical=bool(maxdiff==0 and same),historical_monitor=q['outputs']['out.tmn'],
            extended_monitor=current['outputs']['out.tmn']))
    return out
def h_extension(jobs,issues):
    roles=cread(TIME/'extended_roles.csv');held={}
    pairs={r['case_id']:r for r in rows(GL/'p1h_all_pairs.csv')if r['family']=='H'}
    refs={(r['case_id'],r['role']):r for r in rows(GL/'p1h_all_input_references.csv')if r['family']=='H'}
    samples=[];results=[];limits=[];science=[]
    for r in roles:
        k=r['id'];name=r['case_id'];role=r['role']
        if jobs.get(k,('missing',))[0]!='COMPLETED':continue
        try:
            d=ROOT/r['cwd'];q=check(d,k,r['new_sha']);assert q['physical_input_key']==r['physical_key']
            x,head,vals=h_case(name,role,refs[name,role],d,q)
            samples.extend(older(r,jobs,q,vals,head));held[name,role]=x
        except Exception as e:issues.append(dict(task=k,error=repr(e),trace=traceback.format_exc()))
    for cid in CASES:
        if any((cid,key)not in held for key in ROLES):continue
        try:
            c,p=[held[cid,k]for k in ROLES]
            ids={r['role']:r['id']for r in roles if r['case_id']==cid}
            subject=dict(pairs[cid],control=ids['control'],pair=ids['pair'])
            entries=[]
            for ct in (190.,240.,TARGET_CT):
                found=read_pair(subject,refs[cid,'pair'],c[ct],p[ct])
                for r in found:
                    r.update(stop_time_um=ct,cutoff_ct=ct,long_ct=TARGET_CT,acquired_long_trace=True,
                             short_preserved=True,scope='extended_time_only',scope_note='P2 relative, true 8-cycle means. Short cutoffs are clipped scalar histories.')
                    entries.append(r)
            results+=entries
            for metric in sorted({r['observable']for r in entries}):
                group=[r for r in entries if r['observable']==metric]
                stamps={(r['cutoff_ct'],r['port_z_um'],r['window_age']):r for r in group}
                vals=lambda ct:[stamps[ct,z,i]['excess_il_db']for z in (9,11)for i in (0,1)]
                long,short,mid=[vals(v)for v in (TARGET_CT,190.,240.)]
                ok=all(r['status']=='PARTIALLY_VALIDATED'for r in group if r['cutoff_ct']==TARGET_CT)
                change=lambda prev:max(abs(a-b)for a,b in zip(prev,long))if None not in prev+long else None
                a=change(short);b=change(mid);drift=span(long)
                verdict='UNRESOLVED' if not ok or drift is None else 'PARTIALLY_VALIDATED' if drift<=.005 and b is not None and b<=.005 else 'UNCONVERGED'
                limits.append(dict(case_id=cid,control=ids['control'],pair=ids['pair'],observable=metric,relative_db_190=short,
                   relative_db_240=mid,relative_db_340=long,max_340_minus_190_db=a,max_340_minus_240_db=b,late_two_plane_window_span_db=drift,
                   status=verdict,absolute_calibrated=False))
        except Exception as e:issues.append(dict(task=cid,error=repr(e),trace=traceback.format_exc()))
    for n in set(t['id']for t in roles):
        ss=[q['status']for q in limits if n in (q['control'],q['pair'])and q['observable']=='fund_overlap']
        if not ss:continue
        verdict='UNRESOLVED'if 'UNRESOLVED'in ss else'UNCONVERGED'if 'UNCONVERGED'in ss else'PARTIALLY_VALIDATED'
        science.append(dict(id=n,status=verdict,evidence=(A/'p1h_arrival_H_limits.csv').relative_to(ROOT).as_posix(),
             reason='Near-cutoff H duration guard, P2 fundamental only. 190/240 and 340 ct. Shared blank inherits dependent limits.'))
    return results,limits,samples,science
def process(refresh=False):
    jobs=load_jobs();partial=[];issues=[]
    for t in rows(A/'p1h_arrival_P4_156.csv'):
        if jobs.get(t['task'],('missing',))[0]!='COMPLETED':continue
        try:partial.extend(p4(t,jobs,refresh))
        except Exception as e:issues.append(dict(task=t['task'],error=repr(e),trace=traceback.format_exc()))
    results,limits,samples,science=h_extension(jobs,issues)
    for k,body in [('P4_observed',partial),('H_observed',results),('H_limits',limits),('H_prefix',samples)]:
        output(A/('p1h_arrival_'+k+'.csv'),body,None if body else ['case_id'])
    output(A/'p1h_arrival.science.csv',science,['id','status','evidence','reason'])
    output(TIME/'issues.csv',issues,['task','error','trace'])
    counts=dict(utc=utc(),P4_role_count=len(set(x['id']for x in partial)),P4_probes=Counter(x['timing_status']for x in partial),
         H_groups=len(set(x['case_id']for x in limits)),H_observables=Counter(x['status']for x in limits),H_prefixes=len(samples),
         exact_prefixes=sum(r['scalar_identical']for r in samples),errors=len(issues))
    save(A/'p1h_arrival_status.json',counts);print('timing',counts)
    if refresh and issues:raise ValueError(issues[0])
if __name__=='__main__':process('--verify'in sys.argv)

