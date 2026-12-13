"""Resolve the exact-zero signature mismatch of the interrupted first batch."""
from common import *
def main():
    q=S/'queues/event_joints'
    h=S/'junction4/two_sided'
    prv=q/'plan_signed_zero.json'
    if not prv.exists():
        print('Historical failure only. The corrected implementation uses a single exact-zero key.')
        return
    a,b=[jread(f) for f in (prv,q/'plan.json')]
    assert a['tasks']==b['tasks'] and a['identity']!=b['identity']
    assert len(b['tasks'])==13742
    files=[h/(m['identity'][:12]+'_0000.json') for m in (a,b)]
    old,new=[jread(f)['rows'] for f in files]
    assert len(old)==len(new)==64
    fail=[];delta=[]
    for i,(x,y) in enumerate(zip(old,new)):
        for k in x:
            if k=='signature':continue
            if k.endswith(('_db','_power')):delta.append(abs(x[k]-y[k]))
            else:assert x[k]==y[k]
        assert uid(b['tasks'][i][2])==y['signature']
        if uid(a['tasks'][i][2])!=x['signature']:
            j=next(j for j in range(i) if a['tasks'][j][2]==a['tasks'][i][2] and a['tasks'][j][0]==a['tasks'][i][0])
            assert uid(a['tasks'][j][2])==x['signature']
            fail.append(dict(first_equal=j,row=i,event=a['tasks'][i][1],first_request=a['tasks'][j][2],next_request=a['tasks'][i][2]))
    assert len(fail)==6 and max(delta)<1.e-10
    doc=dict(controls=len(old),failing_identifiers=len(fail),failures=fail,signature_only=True,
       old_script_sha256=sha(q/'original_signed_zero.py'),new_script_sha256=sha(ROOT/'scripts/event_joints.py'),
       failure_log=sha(S/'joint_all.log'),initial_batch_sha256=sha(files[0]),recomputed_batch_sha256=sha(files[1]),
       scalar_columns_checked=len(delta),max_change=max(delta),nonzero_curvatures_changed=False)
    jwrite(ROOT/'evidence/audit/signed_zero_replay.json',doc)
    print(len(old),len(fail),len(delta),max(delta))
if __name__=='__main__':main()

