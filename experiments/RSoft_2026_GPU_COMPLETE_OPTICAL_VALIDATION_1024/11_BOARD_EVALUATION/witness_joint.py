"""Share exactly equal signed trajectory sequences between boards; sample each distinct station once."""
from board_base import *
from contextlib import contextmanager
from collections import defaultdict
import witness_states as w
import numpy as np
from numpy.linalg import norm
from spatial import derive
import gc
GROUPS={'opt':('Z1778','O1','R4','O3','O6'),'rise':('Z2177','Z2188'),'base':('Z8204',),'g4':('G4',),'variable':('variable_radius',)}
@contextmanager
def subfolder(d):
    old=Path.cwd();d.mkdir(exist_ok=True,parents=True)
    try:
        os.chdir(d);yield
    finally:os.chdir(old)
def casepath(tag,dim):
    if dim==28 and tag=='O2':return JOB/'near28_O2'
    g='opt' if tag=='O2' else next(q for q,b in GROUPS.items() if tag in b)
    return JOB/f'near{dim}_{g}'/tag
def combine(dim,tags):
    initial=[Path(__file__),HERE/'witness_states.py',HERE/'board_base.py',HERE/'states.py',HERE/'sem_pressure.py',SCRIPTS/'spatial.py',
       SCRIPTS/'sem_forward.py',SCRIPTS/'sem.py',Path(w.ci.__file__),JOB/f'states{dim}/states.npz',JOB/'sections/events.csv']
    boards=[];steps=[];lookup={};count=0
    for tag in tags:
        files=[BOARDS[tag],JOB/f'geo_{tag}/contacts.npz',JOB/f'class_{tag}/classes.npz',JOB/f'sem_press_{tag}/stress.npz']
        raw=w.geometry(tag);refs,a,s,fref,Tref=w.validation(tag,dim)
        group,hashes,dev=w.build_routes(tag,np.r_[raw['source'],a]-1,np.r_[raw['station_um'],s],raw)
        map_ids=[]
        for trajectory in group:
            token=tuple((L,x,y)for _,L,x,y,_,_ in trajectory)
            if token not in lookup:
                hit=len(steps);lookup[token]=hit
                steps.append([(hit,L,x,y,[ids+count],[t])for _,L,x,y,ids,t in trajectory])
            else:
                hit=lookup[token]
                assert len(steps[hit])==len(trajectory)
                for old,new in zip(steps[hit],trajectory):
                    assert old[1:4]==new[1:4]
                    old[4].append(new[4]+count);old[5].append(new[5])
            map_ids.append(hit)
        boards.append((tag,files,count,raw,refs,fref,Tref,hashes,dev,np.array(map_ids)))
        count+=len(raw['source'])+len(a);initial.extend(files)
        print('loaded',tag,'routes so far',len(steps),'total samples',count,flush=True)
    refs0=np.zeros(count,dtype=np.int32)-1;n=0
    for path in steps:
        for j,(hit,L,x,y,ids,t) in enumerate(path):
            node=np.concatenate(ids);at=np.concatenate(t)
            val,index=np.unique(at,return_inverse=True)
            assert np.all(val[index]==at)
            refs0[node]=n+index
            path[j]=(hit,L,x,y,np.arange(n,n+len(val)),val);n+=len(val)
    assert refs0.min()>=0 and refs0.max()==n-1
    print('strictly unique sequences',len(lookup),'distinct samples',n,'of',count,flush=True)
    return initial,boards,steps,refs0,n
def main(dim,group):
    tags=GROUPS[group]+(('O2',) if dim==24 and group=='opt' else ())
    files,boards,steps,ids,n=combine(dim,tags)
    # Only the independent trajectory count changes. Matrix axes in every board stay fixed at 1024.
    before=w.N
    try:
        w.N=len(steps);obj=w.Trajectory(dim,steps)
        f,last=obj.execute(n,True);R,rev=obj.execute(n,False)
    finally:w.N=before
    err0=norm(last-rev,axis=1)
    assert max(err0)<1.e-7
    assert norm(f,axis=1).max()<1.00001
    for off in range(0,n,32000):assert norm(R[off:off+32000],2,axis=(1,2)).max()<1.00001
    cwrite('operators.csv',obj.e.log.values());cwrite('sources.csv',manifest(files))
    record=dict(level=f'h{dim}w',batch=group,boards=list(tags),unique_sequences=len(steps),input_sequences=1024*len(tags),
          unique_stations=n,stations_before_reuse=len(ids),max_end_error=max(err0),operators=len(obj.e.log),
          trajectory_key='all exact length and signed curvature tuples including both auxiliary leads. No rounded matching.',
          reuse='board-local route signatures and station indices remain explicit. Only exact field evaluations are reused.')
    gain=obj.gain;ops=len(obj.e.log);del obj,steps;gc.collect()
    summaries=[];outfiles=[]
    for tag,paths,start,raw,refs,fref,Tref,hashes,dev,route in boards:
        nr=len(raw['source']);l=len(refs);a=ids[start:start+nr+2*l]
        f0=f[a[:nr]];R0=R[a[:nr]]
        err1=norm(f[a[nr:nr+l]]-fref,axis=1);err2=norm((R[a[nr+l:]]-Tref).reshape(l,-1),axis=1)
        print(tag,'site checks',max(err1),max(err2),flush=True)
        assert max(max(err1),max(err2))<1.e-7
        dst=Path.cwd()/tag
        with subfolder(dst):
            cwrite('anchor_replay.csv',[dict(board=tag,event=r['event'],source=r['source'],receiver=r['receiver'],
                    input_error=err1[i],readout_error=err2[i])for i,r in enumerate(refs)])
            extra=w.summarize(tag,dim,raw,f0,R0)
            np.savez_compressed('complex_states.npz',**raw,**extra,route_signatures=hashes,level=f'h{dim}w',mode_order=np.array(['0','X','Y']),
               launch=f0,own_tail=R0,receiver_tail_row0=raw['reverse_index0'],isolated_end_amplitudes=last[route],
               shared_trajectory0=route,batch_sample0=a[:nr])
            summary=dict(board=tag,level=f'h{dim}w',directed_stations=nr,anchor_events=l,input_error=max(err1),suffix_error=max(err2),
               end_closure_error=max(err0[route]),max_step_gain=gain,operators=ops,station_roundoff_um=dev,
               station='closest witness, midpoint on positive parallel intervals',absent_pairs='far and crossing transfers excluded',
               oriented='source and tail in own forward coordinates. Acute secondary screen retained.',absolute_valid=False)
            jwrite('checks.json',summary);summaries.append(summary)
            outfiles.extend([dst/k for k in ('anchor_replay.csv','channels.csv','stress.csv','odd_by_class.csv','complex_states.npz','checks.json')])
        del extra,f0,R0;gc.collect()
    cwrite('summary.csv',summaries);cwrite('output_sha256.csv',manifest(outfiles))
    jwrite('checks.json',record)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
