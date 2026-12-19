"""Same-deck CPU scaling tests. No invocation here."""
from bpm_plan import *
def make():
    specs=[]
    for name,t in [('P2','C'), ('P2','F'),('P2','Z')]:
        seq=[[15000*math.radians(2),1/15000,0]]
        samples=[1,2,4]
        for n in samples:
            spec=normal_case(P,'threads',name,t,seq,12.1+samples.index(n)*.1,
              mark=f'scale_{name}_{t}_t{n}',details=dict(test='CPU parallelism calibration',requested_threads=n),threads=n)
            if t in 'CF':assert sha(R/spec['cwd']/'design.ind')==sha(P/'jobs'/('v_'+name+t)/'design.ind')
            spec.update(group='scale',limit=1)
            specs.append(spec)
    archive_panel(P,'02_scaling_serial',specs)
def profiles():
    # The first six attempts preceded isolated preferences and are retained as confound checks.
    # Re-run these for known 1/2 preference pools, then obtain a second 4/2/1 matched block.
    specs=[]
    for i,(tier,n,block) in enumerate(
            [(t,n,1) for n in [2,1] for t in 'ZFC']+[(t,n,2) for t in 'CFZ' for n in [1,4,2]]):
        seq=[[15000*math.radians(2),1/15000,0]]
        spec=normal_case(P,'threads','P2',tier,seq,12.35+i*.004 if block==1 else 37+i*.004,
          mark=f'pool{block}_P2_{tier}_t{n}',details=dict(test='Local HOMEPATH thread preference',requested_threads=n,block=block),threads=n)
        assert sha(R/spec['cwd']/'design.ind')==sha(P/'jobs'/f'scale_P2_{tier}_t1'/'design.ind')
        spec.update(group='scale',limit=1,profile='home')
        specs.append(spec)
    archive_panel(P,'03_scaling_profiles',specs)
    f=P/'03_scaling_profiles.pending.jsonl'
    if f.exists():f.replace(P/'03_scaling_profiles.queue.jsonl')
if __name__=='__main__':
    if '--profiles' in sys.argv:profiles()
    else:make()
