"""Short mixed-mode pilots before restoring the full fixed-reference trials."""
from prepare_kbar import *
from datetime import datetime,timezone
L=480.
def prepare():
    d=SOURCES['118'];src=jread(d/'case.json')
    assert src['ref'] and src['details']['incident_sha256']==sha(d/'incident.dat')
    base=D/'probe';base.mkdir(exist_ok=True)
    root=Path('RSOFT_HOME')
    wave=1.31;k=2*math.pi/wave
    pilots=[('default',[]),('external',['kbar = KBAR_KEXT']),
       ('literalL',[f'kbar = {k*N["low"]:.15g}']),('literalH',[f'kbar = {k*N["high"]:.15g}']),
       ('symbolL',['kbar = k0*1.5']),('symbolH',['kbar = k0*1.50375562']),
       ('valueL',[f'kbar_value = {k*N["low"]:.15g}']),
       ('valueH',[f'kbar_value = {k*N["high"]:.15g}'])]
    tasks=[]
    for i,(key,lines) in enumerate(pilots):
        seq=[[L,0.,0.]];name='probe_'+key
        raw=sj.job(name,seq,'M',ref=True,options=dict(CC['M'],lead=0.))
        text=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
        assert 'kbar' not in text and 'run_output' not in text
        target='pade_order_denominator = 0\n';assert text.count(target)==1
        body='\n'.join(['run_output = 1','kbar_dynamic = 0',*lines])
        raw['design']=text.replace(target,target+body+'\n')
        g=dict(src['details'],test=key,parameters=lines,trial='probe_'+key,source_id=src['id'],source_sha=src['design_sha256'])
        js=normal_case(P,'fixed_mix',name,'M',seq,6.021+.001*i,as_ref=True,details=g,raw=raw,
               addfiles={'incident.dat':d/'incident.dat'})
        js.update(group='kbar05',limit=2,timeout=300)
        tasks.append(js)
    frozen(base/'designs.json',dict(primary_runs=['bpm_fixed_mix_r118_low_M','bpm_fixed_mix_r118_high_M'],
       design_source=sha(d/'design.ind'),probe_sha=sha(Path(__file__)),launch_sha=sha(d/'incident.dat'),
       manual=str(root/'docs/beamprop.pdf'),manual_sha=sha(root/'docs/beamprop.pdf'),
       pdf_pages=[49,103,110,255,257,275],argument_example='examples/BeamPROP/lens.ind',
       plans=pilots,length=L,principle='Different carrier requires distinct complex monitors and absolute fundamental phase gradients'))
    archive_panel(P,'74_kbar_probe',tasks)
    f=P/'74_kbar_probe.pending.jsonl'
    if f.is_file() and '--activate' in sys.argv:f.replace(P/'74_kbar_probe.queue.jsonl')
if __name__=='__main__':prepare()
