"""Submit isolated FFT jobs to the single resource controller."""
from p8_geometry import *
def prepare():
    sources={}
    for f in ('field.py','common.py'):
        src=S/'scripts'/f
        sources[f]=sha(src)
        put(ROOT/'scalar_lib'/f,src.read_bytes())
    jobs=[];ledger=[]
    for i,lab in enumerate(LABELS):
        a,b,d=highrisk(lab)
        for j,(tier,prio,extent) in enumerate([('M',19.05,820),('F',21.5,820),('U',23.5,820),
             ('W',24.6,820),('FW',24.8,820),('UW',26.5,820),('T',25.5,0),('L',27.5,0)]):
            for parity in (['even','odd'] if tier in ['M','F','U','FW','UW'] else ['even']):
                name='fft_'+lab+tier+'_'+parity[0]
                deps=[]
                if tier!='M':deps.append('p8_fft_'+lab+'M_'+parity[0])
                if parity=='odd' and tier=='M':deps.append('p8_fft_'+lab+'M_e')
                if tier=='UW':deps.append('p8_fft_'+lab+'FW_'+parity[0])
                inp=dict(tier=tier,extra_um=0.,shorten_um=extent,extend_um=extent,sample_um=2.,d=d,a=a,b=b,sources=sources,
                         board=a['board'],parity=parity,save_states=tier in ['U','F','FW'])
                req=['analysis.json','delay.csv.gz','transfer.npz']+(['mixture.csv.gz'] if parity=='even' else [])+(['midpoint_fields.npz'] if inp['save_states'] else [])
                ram={'M':190,'F':245,'U':350,'W':220,'FW':270,'UW':395,'T':290,'L':300}[tier]
                job=after(name,['p8_fft.py'],req,prio+i*.01+(.08 if parity=='odd' else 0),deps,lane='num',ram=ram)
                put(JOBS/name/'input.json',jdump(inp))
                jobs.append(job)
                ledger.append(dict(id=job['id'],board=a['board'],tier=tier,parity=parity,extension_um=extent,
                   shift_step_target_um=2.,nominal_um=d,identity=uid(inp)))
    table('fft_plan.csv',ledger)
    emit('03_fft',jobs)
if __name__=='__main__':prepare()

