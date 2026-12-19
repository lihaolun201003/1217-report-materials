"""Freeze physically checked quartets for the nearest 559/744/980 triple."""
from p8_triangle_native import *
def gate(n):
    stage='tri_index_read'if n==744 else 'tri_index_final';p=JOBS/stage
    if not (p/'task.json').exists():return None
    t=jread(p/'task.json')
    if t['state']!='COMPLETED':return None
    for f in ('analysis.json','gates.csv'):
        assert sha(p/f)==t['outputs'][f]
    a=[r for r in rows(p/'gates.csv')if int(r['route'])==n]
    assert len(a)==7 and all(asbool(v['geometry_pass'])for v in a)
    ref=describe(n,'m')
    text,_=corrected(ref,[True,True])
    assert all(v['design_sha']==sha(text.encode())for v in a)
    return t['id'],sha(p/'gates.csv')
def prepare(register):
    ledger=[];jobs=[];seen=set();prior={'m':19.01,'t':23.05,'f':21.8,'w':23.15,'l':25.1}
    for j,n in enumerate(TRI):
        witness=gate(n)
        if register:assert witness
        for tag in VARIANTS:
            m=describe(n,tag);items=[]
            prefix='tri_b'+str(n)+'_'+tag
            pr=prior[tag]+.01*j
            for i,bits in enumerate(([False,False],[True,False],[False,True],[True,True])):
                text,material=corrected(m,bits)
                name=prefix+str(i)
                physical=uid(dict(geometry=sha(text.encode()),modes={k:sha(v) for k,v in orig_bases().items()},dz=m['dz']))
                assert physical not in seen
                seen.add(physical)
                if not register:continue
                dep=[witness[0]]
                if tag!='m':dep.append('p8_tri_post_'+str(n)+'_m')
                controls=dict(**m,active=bits,material=material,material_readout=witness[1],coupled=False)
                args=COMMON+[f"monitor_step_size={m['dz']}"]
                q=native(name,text,orig_bases(),controls,args,pr+i*.0001,ram=260 if tag=='f' else 195,deps=dep)
                items.append(q['id']);jobs.append(q)
                ledger.append(dict(id=q['id'],cwd=q['cwd'],route=n,tier=tag,member=('blank','A','B','AB')[i],active=bits,
                   events=m['events'],third=m['third_corner'],separation_um=m['separation_um'],dx=m['dx'],dz=m['dz'],
                   z_length_um=m['z_length_um'],lead_um=m['lead_um'],x_half_um=m['x_half_um'],y_half_um=m['y_half_um'],
                   material=material,input_sha=sha(text.encode()),optical_identity=physical,section_gate=witness[0]))
            if register:
                q=after('tri_post_'+str(n)+'_'+tag,['p8_cluster.py',prefix],['contrast.json','trace.csv.gz'],pr+.0008,items,ram=265)
                jobs.append(q)
    if register:
        table('triangle_690_native_inputs.csv',ledger)
        emit('15_triangle_native',jobs)
    print('Triangle distinct physical inputs',len(seen),'released',len(ledger))
if __name__=='__main__':prepare('--register'in sys.argv)

