"""Independent larger-basis replay of all priority small-angle contacts and high-leverage or representative diagnostics."""
from board_base import *
from node_history import parent,execute,FIRST
from trace_operator import gate,T
from trace_history import code
from trace_fields import CHOICES
from history_xt import table
from numpy.linalg import norm
import numpy as np,time
def job(tag,test=False):
    if test:assert tag=='O2'
    k='C'if test else'F';level=28 if test else 32
    deps=[f'board_nodes_{tag}_{k}_28']
    if not test:deps.extend([f'board_nodes_{tag}_F_24',f'board_nodes_{tag}_M_28','board_spot_node_O2_C_28'])
    if tag in CHOICES:deps.append(f'board_evolve_{tag}_{k}_{level}')
    return (f'spot_node_{tag}_{k}_{level}','node_spot.py',[tag,k,str(level)],
       ['checks.json','source_chart.csv','receiver_chart.csv','selected.csv','controls.csv',
        'fields.npz','history.npz','operators.csv','sources.csv','catalog_items.json'],
       dict(lane='num',group='board_true_core',limit=3,ram=1024,priority=12.085 if test else(12.45 if tag in FIRST else 19.52),deps=deps,timeout=28000))
def read(tag,k,level,files):
    root=JOB/f'nodes_{tag}_{k}_{level}';files.extend(root/u for u in ('checks.json','powers.npz','task.json'))
    return table(root/'powers.npz')
def choose(tag,q,q24,M):
    ids=set();why={}
    def add(i,reason):
        ids.add(int(i));why.setdefault(int(i),[]).append(reason)
    def find(label,x,median=False):
        good=np.flatnonzero(np.isfinite(x));assert len(good)
        j=np.argmin(abs(x[good]-np.median(x[good])))if median else np.argmax(x[good])
        add(good[j],label)
    def compare(tag,u,v):
        shift=norm(u-v,axis=1)
        with np.errstate(divide='ignore',invalid='ignore'):
            db_shift=abs(20*np.log10(norm(u,axis=1)/norm(v,axis=1)))
        find(tag+'_field',shift);find(tag+'_db',db_shift);find(tag+'_median_db',db_shift,True)
    a=q['source'];d=q['receiver'];ref=set(CHOICES.get(tag,[]));ref=ref|{(b,a)for a,b in ref}
    for i,key in enumerate(zip(a,d)):
        if key in ref:add(i,'independent_high_order')
        if key in PRIORITY.get(tag,[]):add(i,'designated')
    for chart in ('source','receiver'):
        U=q[chart+'_all'];p=norm(U,axis=1)**2
        find(chart+'_brightest',p)
        victim=np.argmax(np.bincount(d,weights=p));idx=np.flatnonzero(d==victim)
        for j in idx:add(j,chart+'_peak_receiver')
        if q24 is not None:compare(chart+'_basis',U,q24[chart+'_all'])
        if M is not None:compare(chart+'_grid',U,M[chart+'_all'])
        compare(chart+'_window',U,q[chart+'_window_140'])
        compare(chart+'_launch',U,q[chart+'_frozen'])
    compare('projection',q['source_all'],q['receiver_all'])
    chosen=np.array(sorted(ids),dtype=int)
    return chosen,{i:'|'.join(why[i])for i in ids}
def run(tag,k,level):
    test=level==28;start=time.perf_counter();source=JOB/parent(tag,k);target=JOB/f'evolve_{tag}_{k}_{level}'
    files=[Path(__file__),HERE/'node_history.py',HERE/'panel_history.py',HERE/'states.py',HERE/'witness_states.py',HERE/'trace_fields.py',
       HERE/'trace_history.py',HERE/'trace_operator.py',SCRIPTS/'spatial.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',
       BOARDS[tag],source/'nodes.npy',source/'task.json']
    q=read(tag,k,28,files);q24=read(tag,k,24,files)if not test else None;M=read(tag,'M',28,files)if not test else None
    choice,why=choose(tag,q,q24,M)
    refs={}
    if tag in CHOICES:
        refs=table(target/'fields.npz');files.extend(target/h for h in ('task.json','fields.npz','checks.json'))
    a=q['source'];d=q['receiver'];s0=q['source_anchor_um'];t0=q['receiver_anchor_um']
    rev=q['reverse_row0'];head=q['head_row0'];b=q['beta']
    for prev in (q24,M):
        if prev is not None:assert np.array_equal(prev['source'],a)and np.array_equal(prev['receiver'],d)
    selected=np.unique(np.r_[choice,rev[choice]])
    locations=np.concatenate([np.arange(head[i],head[i+1])for i in selected])
    combined=np.load(source/'nodes.npy',mmap_mode='r',allow_pickle=False)
    # Copy only the selected rows and their dual chart rows.
    nodes=combined[locations];del combined
    key=nodes['local_row0'];m=len(key);start0=np.r_[0,np.flatnonzero(np.diff(key))+1,m]
    assert np.array_equal(key[start0[:-1]],selected)
    where={j:slice(start0[i],start0[i+1])for i,j in enumerate(selected)}
    ids=np.r_[a[selected],a[key],d[key]];position=np.r_[s0[selected],nodes['s_um'],nodes['t_um']]
    print(tag,level,'selected',len(choice),'geometric rows',len(selected),'nodes',len(nodes),flush=True)
    f,R,lookup,B,diag=execute(tag,level,ids,position)
    n=len(selected);refid=lookup[:n];left=lookup[n:n+m];right=lookup[n+m:]
    np.savez('history.npz',selected_trace_row0=selected,original_node_row0=locations,anchor_state_row0=refid,
        source_node_row0=left,receiver_node_row0=right,incident=f,receiver_suffix=R,beta=b,carrier=B)
    anchors=[dict(board=tag,source=a[i],receiver=d[i],trace_row0=i,source_station_um=s0[i],receiver_station_um=t0[i],why=why[i])for i in choice]
    cwrite('selected.csv',anchors)
    saved=dict(source=a[choice],receiver=d[choice],trace_row0=choice);bench=[];all_rows=[]
    for chart,swap in [('source',False),('receiver',True)]:
        rows=[];values=[]
        for z,i in enumerate(choice):
            sl=where[rev[i]if swap else i]
            data=nodes[sl];U=-T(data['response_per_um']).conj()if swap else data['response_per_um']
            L,H=(right[sl],left[sl])if swap else(left[sl],right[sl])
            x,y=(data['t_um'],data['s_um'])if swap else(data['s_um'],data['t_um'])
            u=x-s0[i];v=y-t0[i]
            S=f[L]*np.exp(-1j*u[:,None]*(b-B));Y=R[H]*np.exp(1j*v[:,None]*(b-B))[:,None,:]
            path=q['path_mm'][i]+(u-v)*.001;phase=np.exp(1j*B*(q['path_mm'][i]*1.e3+200.))
            A=(Y@(U@S[:,:,None]))[:,:,0]
            term=A*(phase*data['weight_um']*gate(data['gap_um'],180.)*10**(-.005*path/20.))[:,None]
            value=term.sum(axis=0);values.append(value)
            nominal=q[chart+'_all'][i];rel=norm(value-nominal)/max(norm(nominal),1.e-35)
            delta=db((norm(value)/max(norm(nominal),1.e-35))**2)
            current=dict(**anchors[z],grid=k,chart=chart,test_level=level,
                h24w_db=db(norm(q24[chart+'_all'][i])**2)if q24 is not None else None,
                h28w_db=db(norm(nominal)**2),tested_db=db(norm(value)**2),tested_minus_h28_db=delta,
                field_change=norm(value-nominal),field_relative_to_h28=rel,meets_1db=delta is not None and abs(delta)<=1.,
                meets_10db_numerical=rel<=10**(-.5),physical_background_known=False,absolute_valid=False)
            rows.append(current);all_rows.append(current)
            index=code(chart,a[i],d[i])+'_all_both_180'
            if index in refs:
                truth=refs[index];scale=max(norm(truth),1.e-35)
                bench.append(dict(**anchors[z],grid=k,chart=chart,level=level,absolute_error=norm(value-truth),
                    relative_error=norm(value-truth)/scale,test_minus_reference_db=db((norm(value)/scale)**2),absolute_valid=False))
        cwrite(chart+'_chart.csv',rows);saved[chart]=np.stack(values)
    if refs:
        assert len(bench)==4*len(CHOICES[tag])
        assert max(r['absolute_error']for r in bench)<1.e-10
    if test:assert max(row['field_change']for row in all_rows)<1.e-10
    if not bench:bench=[dict(board=tag,status='No saved direct test for this board.',absolute_valid=False)]
    cwrite('controls.csv',bench);np.savez_compressed('fields.npz',**saved)
    cwrite('sources.csv',manifest(files))
    ledger=[]
    for name in ('source_chart.csv','receiver_chart.csv','selected.csv','controls.csv','fields.npz'):
        ledger.append(dict(board=tag,section='real_structure',kind='selected_nodal_basis_'+name.split('.')[0],name=name,
            units='complex amplitude, um and dB',scope='targeted high-order replay of selected numerical extrema and designated active pairs',
            tier='h32_selected_nodal'if not test else'h28_implementation_replay',status='PARTIALLY_VALIDATED',
            notes='Selection uses the F/M, h24w/h28w and role differences plus the strongest, ordinary and priority controls. No unconditional rank or physical background.'))
    jwrite('catalog_items.json',ledger)
    jwrite('checks.json',dict(**diag,board=tag,mesh=k,level=level,selection=len(choice),directed_support=len(a),
        saved_geometric_rows=len(selected),nodes=m,replay_terms=len(bench)if refs else 0,
        max_replay_absolute=max(r['absolute_error']for r in bench)if refs else None,
        max_replay_relative=max(r['relative_error']for r in bench)if refs else None,
        worst_absolute_chart_change=max(r['field_change']for r in all_rows),
        largest_db_change=max(abs(r['tested_minus_h28_db'])for r in all_rows if r['tested_minus_h28_db']is not None),
        chart_changes_gt1=sum(not r['meets_1db']for r in all_rows),chart_numerical_floor_below10=sum(not r['meets_10db_numerical']for r in all_rows),
        elapsed_seconds=time.perf_counter()-start,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
