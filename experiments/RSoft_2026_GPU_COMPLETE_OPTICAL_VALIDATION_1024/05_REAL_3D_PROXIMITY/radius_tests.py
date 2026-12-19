"""Independent repeats with the exact tapered .fld inputs from the native C-tier trial."""
from branch_fft import *
def program():
 rows=[];plan=[]
 for rad in [14,22]:
  for part in ['source','other']:
   for v in ['on','off']:
    k=f'brn_Z2177_C_21_1_{part}_0.12_end_{v}'
    base=load(B/k/'parameters.json')
    i=k.replace('_'+part+'_','_'+part+str(rad)+'_')
    par=base['parent'].replace(part+'18',part+str(rad));m=load(U/par/'branch.json')
    assert m['mask_radius']==rad and m['selection']==part and m['incident_selected_sha']==sha(U/par/'incident.fld')
    assert m['receiver']==base['receiver']
    j=dict(base,id=i,parent=par,sha_incident=m['incident_selected_sha'],radius=rad)
    d=B/i;d.mkdir(exist_ok=True)
    if (d/'parameters.json').exists():assert load(d/'parameters.json')==j
    else:save(d/'parameters.json',j)
    plan.append(j)
    rows.append(dict(id=i,lane='num',cmd=['python','../../branch_fft.py','run'],cwd=d.relative_to(R).as_posix(),priority=12.85+.0001*len(rows),group='br_fft',limit=3,ram=220,threads=1,timeout=48000,deps=[],expects=['trajectory.npz','outcome.json']))
 table(D/'radius_plan.csv',plan)
 atomic(D/'radius.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(r)+'\n'for r in rows)))
 print(len(rows))
if __name__=='__main__':program()

