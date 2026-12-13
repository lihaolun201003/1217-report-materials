"""Small native acceptance ladder. Retain partial outputs, continue only on success."""
from beam import *
from field import vertical
def calibrate():
    seq=vertical()
    idx=['index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXY']
    tests=[('example',(EXE.parents[1]/'examples'/'BeamPROP'/'coupler.ind').read_bytes(),[],['out.mon'])]
    for z in [20,400,1200]:
        tests.append((f'index{z}',make(seq),idx+[f'domain_min={z}',f'domain_max={z}'],['out.ipf']))
    for tag,ref in [('v50ref',True),('v50',False)]:
        tests.append((tag,make(seq,ref=ref),['monitor_step_size=0.5'],['out.mon','out.fld']))
    for tag,des,args,out in tests:
        if any(jread(f)['success'] and sha(des)==jread(f)['design_sha256'] and all((f.parent/x).is_file() and sha(f.parent/x)==jread(f)['outputs'][x] for x in out) for f in (S/'checks').glob('*_'+tag+'/execution.json')):
            print('cache',tag,flush=True);continue
        p=S/'checks'/f'{time.time_ns()}_{tag}'
        m=launch(p,des,args,timeout=5400,threads=2,basis=None if tag=='example' else BASIS,expected=out)
        print(tag,m['success'],m['elapsed_s'],len(m['errors']),flush=True)
        if not m['success']:break
if __name__=='__main__':calibrate()
