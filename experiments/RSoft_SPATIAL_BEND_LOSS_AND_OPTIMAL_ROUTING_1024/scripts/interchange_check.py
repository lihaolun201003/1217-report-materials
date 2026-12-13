"""Reopen the released neutral paths through the standalone decoder.
Use the historical connector table, not modelled coordinates from the file.
"""
from common import *
from native_g3 import endpoints,OUT,VAL
import copy
sys.path.insert(0,str(OUT))
from read_line_arc import audit,read,Curve
def baseline():
    ref=read(OUT/'Z8204_line_arc.json.gz')
    p=[]
    for r in ref['routes']:
        for k in ['source','target']:
            e=endpoints[r[k]]
            p.append(dict(endpoint=r[k],route_id=r['route_id'],role=k,point_mm=[*e['routing_xy'],e['z_mm']],inward=[*e['inward'],0.]))
    assert {k['endpoint'] for k in p}==set(endpoints) and len(p)==2048
    cwrite(OUT/'ports.csv',p)
def reject(b):
    tests=[]
    for name in ['units','mapping','arc_direction','radius','tangent','position','unknown_kind','missing_channel']:
        body=copy.deepcopy(b);r=body['routes'][0]
        a=next(u for part in r['parts'] for u in part['curves'] if u['type']=='A')
        start=r['parts'][0]['curves'][0]
        if name=='units':body['unit']='um'
        elif name=='mapping':r['source'],r['target']=r['target'],r['source']
        elif name=='arc_direction':a['normal']=[-v for v in a['normal']]
        elif name=='radius':a['R']=14.9
        elif name=='tangent':
            j=0 if abs(start['start'][0]-start['end'][0])<1.e-8 else 1
            start['start'][j]+=1.e-3
        elif name=='position':start['end'][0]+=1.e-3
        elif name=='unknown_kind':r['parts'][0]['origin']='other'
        elif name=='missing_channel':body['routes'].pop()
        try:
            if name in ['units','missing_channel']:
                f=S/'native_compat'/('rejected_'+name+'.json')
                jwrite(f,body,None);read(f)
            else:audit(body,OUT/'ports.csv')
        except (ValueError,KeyError) as ex:
            tests.append(dict(mutation=name,rejected=True,message=str(ex.args[0])))
            continue
        raise AssertionError(name)
    cwrite(OUT/'decoder_negative.csv',tests)
def main():
    baseline();summary=[]
    for file in sorted(OUT.glob('*_line_arc.json.gz')):
        b=read(file);tag=b['board']
        vals,result=audit(b,OUT/'ports.csv')
        known=cread(OUT/(tag+'_routes.csv'))
        for i,v in enumerate(vals):
            q=known[i]
            assert v['id']==int(q['route_id']) and q['source_route_sha']==v['channel_digest']
            assert v['lifts']==int(q['n_lifts']) and v['pieces']==int(q['total_line_arc'])
        src=jread(OUT/(tag+'_summary.json'));assert sha(EX/src['source'])==b['source_sha']==src['source_sha']
        assert result['unique_endpoints']==2048
        if tag.startswith('Z'):assert int(tag[1:])==result['lifts']
        summary.append(dict(**result,sha=sha(file),pin_table=sha(OUT/'ports.csv'),decoder_sha=sha(OUT/'read_line_arc.py'),reference_sha=sha(VAL.C.__file__)))
        print(tag,result['n_curves'],result['max_closure_mm'],result['max_kink'],result['terminal_position_error_mm'],flush=True)
        if tag=='Z1778':reject(b)
    cwrite(OUT/'decoder_audit.csv',summary)
if __name__=='__main__':main()

