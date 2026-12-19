"""Index true signed co-propagating sites, prefixes, suffixes and control sites."""
from board_base import *
from spatial import derive
from collections import Counter
import numpy as np
from dataclasses import dataclass

LEAD_UM=100.
MINLEN=1e-8
def clip(a,start,stop):
    out=[]
    for seg,(length,x,y) in zip(a['analytic'],a['sequence']):
        left=max(seg['s0_mm'],start)
        right=min(seg['s1_mm'],stop)
        if (right-left)*1000.<=MINLEN:continue
        ell=(right-left)*1000.
        out.append([ell,x,y])
    assert abs(math.fsum(v[0] for v in out)-(stop-start)*1000)<1e-5
    return out
def seqhash(x):
    return uid(x)
def from_csv(row):
    i=int(row['i']);j=int(row['j'])
    L=float(row['length_mm'])
    si=float(row['source_s0_mm']);sj=float(row['receiver_s0_mm'])
    for s,t,a,b in [(i,j,si,sj),(j,i,sj,si)]:
        sign=1 if s==i else -1
        yield dict(source=s,receiver=t,source_entry_mm=a,receiver_entry_mm=b,length_um=L*1e3,
           gap_um=float(row['gap_um']),dx_um=sign*float(row['dx_um']),dy_um=sign*float(row['dy_um']),
           sense='co',angle_deg=0.)
def outside(row):
    return dict(source=int(row['source']),receiver=int(row['receiver']),source_entry_mm=float(row['source_s0_mm']),
          receiver_entry_mm=min(float(row['receiver_s_at_source0_mm']),float(row['receiver_s_at_source1_mm'])),
          length_um=1000*float(row['length_mm']),gap_um=float(row['gap_um']),dx_um=float(row['dx_um']),dy_um=float(row['dy_um']),
          sense=row['sense'],angle_deg=float(row['angle_deg']))
def position(a,s):
    for g in a['analytic']:
        if g['s0_mm']-1e-9<=s<=g['s1_mm']+1e-9:
            ta=np.array(g['t']);p=np.array(g['p']);r=g['radius_mm']
            if r is not None:
                v=np.subtract(g['center'],p)/r
                theta=(s-g['s0_mm'])/r
                point=p+r*math.sin(theta)*ta+2*r*math.sin(theta*.5)**2*v
                tangent=ta*math.cos(theta)+v*math.sin(theta)
            else:point=p+(s-g['s0_mm'])*ta;tangent=ta
            return point,tangent
    raise ValueError(s)
def label(data,e):
    x=e['source'];y=e['receiver']
    u=data[x];v=data[y];si=e['source_entry_mm'];sj=e['receiver_entry_mm'];L=e['length_um']*.001
    Lu=u['stats']['length_mm'];Lv=v['stats']['length_mm']
    head=[[LEAD_UM,0.,0.]]+clip(u,0.,si)
    tail=clip(v,sj+L,Lv)+[[LEAD_UM,0.,0.]]
    pair_hash=uid([head,tail])
    qual=0.
    if e['sense'] in ('co','counter'):
        for a,s in [(u,si),(v,sj)]:
            pick=[g for g in a['analytic'] if g['s0_mm']-1e-7<=s+L*.5<=g['s1_mm']+1e-7 and g['kind']=='line3']
            assert len(pick)==1
            z=pick[0];perp=np.cross([0.,0.,1.],z['t']);perp/=np.linalg.norm(perp)
            qual=max(qual,float(np.linalg.norm(perp-z['frame_x'])))
        a,t=position(u,si+L*.5);b,tb=position(v,sj+L*.5)
        ex=np.cross([0.,0.,1.],t);ex/=np.linalg.norm(ex);d=1000*(b-a)
        assert abs(d@ex-e['dx_um'])<1e-5 and abs(d[2]-e['dy_um'])<1e-5,(d,e)
        assert abs(np.linalg.norm(d)-e['gap_um'])<1e-5
        assert abs(t@tb-(1 if e['sense']=='co' else -1))<1e-8
    else:
        a,_=position(u,si);b,_=position(v,sj)
        assert abs(1000*math.dist(a,b)-e['gap_um'])<1e-5
        qual=None
    return dict(source_length_mm=Lu,receiver_length_mm=Lv,receiver_suffix_mm=Lv-sj-L,
         path_length_mm=si+Lv-sj if e['sense']=='co' else None,frame_residual=qual,
         compatible=e['sense']=='co' and qual<1e-7,
         prefix_key=seqhash(head),suffix_key=seqhash(tail),both_keys=pair_hash),head,tail

def main():
    target=JOB/'targets/directed_14.csv'
    paths=[target,Path(__file__),HERE/'board_base.py',SCRIPTS/'spatial.py']
    main=[];others=[];allseq={};summary=[];seen=set();tags=[]
    for tag in BOARDS:
        raw=JOB/('geo_'+tag)/'parallel.csv';paths.extend([raw,BOARDS[tag]])
        hits=[]
        for q in cread(raw):
            if q['phase_matched_scalar_eligible']=='True':hits.extend(from_csv(q))
        all_targets=[r for r in cread(target) if r['board']==tag]
        for t in all_targets:
            e=outside(t)
            if t['sense']=='co':
                match=[z for z in hits if (z['source'],z['receiver'])==(e['source'],e['receiver']) and abs(z['length_um']-e['length_um'])<1e-4]
                assert len(match)==1
                for k in ('source_entry_mm','receiver_entry_mm','gap_um','dx_um','dy_um'):
                    assert abs(e[k]-match[0][k])<1e-5
            else:hits.append(e)
        rr=load(tag)
        required=sorted({k for e in hits for k in (e['source'],e['receiver'])})
        data={k:derive(rr[k-1]['parts']) for k in required}
        n=0;ok=0
        for j,e in enumerate(hits):
            info,a,b=label(data,e);s=e['source'];t=e['receiver']
            goal=(s,t) in PRIORITY.get(tag,[])
            if goal:seen.add((tag,s,t))
            ev=dict(board=tag,event=j+1,**e,**info,priority_pair=goal,
                source_hash=uid(rr[s-1]),receiver_hash=uid(rr[t-1]),source_endpoint=rr[s-1]['source_endpoint'],
                target_endpoint=rr[t-1]['target_endpoint'])
            assert not ev['compatible'] or ev['sense']=='co'
            if e['sense']=='co':
                main.append(ev);n+=1;ok+=ev['compatible']
            else:others.append(ev)
            for key,seq in ((info['prefix_key'],a),(info['suffix_key'],b)):
                if key in allseq:assert seq==allseq[key]
                allseq[key]=seq
        info=dict(board=tag,n_co_events=n,n_co_supported=ok,n_other=len(hits)-n,n_target=len(all_targets),n_paths=len(data))
        print(info,flush=True);summary.append(info)
    assert len(seen)==14
    assert len(main)==sum(t['n_co_events'] for t in summary)
    pairs=set((r['board'],r['source'],r['receiver']) for r in main)
    assert {(tag,j,i) for tag,i,j in pairs}==pairs
    cwrite('events.csv',main);cwrite('outside_domain.csv',others)
    cwrite('sections.csv',summary);cwrite('sources.csv',manifest(paths))
    jwrite('profiles.json',allseq,indent=None)
    jwrite('checks.json',dict(boards=11,co_events=len(main),directed_distinct=len(pairs),
         outside_domain_targets=len(others),n_requested=14,unique_profiles=len(allseq),
         unique_launch=len(set(r['prefix_key'] for r in main+others)),
         unique_receive=len(set(r['suffix_key'] for r in main+others)),
         pitch='center-to-center',length_unit='um',station_unit='mm',curvature_unit='um^-1',
         local_x='cross(board z,unit propagation tangent)',local_y='cross(tangent,local x)',
         source_reference_lead_um=LEAD_UM,receiver_reference_lead_um=LEAD_UM))
if __name__=='__main__':main()
