"""Compare the measured scalar-model chart discrepancies to the magnitude of a finite-aperture overlap term."""
from board_base import *
from collections import defaultdict
import numpy as np
def submit(name,tags=('O2',),k='C'):
    deps=['board_face_shell_24','board_face_shell_6','board_curve_review_03','board_local_axes']+[f'board_nodes_{tag}_{k}_28'for tag in tags]
    return feed(name,[(name,'shell_review.py',[','.join(tags),k],['cases.csv','summary.csv','examples.csv','sources.csv','checks.json','catalog_items.json'],
        dict(lane='post',ram=300,priority=8.874,deps=deps))])
def identity(r):return r['board'],int(r['source']),int(r['receiver'])
def aggregate(tags,k):
    files=[Path(__file__),HERE/'board_base.py',HERE/'face_bound.py',JOB/'local_axes/axes.csv']
    priority={identity(r)for r in cread(JOB/'local_axes/axes.csv')}
    cap={}
    for step in [24,6]:
        src=JOB/f'face_shell_{step}';files.extend(src/f for f in ('pairs.csv','boards.csv','proof.csv','checks.json','task.json'))
        assert jread(src/'checks.json')['cases']==3978 and jread(src/'task.json')['state']=='COMPLETED'
        for r in cread(src/'pairs.csv'):
            z=(identity(r),float(r['cap_um']),step)
            cap[z]=float(r['both_charts_amplitude_allowance'])
    rows=[];samples=[]
    def output(group,id0,grid,pre,post,distance):
        t,i,j=id0
        a,b=float(pre),float(post);difference=abs(10.**(.05*a)-10.**(.05*b))
        q=cap[(id0,distance,6)];z=cap[(id0,distance,24)]
        ratio=difference/q
        record=dict(group=group,board=t,source=i,receiver=j,priority_plus_two=id0 in priority,mesh=grid,level=28,
           cap_um=distance,source_chart_db=a,receiver_chart_db=b,signed_gap_db=a-b,absolute_gap_db=abs(a-b),
           minimum_amplitude_discrepancy=difference,minimum_discrepancy_db=db(difference*difference),
           allowance_6um=q,allowance_24um=z,allowance_6um_db=db(q*q),allowance_24um_db=db(z*z),
           tighter_by_db=db((z/q)**2),minimum_discrepancy_minus_allowance_db=db(ratio**2),
           role_disagreement=abs(a-b)>1.,exceeds_fine=ratio>1.,exceeds_both=difference>max(q,z),
           exceeds_both_by_10db=difference>np.sqrt(10.)*max(q,z),absolute_status='UNRESOLVED',absolute_valid=False)
        rows.append(record)
        if id0 in priority:samples.append(record)
    for tag in tags:
        src=JOB/f'nodes_{tag}_{k}_28'
        files.extend(src/f for f in ('summary.csv','checks.json','task.json'))
        a=cread(src/'summary.csv');assert len(a)%2==0
        d={(identity(r),r['core']):r for r in a}
        for left in a:
            if left['core']!='source':continue
            id0=identity(left);right=d[id0,'receiver']
            for dist,label in [(180.,'all_db'),(140.,'window_140_db')]:
                output('node',id0,k,left[label],right[label],dist)
    src=JOB/'curve_review_03';files.extend(src/f for f in ('summary.csv','pivots.csv','checks.json','task.json'))
    d={(identity(r),r['core']):r for r in cread(src/'summary.csv')}
    for x in cread(src/'pivots.csv'):
        id0=identity(x);left=d[id0,'source'];right=d[id0,'receiver']
        assert left['quadrature']==right['quadrature']
        output('direct32',id0,left['quadrature'],left['evolving_db'],right['evolving_db'],180.)
    summary=[];groups=defaultdict(list)
    for r in rows:
        for label in ('ALL',r['board']):groups[r['group'],label,r['cap_um']].append(r)
    for (kind,label,distance),rr in groups.items():
        unusual=[r for r in rr if r['role_disagreement']]
        def count(key):return sum(bool(r[key])for r in unusual)
        order=sorted(rr,key=lambda r:r['absolute_gap_db'])
        p=order[-1];peak=max(rr,key=lambda r:r['source_chart_db'])
        summary.append(dict(group=kind,board=label,cap_um=distance,n=len(rr),role_gt1db=len(unusual),
            among_role_gt1_exceed_6um=count('exceeds_fine'),among_role_gt1_exceed_both=count('exceeds_both'),
            among_role_gt1_exceed_both_by_10db=count('exceeds_both_by_10db'),
            max_allowance_6um_db=max(r['allowance_6um_db']for r in rr),median_allowance_6um_db=np.median([r['allowance_6um_db']for r in rr]),
            worst_board=p['board'],worst_source=p['source'],worst_receiver=p['receiver'],worst_gap_db=p['absolute_gap_db'],
            worst_margin_db=p['minimum_discrepancy_minus_allowance_db'],strongest_board=peak['board'],strongest_source=peak['source'],
            strongest_receiver=peak['receiver'],strongest_margin_db=peak['minimum_discrepancy_minus_allowance_db'],absolute_valid=False))
        samples.extend([p,peak,order[len(rr)//2]])
    unique={(r['group'],identity(r),r['cap_um']):r for r in samples}
    cwrite('cases.csv',rows);cwrite('summary.csv',summary);cwrite('examples.csv',unique.values());cwrite('sources.csv',manifest(files))
    print([r for r in summary if r['board']=='ALL'],flush=True)
    jwrite('checks.json',dict(tags=tags,mesh=k,level=28,direct_references=32,selected_faces=len(unique),
        comparison='The minimum amplitude discrepancy between the two modeled outputs follows from their norm difference. The projection estimate uses an independent positive Green-kernel convolution envelope and both gate gradients.',
        meaning='An exceedance excludes only a frozen-tangent end projection as the sole cause within this model. It does not select either chart or validate physical crosstalk.',
        partition='The 32 direct comparisons are an independent replay with an overlapping sample and are never added to the nodal denominator.',
        absolute_valid=False))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='shell_projection_'+p.split('.')[0],name=p,
        units='um, amplitude, dB',scope='Frozen-tangent projection comparison for the active 180 um and shorter 140 um tapers.',
        tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Only a finite cut overlap term is constrained. Curvature, scattering, radiation and solver errors remain possible.')
        for p in ['cases.csv','summary.csv','examples.csv']])
if __name__=='__main__':aggregate(sys.argv[1].split(','),sys.argv[2])
