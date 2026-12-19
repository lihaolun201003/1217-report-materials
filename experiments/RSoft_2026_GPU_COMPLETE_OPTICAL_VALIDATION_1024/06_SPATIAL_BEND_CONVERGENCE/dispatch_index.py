"""Immutable historical family and closure index. No scheduler database writes."""
from aggregate import *
def classify(q):
    label=q['category'];s=q['source'].split('/')[-1].split('_')[0];t=q['tier'];n=q['name'];key=q['id']
    if label=='sweep':
        return ('pose_'+t,'pose_'+n[:-1]+'_'+t)
    if label=='whole':
        x=re.fullmatch(r'Z21(?:77|88)_(\d+)',n)
        if x:
            g='match_'+x[1]+'_'+t
            return ('match_close' if t=='F' and x[1] in ['897','637','697'] else 'match_pair',g)
        return ('route_118' if n=='Z1778_118' else 'route_other',key)
    if label=='device':
        if s=='30':return 'catalogue','grid_'+n
        if s in ('01','11'):return 'focus','focus_'+n
        if s=='32':return 'refine','fine_'+n
        if s=='23':return 'edge','edge_'+n
        if s=='22':return 'orientation','orientation_'+n
        return 'control',key
    if label=='ruler':return 'ruler',key
    if label=='vertical':return 'vertical','vertical_'+n.split('_')[0]
    if label=='axis':return 'orientation','orientation_'+n.split('_',1)[-1]
    if label=='other' and n.startswith('alt_'):return 'site',re.sub('[DEF]$','',n)+'_'+t
    if label=='other' and n.startswith('s'):return 'local_control',re.sub('(?:E|F|Dhalf|D)$','',n)+'_'+t
    if label=='other':return 'peak',key
    return label,key
def create():
    ledger=read(P/'historical_recovery_state.csv');assert len(ledger)==930
    cost={a['id']:a for a in read(P/'dispatcher_costs.csv')}
    groups=defaultdict(list);by=defaultdict(list);needed=defaultdict(list)
    for q in ledger:
        key=q['native_task_id']
        if key:
            by[key].append(q)
    assert len(by)==926
    for key in by:
        a=cost[key];cat,g=classify(a);groups[g].append(key)
        if a['refid']:needed[a['refid']].append(key)
    out=[]
    for k,v in sorted(by.items()):
        a=cost[k];cat,g=classify(a);group=sorted(groups[g])
        assert len(group)==len(set(group))
        out.append(dict(id=k,family=cat,pair_key=g,group_n=len(group),group_steps=sum(float(cost[t]['m_equivalent_steps']) for t in group),
            group_ids=' '.join(group),n_keys=len(v),legacy_key=' '.join(q['legacy_key'] for q in v),
            series=' '.join(sorted({q['legacy_series'] for q in v})),
            **{z:a[z] for z in ('category','name','tier','refid','m_equivalent_steps','source','priority','ram_mib')}))
    table(P/'historical_dispatch_926.csv',out)
    refs=[]
    for k,u in sorted(needed.items()):
        a=cost[k]
        refs.append(dict(id=k,required_for=len(u),in926=k in by,families=' '.join(sorted({classify(cost[v])[0] for v in u})),
            m_equivalent_steps=a['m_equivalent_steps'],tier=a['tier'],priority=a['priority'],source=a['source']))
    table(P/'historical_dispatch_references.csv',refs)
    print(Counter(q['family'] for q in out))
    print('references',len(needed),'external',len(set(needed)-set(by)))
if __name__=='__main__':create()
