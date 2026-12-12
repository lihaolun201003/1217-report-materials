"""Construct and independently check a dual cover for the serialized conflict graph.

Run with PATH to issue upper.json, or PATH --verify to read it back. No interval
solver or geometry engine is loaded. Geometry and edge membership are separately
rechecked by solve.py --verify.
"""
from pathlib import Path
from collections import defaultdict
import json,argparse,hashlib


def require(x,message):
    if not x:raise ValueError(message)


def load(p):return json.loads(p.read_text(encoding='utf-8'))


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def families(arm):
    require(arm in ('all','plus_ramp','plus_inclined','straight'),'arm')
    return {'level','short','corner_short'} | (set() if arm=='straight' else
           {'ramp','inclined'} if arm=='all' else {arm[5:]})


def eligible(options,arm,removed):
    return [x for x in options if x['family'] in families(arm) and x['id'] not in removed]


def points(options):
    """F[t]-F[t-1] gives the number of tokens put on original route part t."""
    grouped=defaultdict(list)
    for x in options:grouped[x['route_id']].append(x)
    labels=[]
    for rid,seq in grouped.items():
        end=max(x['last'] for x in seq)
        scores=[0]*(end+2)
        for pos in range(end+1):
            scores[pos+1]=max([scores[pos]]+[scores[x['first']]+x['lifts_saved']
                               for x in seq if x['last']==pos])
            if scores[pos+1]>scores[pos]:labels.append([rid,pos,scores[pos+1]-scores[pos]])
    return labels


def issue(options,certificate):
    arms={}
    for name,result in certificate['arms'].items():
        tree=[]
        for node in result['proof']:
            blocked=node['blocked']
            edge=node['cross_conflict']
            entry=dict(blocked=blocked)
            if edge:entry['split']=list(edge)
            else:entry['prices']=points(eligible(options,name,set(blocked)))
            tree.append(entry)
        arms[name]=tree
    return dict(scope='Upper bound on the number of lifts saved among the recorded candidates only. '
                      'Each non-overlapping same-route selection can spend a route part price at most once. '
                      'Cross-route conflicts give exhaustive exclude-one-or-the-other case splits.',arms=arms)


def verify(options,certificate,proof):
    require(set(proof['arms'])==set(certificate['arms'])=={'all','plus_ramp','plus_inclined','straight'},'arms')
    ids={i for i,x in enumerate(options) if x['id']==i and x['lifts_saved']>0}
    require(len(ids)==len(options),'options')
    cross={tuple(sorted(x)) for x in certificate['cross_edges']}
    bounds={}
    for arm,nodes in proof['arms'].items():
        tree={frozenset(x['blocked']):x for x in nodes}
        require(len(tree)==len(nodes),'duplicate branch')
        seen=set()
        def upper(block):
            node=tree[block];seen.add(block)
            if 'split' in node:
                i,j=sorted(node['split'])
                require(i<j and i not in block and j not in block and (i,j) in cross,'invalid split')
                return max(upper(block|{i}),upper(block|{j}))
            prices=node['prices']
            require(all(type(p) is int and p>0 for _,_,p in prices),'invalid price')
            for x in eligible(options,arm,block):
                total=sum(p for rid,k,p in prices if x['route_id']==rid and x['first']<=k<=x['last'])
                require(total>=x['lifts_saved'],'insufficient cover')
            return sum(p for rid,k,p in prices)
        bound=upper(frozenset())
        require(seen==set(tree),'unused branches')
        result=certificate['arms'][arm]
        chosen=set(result['picked'])
        require(len(chosen)==len(result['picked']) and chosen<=ids,'selection')
        require(all(i not in chosen or j not in chosen for i,j in cross),'cross conflict')
        spent=set()
        for i in chosen:
            x=options[i]
            require(x['family'] in families(arm),'family')
            span={(x['route_id'],pos) for pos in range(x['first'],x['last']+1)}
            require(span and not span&spent,'overlap')
            spent.update(span)
        actual=sum(options[i]['lifts_saved'] for i in chosen)
        require(actual==bound==result['score'][0],'duality gap')
        bounds[arm]=bound
    return bounds


def validate(folder,write=False):
    data=load(folder/'catalogue.json');cert=load(folder/'certificate.json')
    require(digest(folder/'catalogue.json')==cert['catalogue_sha256'],'catalogue digest')
    path=folder/'upper.json'
    if write:
        proof=issue(data['options'],cert)
        proof.update(certificate_sha256=digest(folder/'certificate.json'))
        path.write_text(json.dumps(proof,indent=1),encoding='utf-8')
    doc=load(path)
    require(doc['certificate_sha256']==digest(folder/'certificate.json'),'certificate digest')
    return verify(data['options'],cert,doc)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    print(validate(args.folder,not args.verify))
