"""Cross-check both lower-bound algorithms and both proof readers by enumeration."""
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations, product
import math
from random import Random
from types import SimpleNamespace

from check import tree_bound, bound
from fast import optimize
from solve import minimum, require, g, through_spans


def test_rising_turn():
    for angle in (.007,-.007):
        a,b=(1.,0.,0.),(0.,1.,0.)
        x=(math.cos(angle),0.,math.sin(angle))
        y=(0.,math.cos(angle),math.sin(angle))
        first=g.arc_data((10.,10.,.025),a,x,15.,'vertical_arc')
        straight=g.line(first['end'],g.add(first['end'],10.,x))
        turn=g.arc_data(straight['end'],x,y,15.,'tilted_arc')
        out=g.line(turn['end'],g.add(turn['end'],10.,y))
        last=g.arc_data(out['end'],y,b,15.,'vertical_arc')
        seq=[first,straight,turn,out,last]
        spans=list(through_spans(1,0,seq))
        require(all((p.arc.q[2]-p.arc.p[2])*angle>0 for p in spans),'slope')
        require(all(p.lo<=min(p.arc.q[2],p.arc.p[2])*2000 and
                    p.hi>=max(p.arc.q[2],p.arc.p[2])*2000 for p in spans),'height bound')
        wrong=dict(turn,radius_mm=14.)
        try:
            list(through_spans(1,0,[first,straight,wrong,out,last]))
        except ValueError:
            continue
        raise ValueError('Invalid inclined arc accepted')


def test_exact():
    rng=Random(3195)
    branched=0
    for _ in range(60):
        n=rng.randint(3,7)
        m=rng.randint(2,4)
        lib=[]
        for i in range(n):
            opts=[SimpleNamespace(sources=[j],stats=dict(lifts=rng.randint(0,7))) for j in range(m)]
            lib.append(sorted(opts,key=lambda x:x.stats['lifts']))
        costs=[[o.stats['lifts'] for o in row] for row in lib]
        edges={(i,k,j,l):dict(piece_a=0,piece_b=0)
               for i,j in combinations(range(n),2) for k,l in product(range(m),repeat=2)
               if lib[i][k].sources!=lib[j][l].sources and rng.random()<.44}

        def score(sel):
            require(all(sel[i]!=k or sel[j]!=l for i,k,j,l in edges),'infeasible selection')
            return sum(costs[i][s] for i,s in enumerate(sel))

        optimum=min(score(sel) for sel in product(range(m),repeat=n)
                    if all(sel[i]!=k or sel[j]!=l for i,k,j,l in edges))
        with redirect_stdout(StringIO()):
            sel,b,proof=optimize(lib,edges)
        branched+=proof['states']>1
        other,_=minimum(lib,edges)
        require(tree_bound(costs,edges,proof)==optimum==bound(costs,edges)==b,'proof mismatch')
        require(score(sel)==score(other)==optimum,'selection mismatch')
        with redirect_stdout(StringIO()):
            sel,b,proof=optimize(lib,edges,strong=True)
        require(tree_bound(costs,edges,proof)==optimum==b==score(sel),'clique proof mismatch')
    require(branched>0,'did not exercise partitioning')


if __name__=='__main__':
    test_exact()
    test_rising_turn()
    print('Passed 60 exhaustive consistency checks and through-ramp tests')
