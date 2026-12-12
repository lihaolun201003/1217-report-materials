"""Arc consistency for route alternatives, using exact binary conflict edges."""
from collections import deque

def supports(costs,edges):
    graph=[{} for _ in costs]
    for i,k,j,l in edges:
        graph[i].setdefault(j,[0]*len(costs[i]))[k] |= 1<<l
        graph[j].setdefault(i,[0]*len(costs[j]))[l] |= 1<<k
    return graph


def propagate(graph,domains,start):
    dom=list(domains)
    queue=deque(start)
    while queue:
        i=queue.popleft()
        for j in graph[i]:
            old=dom[j]
            new=old
            for k,row in enumerate(graph[j][i]):
                if (old>>k)&1 and row&dom[i]==dom[i]:new^=1<<k
            if not new:return None
            if old!=new:
                dom[j]=new
                queue.append(j)
    return dom


def narrow(dom,i,k):
    s=list(dom)
    s[i]=1<<k
    return s
