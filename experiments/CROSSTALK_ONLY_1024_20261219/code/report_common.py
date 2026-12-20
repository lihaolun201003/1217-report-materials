"""Layout and reusable quantitative tables for the research report."""
from pdf_layout import *
def f(x,p=2):return dbn(x,p)
def signed(x,n=3):return dbn(x,n,True)
def extent(t,key='xt_db',n=2):return f(t[key].min(),n)+' 至 '+f(t[key].max(),n)
def P(x):return pct(x,2)
def branch_name(r):
    if r.qualified:return '绝对通过'
    return '双档' if r.grid_pass else '单档' if r.plane_pass else '未过'
def btable(d,method,focus=FOCUS):
    rows=[]
    for name in focus:
        r=d.board(name,method)
        rows.append([case_name(name),pairname(r.source,r.receiver),f(r.max_pair_db),channel(r.max_rx_id),f(r.max_rx_db),f(r.mean_db),f(r.p95_db),f(r.p99_db)])
    return rows
HEAD=['方案','最强通道对','单对','峰值端','累计峰值','均值','P95','P99']
WIDTH=[78,75,53,43,66,53,51,51]

