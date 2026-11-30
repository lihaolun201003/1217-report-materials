"""Read native RSoft overlaps and signed flux."""
import csv
import math
import numpy as np

PORTS=("through","cross_plus","cross_minus","reflection","incident")


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def db(x):
    return 10*math.log10(x) if x and x>0 else None


def native_tmn(folder):
    with (folder/"out.tmn").open() as f:
        index=list(map(int,f.readline().split(":",1)[1].split()))
        kind=list(map(int,f.readline().split(":",1)[1].split()))
        f.readline()
        trace=np.loadtxt(f,ndmin=2)
    if trace.shape[1]!=len(index)+1:
        raise ValueError(f"Unexpected monitor layout: {folder}")
    data={}
    for k,port in enumerate(zip(index,kind),1):
        # 128 is the signed square root of signed flux, 1024 is overlap amplitude.
        values=trace[:,k]**2
        if port[1]==128:
            values*=np.sign(trace[:,k])
        stop=trace[-1,0]
        # Evaluate two nonoverlapping windows at the end of the same calculation.
        p=[float(np.mean(values[(trace[:,0]>=i*stop)&(trace[:,0]<j*stop)]))
           for i,j in ((.65,.82),(.82,1.001))]
        data[port]=(p[1],abs(p[0]-p[1]),p[0])
    return data
