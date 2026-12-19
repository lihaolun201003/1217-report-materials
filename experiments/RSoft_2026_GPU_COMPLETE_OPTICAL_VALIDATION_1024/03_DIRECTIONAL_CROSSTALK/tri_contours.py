"""Per-cell fraction of an annular union, with a curvature remainder.
An annulus has reach R−a. In one h×h cell the radial distance differs from its tangent
by at most h²/[4(R−a−2h)]. For a boundary cell, intersect complements of the
locally occupied half-planes. All comparisons refer to physical interior pixels only.
"""
import math
def clip(poly,nx,nz,threshold):
 out=[]
 if not poly:return out
 x,z=poly[-1];d=nx*x+nz*z-threshold
 for X,Z in poly:
  D=nx*X+nz*Z-threshold
  if (d>0)!=(D>0):
   t=d/(d-D);out.append((x+(X-x)*t,z+(Z-z)*t))
  if D>=0:out.append((X,Z))
  x,z,d=X,Z,D
 return out
def fraction(geom,x,z,h):
 a=.5*h;wide=.708*h;P=[(-a,-a),(a,-a),(a,a),(-a,a)]
 for b in geom:
  u=x-b['xc'];v=z-b['zc'];r=math.hypot(u,v);d=r-b['radius']
  if abs(d)-3.5>wide:continue
  if abs(d)-3.5<-wide:return 1.
  sign=1 if d>0 else -1
  P=clip(P,sign*u/r,sign*v/r,3.5-abs(d))
  if not P:return 1.
 return 1-.5*abs(sum(U*V-X*Z for (U,Z),(X,V)in zip(P,P[1:]+P[:1])))/(h*h)
def exact(geom,x,z,h):
 import numpy as np
 return np.array([fraction(geom,u,v,h)for u,v in zip(x.tolist(),z.tolist())])
def max_fill(geom,h):
 return sum(math.sqrt(2)*h/(4*(a['radius']-3.5-2*h)) for a in geom)

