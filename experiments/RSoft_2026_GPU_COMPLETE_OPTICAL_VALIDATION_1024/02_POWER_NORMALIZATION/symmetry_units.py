"""Measure whether Unit Power refers to the simulated half or its mirrored aperture."""
from remove_normalization import *
def run():
 q=[
  make('sym_peak',1,None,0,half=True,prio=9.33),
  make('sym_powerhalf',1,2,0,half=True,prio=9.34),
  make('sym_powerhalf_W',1,2,1,half=True,prio=9.35),
  make('sym_powerp05',.5,2,0,half=True,prio=9.36),
  make('sym_TE',2,2,0,half=True,pol=0,prio=9.66),
  make('sym_rev',2,2,0,half=True,sgn=-1,prio=10.02),
  make('sym_h150',2,2,0,half=True,h=.15,prio=10.32),
  make('sym_h100',2,2,0,half=True,h=.1,prio=10.34),
  make('sym_norm',2,2,0,1,half=True,prio=10.35)]
 atomic(D/'symmetry_units.queue.jsonl',lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j in q)))
 print(len(q))
if __name__=='__main__':run()

