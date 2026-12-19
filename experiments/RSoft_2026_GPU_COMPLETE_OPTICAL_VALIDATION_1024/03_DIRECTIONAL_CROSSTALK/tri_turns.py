from tri_shape import *
if __name__=='__main__':
 a=[]
 for i,(s,h,yaw)in enumerate([('559',.18,0),('744',.24,0),('980',.24,0),('559',.24,6),('559',.24,18),('559',.24,35),('980',.24,-18),('744',.18,0)]):
  tag='merged'+('Y'+str(abs(yaw))if yaw else '')
  a.append(write(s,sets(s)[-1],h,True,1.002+.0002*i,rewrite=alter,tag=tag,yaw=yaw,scene=True))
 commit('material_rotation',a)
