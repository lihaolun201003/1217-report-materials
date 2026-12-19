from gpu_open import *
def recover():
 k='cuop_same_Z2177_C_active';d=Q/k
 cf=load(d/'parameters.json');ans=load(d/'answer.json');job=load(d/'task.json')
 assert cf['id']==k and ans['steps']==76601 and sha(d/'trajectory.npz')==ans['output_sha']
 assert job['state']=='FAILED' and "x is not a file in the archive" in (d/'console.log').read_text()
 with np.load(d/'trajectory.npz')as f:
  proof=validate(cf,f['x'],f['y'],f['output'],f['samples'])
 proof.update(verify_sha=sha(Path(__file__)),reader_sha=sha(D/'gpu_open.py'),initial_checksum=sha(d/'task.json'),initial_process='FAILED',
  recovery='CPU historical summary omits axes. Read full field archive via its independent raw hash.',
  solver_s=ans['runtime_s'],raw_speed_ratio=proof['cpu_original_s']/ans['runtime_s'],scope='same matrices, source and discrete operations; timing from different machine loads, no speed claim beyond this trajectory')
 save(Q/'pilot_recovery.json',proof);save(Path('receipt.json'),proof);print(proof)
 if proof['cpu_xcheck']:
  todo=[controls('Z2177','MW',True,10.543),controls('Z1778','F',False,10.604)]
  file('wider_control',todo)
if __name__=='__main__':recover()
