"""Pair active/blank fields at identical outward normals. Preserve diagnostics that fail qualification."""
from pathlib import Path
import sys,traceback,collections
sys.path.insert(0,str(Path(__file__).resolve().parent))
from extract import *
def span(a):
 a=[x for x in a if x is not None and np.isfinite(x)]
 return float(np.ptp(a)) if len(a)>=2 else None
def safe_delta(a,b):return a-b if a is not None and b is not None else None
def combine(x):
 a=x[True];b=x[False];m=a['meta']
 for v in ['angle','h','src','half','pol','precision','plane_radius','aperture','pml','ct','shift','rot','pad','stretch','launch','ports','source_radius','x','y','z','mode','method']:assert m[v]==b['meta'][v],v
 get=lambda s:{(r['ordinal'],r['port']):r for r in s['ports'] if r['field'] is not None}
 p=get(a);q=get(b)
 assert set(p)==set(q)
 src=m['src'];through=m['thru']
 common=dict(series=m['series'],key=m['key'],source=src,angle=m['angle'],grid=m['h'],aperture=m['aperture'],pml=m['pml'],ct=m['ct'],half=m['half'],prec=m['precision'],pol=m['pol'],active_id=a['id'],blank_id=b['id'],source_kind=m.get('source_variant',m['method']))
 details=[];balance=[]
 for k,u in p.items():
  i,r=k;v=q[k];active_pin=p[i,src];blank_pin=q[i,src]
  incident=bool(u['launch_verified'] and v['launch_verified'])
  # A launched field alone cannot verify a reference that has not reached the output.
  # Insist on all three through planes in the lossless, matched blank.
  refpass=all(k0 in q and q[k0]['guided_db'] is not None and q[k0]['fund_db'] is not None and
      max(abs(q[k0]['guided_db']),abs(q[k0]['fund_db']))<=.005 for k0 in [(ii,through)for ii in (0,1,2)])
  ok=bool(incident and refpass)

  direct=u['guided_ratio'];ref=v['guided_ratio'];fd=u['fund_ratio'];b0=v['fund_ratio']
  role='return' if r==src else 'through' if r==through else 'branch'
  il_all=il(direct,ref) if role=='through' else None
  il_fund=il(fd,b0) if role=='through' else None
  dg=abs(u['LS_guided']**.5-direct**.5)**2 if direct is not None and u['LS_guided'] is not None else None
  refmax=max([item for item in (ref,dg,1.e-30) if item is not None])
  gap=db(ratio(direct,refmax))
  gf=db(ratio(fd,b0)) if b0 else None
  # Branch measurements test nulls, without de-embedding by subtracting blank powers.
  marginal=bool(gap is not None and gap>=10)
  fundamental_good=bool(gf is not None and gf>=10)
  if role=='through':
   if not ok:state='UNCONVERGED'
   elif u['clearance_um']<=0:state='UNRESOLVED'
   else:state='PARTIALLY_VALIDATED'
  elif not ok:state='UNCONVERGED'
  elif not marginal:state='UNRESOLVED'
  else:state='PARTIALLY_VALIDATED'
  details.append(dict(**common,ordinal=i,distance=u['distance_um'],port=r,role=role,inward_fund_fraction=active_pin['input_fund_frac'],reference_fraction=blank_pin['input_fund_frac'],Pin=active_pin['pin_guided'],Pout=direct*active_pin['pin_guided'],Pfund=fd*active_pin['pin_guided'],pin_net=active_pin['pin_flux'],flux_net=u['flux'],launch_pass=incident,reference_delivery_pass=refpass,input_and_reference_pass=ok,clearance=u['clearance_um'],IL_fund=il_fund,IL_all=il_all,IL_net=il(ratio(u['flux'],active_pin['pin_flux']),ratio(v['flux'],blank_pin['pin_flux'])) if role=='through' and u['flux']>0 and v['flux']>0 and active_pin['pin_flux']>0 and blank_pin['pin_flux']>0 else None,raw_guided_db=u['guided_db'],raw_fund_db=u['fund_db'],blank_guided_db=v['guided_db'],blank_fund_db=v['fund_db'],blank_margin_all=db(ratio(direct,ref)) if ref else None,blank_margin_fund=gf,floor_db=db(refmax),margin_db=gap,branch_all_candidate_db=u['guided_db'] if role=='branch' and marginal and ok else None,branch_fund_candidate_db=u['fund_db'] if role=='branch' and fundamental_good and ok else None,return_candidate_db=u['guided_db'] if role=='return' and marginal and ok else None,mode_conversion_fraction=direct-fd,independent_metric_delta_db=safe_delta(u['LS_db'],u['guided_db']),uncorrected_delta_db=safe_delta(u['raw_db'],u['guided_db']),time_net_fraction=u['flux_span']/max(active_pin['pin_flux'],1.e-25),S_re=u['S_co_pol_re'],S_im=u['S_co_pol_im'],status=state,absolute=False))
 for i in sorted({k[0] for k in p}):
  hit=[r for (j,b),r in p.items() if j==i]
  in0=p[i,src];out=p[i,through];e=sum(r['guided_ratio'] for r in hit);r0=sum(r['guided_ratio'] for (j,x),r in q.items() if j==i and x in (src,through))
  # This is an unapportioned remainder and may have either sign under finite-aperture error.
  balance.append(dict(**common,ordinal=i,sum_out_guided=e,blank_sum_out_guided=r0,unallocated=1-e,unallocated_excess=r0-e,box_residual=in0['closed']/in0['pin_flux'] if in0['closed'] is not None and in0['pin_flux']>0 else None,radiation_absolute=None,note='includes truncation, launch and basis error; not radiation or crosstalk'))
 return details,balance
def summarize(rows):
 by=collections.defaultdict(list)
 for v in rows:by[v['key'],v['port']].append(v)
 answers=[]
 for (key,port),group in by.items():
  center=next(v for v in group if v['ordinal']==1)
  u=dict(center)
  for f in ('IL_fund','IL_all','raw_guided_db','raw_fund_db','blank_guided_db'):
   u['spread_'+f]=span([v[f] for v in group])
  u['n_planes']=len(group)
  margin=[r['margin_db'] for r in group if r['margin_db'] is not None]
  u['min_margin']=min(margin) if margin else None
  u['all_planes_incident']=all(v['launch_pass'] for v in group)
  u['all_planes_reference']=all(v['reference_delivery_pass'] for v in group)
  u['through_internal_pass']=u['all_planes_reference'] and u['role']=='through' and u['all_planes_incident'] and len(group)==3 and all(u['spread_'+key] is not None and u['spread_'+key]<=.005 for key in ['IL_fund','IL_all'])
  u['all_planes_xt_pass']=u['all_planes_reference'] and u['role']=='branch' and u['all_planes_incident'] and len(group)==3 and all(v['branch_all_candidate_db'] is not None and v['independent_metric_delta_db'] is not None and abs(v['independent_metric_delta_db'])<=1 for v in group) and u['spread_raw_guided_db']<=1
  answers.append(u)
 return answers
def reciprocal(rows):
 pairs={(v['series'],v['angle'],v['grid'],v['source'],v['port']):v for v in rows if v['S_re'] is not None}
 out=[]
 for (s,a,h,i,j),v in pairs.items():
  if i>=j or (s,a,h,j,i) not in pairs:continue
  w=pairs[s,a,h,j,i];u1=complex(v['S_re'],v['S_im']);u2=complex(w['S_re'],w['S_im'])
  out.append(dict(series=s,angle=a,grid=h,i=i,j=j,forward_re=u1.real,forward_im=u1.imag,reverse_re=u2.real,reverse_im=u2.imag,amp_defect=abs(u1-u2),phase_error_deg=float(np.angle(u1*u2.conjugate(),deg=True)),power_delta_db=safe_delta(db(abs(u1)**2),db(abs(u2)**2)),both_incident=bool(v['all_planes_incident'] and w['all_planes_incident']),both_resolved=bool(v['all_planes_xt_pass'] and w['all_planes_xt_pass']) if v['role']=='branch' else None,absolute_admission=False))
 table(D/'reciprocity.csv',out)
def main():
 data,status,bad=extract();signals=[];budget=[]
 for key,pair in data.items():
  if len(pair)!=2:continue
  try:
   r,b=combine(pair);signals+=r;budget+=b
   for role in pair.values():
    k=role['id']
    ok=all(v['input_and_reference_pass'] for v in r)
    status[k].update(status='PARTIALLY_VALIDATED' if ok else 'UNCONVERGED',reason='入射与端面初检，方向分辨须查逐面表。' if ok else '入射或空白直通三面 ±0.005 dB 筛查未过，详查 reference_delivery_pass。')
  except Exception as e:traceback.print_exc();bad.append([key,repr(e)])
 summaries=summarize(signals);reciprocal(summaries)
 table(D/'paired_planes.csv',signals);table(D/'balances.csv',budget);table(D/'directional_summary.csv',summaries);table(D/'ports.science.csv',list(status.values()))
 save(D/'check_pairs.json',dict(raw_cases=len(status),complete_pairs=len(budget)//3,errors=bad))
 print('paired',len(budget),bad)
 assert not bad
if __name__=='__main__':main()

