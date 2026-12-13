"""Load v3 outside the experiment environment, check actual parts and rejected requests.

No optical values are mocked. --prepare only writes real, unsigned query examples.
"""
from common import *
import tempfile,copy
DB=ROOT/'08_optical_database_v3'/'RSoft_7um_1310nm_OpticalDB_v3.0'
G=ROOT/'01_geometry_extraction'
EXAMPLES=DB.parent/'examples.jsonl'
sys.path.insert(0,str(DB))
import optical_model as api

def parts():
    """Independently enumerate part dictionaries from 7 selected routesets and 24 source boards."""
    expected=jread(G/'spatial_hashes.json')
    seen={}
    src={a['board']:EX/a['file'] for a in cread(G/'input_boards.csv')}
    assert len(src)==31 and sum(k.startswith('Z') for k in src)==7
    assert all(sha(src[v['board']])==v['sha256'] for v in cread(G/'input_boards.csv'))
    inputs=jread(Z/'result/proof.json')['inputs']
    assert len(inputs)==24
    for j,q in enumerate(inputs):assert src[f'L{j:02d}'].samefile(Z/'result'/q['directory']/q['file'])
    for tag,path in src.items():
        board=jread(path)
        assert len(board['routes'])==1024
        for route in board['routes']:
            for p in route['parts']:
                if p['kind'] in ['flat','transition']:continue
                h=uid(p)[:20]
                assert expected[h]==uid(p)
                if h in seen:assert p==seen[h]
                else:seen[h]=p
    assert seen.keys()==expected.keys() and len(seen)==173
    return seen

def prepare(write=False):
    values=parts()
    turn='9d53944a25b629bbaaf6';ramp='0693711f4af8acc4113c'
    assert values[turn]['kind']=='skew_turn' and values[ramp]['kind']=='through_ramp'
    cp=next(c for c in cread(DB/'frozen_crossings.csv') if c['id']=='G4_4')
    rows=[
        dict(op='spatial',part_or_id=turn,scope='fund',wavelength_nm=1310),
        dict(op='spatial',part_or_id=values[turn],scope='guided'),
        dict(op='spatial',part_or_id=ramp,scope='fund'),
        dict(op='lookup',i=ramp,scope='guided'),
        dict(op='propagation',length_mm=100),
        dict(op='vertical',height_um=-450,radius_mm=15,scope='fund'),
        dict(op='planar',sequence_mm=[[15*math.pi/2,1/15]],scope='guided'),
        dict(op='frozen_crossings',board='G4',route_id=4,route_hash=cp['route_hash'])]
    text=''.join(json.dumps(a,allow_nan=False,ensure_ascii=True,separators=(',',':'))+'\n' for a in rows)
    if write:EXAMPLES.write_text(text,encoding='utf-8',newline='\n')
    assert text==EXAMPLES.read_text(encoding='utf-8')
    print(len(rows),'real queries,',len(values),'full part hashes')
    return rows,values

def negative():
    v=[None,[],dict(op='missing'),dict(op='lookup',i='invalid'),dict(op='spatial',part_or_id='V50'),
        dict(op='spatial',part_or_id={'kind':'skew_turn','pieces':[]}),dict(op='spatial',part_or_id=5),
        dict(op='vertical',height_um=False),dict(op='vertical',height_um=600),
        dict(op='vertical',height_um=150,radius_mm=20),dict(op='vertical',height_um=50.0001),
        dict(op='vertical',height_um=50,scope='all_vector'),dict(op='planar',sequence_mm=[]),
        dict(op='planar',sequence_mm=[[.1,0.]]),dict(op='planar',sequence_mm=[[-1,1]]),
        dict(op='frozen_crossings',board='not_a_board',route_id=1),dict(op='frozen_crossings',board='G4',route_id=True),
        dict(op='frozen_crossings',board='G4',route_id=1,route_hash='0'*64),
        dict(op='propagation',length_mm=-1),dict(op='propagation',length_mm=1,alpha_db_per_cm=-1),
        dict(op='propagation',length_mm=True),dict(op='propagation',length_mm=1e308,alpha_db_per_cm=1e308),
        dict(op='crosstalk',board='Z1778',i=178,j=391)]
    for k,m in {**api.PARAMETERS,'extra':'ignored?'}.items():
        v.append(dict(op='vertical',height_um=50,**{k:m+.0001 if isinstance(m,float) else str(m)+'_other'}))
    return [json.dumps(a,allow_nan=False) for a in v]+['[', '{"op":"propagation","length_mm":1,"length_mm":2}',
        '{"op":"propagation","length_mm":1e900}','{"op":"propagation","length_mm":NaN}']

def go(p,*args,inp=None):
    # -I and -S exclude the experiment and installed site packages.
    return subprocess.run([sys.executable,'-I','-S',str(p/'optical_model.py'),*args],cwd=p,
                          text=True,input=inp,capture_output=True,timeout=150,encoding='utf-8')
def validate():
    release=api.verify_release()
    samples,seen=prepare()
    calls=0;neg=0
    for k,p in seen.items():
        for mode in api.SCOPES:
            pure=api.spatial_loss(p,mode,**api.PARAMETERS)
            assert pure==api.spatial_loss(k,mode)==api.lookup(k,mode)
            assert pure['lower_db']<=pure['value_db']<=pure['upper_db'] and pure['value_db']>0
            calls+=1
        altered=copy.deepcopy(p)
        altered['pieces'][-1]['end'][0]+=.000001
        assert api.spatial_loss(altered)['value_db'] is None
        neg+=1
    assert calls==346 and neg==173
    bad=negative()
    with tempfile.TemporaryDirectory(prefix='v3_test_',dir=S) as d:
        p=Path(d)
        for name in ['library.csv','frozen_crossings.csv','release.json','optical_model.py']:
            shutil.copyfile(DB/name,p/name)
        result=go(p,'--verify')
        assert result.returncode==0 and result.stdout.strip()==release,result.stderr
        ok=go(p,str(EXAMPLES))
        assert ok.returncode==0,ok.stderr
        vals=list(map(json.loads,ok.stdout.splitlines()))
        assert len(vals)==len(samples)
        for i,(r,s) in enumerate(zip(vals,samples),1):
            assert r==dict(line=i,release=release,**api.query(s))
            assert r['value_db'] is not None
        assert vals[4]['value_db']==.5 and vals[6]['id']=='p4'
        failed=go(p,inp='\n'.join(bad)+'\n')
        assert failed.returncode==2,failed.stderr
        unavailable=list(map(json.loads,failed.stdout.splitlines()))
        assert len(unavailable)==len(bad)
        assert all(v['status'] in ('out_of_domain','unresolved') and v.get('value_db') is None and
                   v.get('absolute_power') is None for v in unavailable)
        # Alter the throwaway duplicate only. No change to any release file.
        with (p/'library.csv').open('ab') as f:f.write(b'\n')
        corrupt=go(p,'--verify')
        assert corrupt.returncode!=0 and 'mismatched release file library.csv' in corrupt.stderr
    assert api.verify_release()==release
    report=dict(release=release,complete_spatial_dict_queries=calls,one_nm_mutations_rejected=neg,
          standalone_python='-I -S',jsonl_examples=len(vals),unavailable_rejected=len(bad),
          one_byte_copy_corruption_detected=True,examples_sha256=sha(EXAMPLES))
    jwrite(DB.parent/'standalone_check.json',report)
    jwrite(DB.parent/'example_outputs.json',vals)
    print(report)
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare(True)
    else:validate()

