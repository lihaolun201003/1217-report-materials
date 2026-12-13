"""Headless, disposable, offline rendering test of the generated document.
The renderer never opens a user's browser profile or connects to a remote service.
This optional test requires a locally installed Chromium-family browser CLI."""
from common import *
import re,tempfile,html,psutil,struct,argparse

SRC=ROOT/'15_final_report'
STAGE=S/'viewer_preview'
HOOK='// VIEWER_TEST_HOOK'
INSPECTION=r"""
 const order=[];
 const same=(q,p)=>q.length===p.length && q.every((v,i)=>v===p[i]);
 let checks=0;
 const test=(v,why)=>{checks++;require(v,why)};
 function fit(){
    test(document.documentElement.scrollWidth<=window.innerWidth+1,'page overflow '+window.innerWidth);
    for(const e of document.querySelectorAll('th,td,button,header,section')) {
      test(e.scrollWidth<=e.clientWidth+2,'component overflow '+e.tagName+' '+e.textContent.slice(0,24))
    }
    for(const k of ['geometry','profile','diff'])test($(k).clientWidth>210,'chart width')
 }
 const historic=real;
 if(window.innerWidth>1000){
   for(const [i,G] of D.geometry.entries()){
      const line=decode(G);
      test(line.flat.length>1 && line.flat.every(p=>p.length===4&&p.every(Number.isFinite)),'bad curve '+i);
      test(line.groups.filter(([kind])=>kind>0).length>=line.lifts,'missing part '+i)
   }
   for(let i=0;i<1024;i++){
      const ref=D.geometry[D.table.Z1778[i][0]][0];
      for(const k of keys){
         const actual=D.geometry[D.table[k][i][0]][0];
         test(same(ref[0],actual[0])&&same(ref.at(-1).slice(1,4),actual.at(-1).slice(1,4)),'mismatched terminal '+k+' '+i)
      }
   }
 }
 for(const key of keys){
    for(const mode of real?[2,3]:[2]){
      $('left').value=key;$('right').value='Z1778';$('scope').value=String(mode);
      $('scope').dispatchEvent(new Event('change'));
      for(const id of ['gain','cost','peak']) {
         $(id).click();
         const v=id==='peak'?source:delta;
         test(v[picked-1]===(id==='gain'?Math.min(...v):Math.max(...v)),'extreme channel');
      }
      const before=delta[picked-1];$('swap').click();
      test(delta[picked-1]===-before && A==='Z1778' && B===key,'board swap');
      order.push([key,mode]);fit()
    }
 }
 if(keys.includes('O2')){
   $('bottleneck').click();test(picked===610&&A==='O2'&&B==='Z1778','O2');
   $('qfront').click();test(A==='Q1779'&&B==='O2'&&delta[picked-1]===Math.min(...delta),'peak constrained front');
   $('front').click();test(A==='P1779'&&B==='O1'&&delta[picked-1]===Math.min(...delta),'front');
 }
 $('seven').click();test(picked===741 && A==='Z1778' && paths[0].parts.length===1,'741');
 $('previous').click();test(picked===740,'previous');$('next').click();test(picked===741,'next');
 $('rid').value='1024';$('rid').dispatchEvent(new Event('change'));test(picked===1024&&$('next').disabled,'last');
 $('six').click();test(picked===637 && A==='Z2177' && B==='Z2188','637');
 $('plan').click();test(+$('pitch').value===90,'plan');
 $('iso').click();test(+$('pitch').value===33,'iso');
 $('scope').value='2';sync();
 three();heightChart();comparison();fit();
 test($('body').rows.length===(real?12:3),'row count');
 const info={width:window.innerWidth,pairs:order.length,geometries:D.geometry.length,checks,pass:true,release:D.release};
 const p=document.createElement('output');p.setAttribute('id','checkResults');
 p.textContent=JSON.stringify(info);p.hidden=true;document.body.append(p);
 $('payload').textContent='';
"""

def render(path,exe,w,h,shot):
    text=path.read_text(encoding='utf-8')
    assert text.count(HOOK)==1 and not re.search(r'(?:src|href)\s*=\s*["\']https?://|\bfetch\s*\(|WebSocket|XMLHttpRequest',text)
    S.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=S,prefix='viewer_render_',ignore_cleanup_errors=True) as td:
        folder=Path(td);doc=folder/'inspect.html'
        hook=INSPECTION.replace("document.body.append(p)","window.parent.document.body.append(p)")
        page=text.replace(HOOK,hook).replace('console.error(error);',"""console.error(error);
 window.parent.document.getElementById("why").textContent=error.message;""")
        wrapper=f'''<!doctype html><html><head><meta charset="utf-8"><style>body{{margin:0}}iframe{{border:0;display:block}}</style></head><body>
<iframe width="{w}" height="{h}" srcdoc="{html.escape(page,quote=True)}"></iframe><p id="why"></p></body></html>'''
        doc.write_text(wrapper,encoding='utf-8',newline='\n')
        args=[str(exe),'--headless','--user-data-dir='+str(folder/'isolated'),
             '--disable-background-networking','--disable-default-apps','--disable-extensions','--no-first-run',
             '--disable-sync','--no-default-browser-check','--disable-gpu','--hide-scrollbars','--no-pings',
             '--disable-component-update','--no-service-autorun','--force-device-scale-factor=1',
             '--window-size='+str(max(w+24,530))+','+str(h+126),'--virtual-time-budget=12000','--dump-dom']
        if shot:args.append('--screenshot='+str(folder/'layout.png'))
        args.append(doc.as_uri())
        opt={'creationflags':subprocess.CREATE_NO_WINDOW} if os.name=='nt' else {}
        p=subprocess.run(args,cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=90,**opt)
        html0=p.stdout.decode('utf-8',errors='replace')
        m=re.search(r'<output id="checkResults"[^>]*>([^<]+)</output>',html0)
        if p.returncode!=0 or not m:
            msg=re.search(r'<p id="why"[^>]*>([^<]*)</p>',html0)
            raise ValueError((p.returncode,msg[1] if msg else None,p.stderr.decode(errors='ignore')[-250:]))
        result=json.loads(html.unescape(m[1]));assert result['pass'] and result['width']==w,(w,result)
        if shot:
            z=(folder/'layout.png').read_bytes()
            assert z[:8]==b'\x89PNG\r\n\x1a\n' and all(i>=j for i,j in zip(struct.unpack('>II',z[16:24]),(w,h)))
            (STAGE/f'layout_{w}.png').write_bytes(z)
        print(w,result['pairs'],result['checks'],flush=True)
        return result
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--preview',action='store_true')
    p.add_argument('--png',action='store_true')
    p.add_argument('--browser',type=Path)
    p.add_argument('--width',nargs='+',type=int,default=[1280,850,390,320])
    a=p.parse_args()
    STAGE.mkdir(exist_ok=True,parents=True)
    if not a.browser:
        found=[shutil.which(k) for k in ['chromium','google-chrome','msedge']]+[
            'C:/Program Files/Google/Chrome/Application/chrome.exe',
            'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe']
        a.browser=next(Path(v) for v in found if v and Path(v).is_file())
    folder=STAGE if a.preview else SRC
    doc=folder/'route-viewer.html'
    info=jread(folder/'viewer_sources.json')
    assert info['viewer_sha256']==sha(doc)
    verdict=[]
    for w in a.width:
        if psutil.virtual_memory().available<1.38*2**30:raise RuntimeError('insufficient headroom for a renderer')
        r=render(doc,a.browser,w,1670 if w>950 else 2650 if w>=820 else 3020,a.png)
        assert r['release']==info['release'] and r['geometries']==info['unique_geometries']
        assert r['pairs']==info['boards']*(1 if a.preview else 2)
        verdict.append(r)
    if not a.preview and len(a.width)>=4:
        jwrite(SRC/'viewer_checks.json',dict(viewer_sha256=sha(doc),browser=a.browser.name,results=verdict))
if __name__=='__main__':main()

