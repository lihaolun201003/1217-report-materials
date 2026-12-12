"""Build an offline single-file 1024-route comparison, with no web dependencies."""
import argparse,json,math,sys
from pathlib import Path
from compare import OLD,summary,require
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'master'))
from solve import expand,read


def sample(span,depth=0):
    # The x axis of the profile is true 3D arc length, never chord length.
    if span.center and (span.angle>math.pi/90 or depth<2):
        for part in span.split():yield from sample(part,depth+1)
    else:
        yield span.q,span.radius*span.angle if span.center else math.dist(span.p,span.q)


def extract(folder):
    stats,total=summary(folder)
    archive=next(folder/n for n in ('routes_ramp.json','routes_spatial.json','routes_finish.json') if (folder/n).exists())
    data={}
    for route in read(archive)['routes']:
        rid=route['route_id'];row=stats[rid]
        pieces=list(expand(route))
        pts=[];s=dz=0.;turns=[];radii=[]
        def point(p,tag):
            return [round(p[0],5),round(p[1],5),round(p[2]*1000,3),round(s,6),tag]
        pts.append(point(pieces[0].arc.p,0))
        for x in pieces:
            a=x.arc
            kind=2 if x.tag[-1] in ('inclined_arc','tilted_arc') else int(x.lo!=x.hi)
            if a.center:radii.append(a.radius)
            if kind==2:
                if not turns or abs(turns[-1][1]-s)>1.e-8:turns.append([s,s,a.p[2],a.p[2]])
                turns[-1][1]=s+a.angle*a.radius;turns[-1][3]=a.q[2]
            for p,ds in sample(a):
                s+=ds
                pts.append(point(p,kind))
            dz+=abs(a.q[2]-a.p[2])
        require(abs(s-row['length_mm'])<1.e-6 and abs(dz*1000-row['travel_um'])<1.e-4,'arc totals')
        require(rid not in data,'duplicate route')
        data[rid]=[row['lifts'],round(s,6),row['travel_um'],row['reversals'],pts,
                   [[round(a,4),round(b,4),round((d-c)*1000,3)] for a,b,c,d in turns],
                   route['source_endpoint'],route['target_endpoint']]
    require(len(data)==1024,'route count')
    return dict(rows=data,total=total)


PAGE=r'''<!doctype html><html lang="zh-CN"><meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'">
<title>1024 路 · 空间布线检查器</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f0f4f6;color:#122f3e;font:15px/1.5 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
header{background:#112f3c;color:white}header>div,main{max-width:1340px;margin:auto;padding:18px 28px}
header>div,.bar,.head,.nav,.legend{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
h1,h2{margin:0;font-size:21px;letter-spacing:.02em}h2{font-size:16px}small,.muted{color:#56717e;font-size:13px}
header small{color:#b8d8db}header b{font-size:19px;color:#93e1d3}
.bar{margin-bottom:17px}.nav{justify-content:flex-start;gap:7px}button,input{border:1px solid #b7cad1;background:white;color:inherit;font:inherit;border-radius:7px;padding:7px 12px;min-height:38px}
button{cursor:pointer}button:hover{border-color:#007c76;background:#e5f6f3}button:focus-visible,input:focus-visible{outline:3px solid #e28542}
input[type=number]{width:94px;font-weight:700;text-align:center}input[type=checkbox]{vertical-align:middle;min-height:0}
#nextTurn{color:#a64305;background:#fff3e6;border-color:#edbd94}
.grid{display:grid;grid-template-columns:minmax(320px,.9fr) minmax(420px,1.15fr);gap:16px}
section{background:#fff;border:1px solid #d6e1e6;border-radius:12px;padding:18px;min-width:0}
.right{display:grid;gap:16px;grid-template-rows:auto 1fr}.legend{justify-content:flex-start;font-size:13px;margin-top:12px;gap:16px}
.legend i{width:21px;display:inline-block;border-top:3px solid;vertical-align:middle;margin-right:6px}.legacy{color:#635b9c}.new{color:#00766d}.both{color:#cf5508}
.legacy i{border-top-style:dashed}canvas{display:block;width:100%}#board{aspect-ratio:1}#profile{height:225px;cursor:crosshair;touch-action:pan-y}
table{width:100%;border-collapse:collapse;text-align:right;margin-top:12px;font-size:14px}th,td{padding:7px 4px;border-bottom:1px solid #e5ecef}th:first-child,td:first-child{text-align:left}
th{font-weight:500}td:last-child{font-weight:600}td.neg{color:#00766d}td.pos{color:#aa4314}
#details{border-left:3px solid #eb792b;padding:6px 10px;margin-top:10px;font-size:13px;background:#fff7ef}
#probe{font-size:13px;display:flex;gap:10px;flex-wrap:wrap;min-height:22px}
footer{padding:13px 0;font-size:12px;color:#5e7782}#status{font-size:13px}
@media(max-width:870px){.grid{grid-template-columns:1fr}header>div,main{padding:12px}section{padding:12px}.nav{gap:5px}#board{max-height:500px;max-width:500px;margin:auto}button{padding:6px 10px}table{font-size:13px}#profile{height:205px}}
</style>
<header><div><div><small>1024 路　 /　离线工程检查</small><h1>空间布线对照</h1></div><div><small>全板升降　</small><b id="total"></b>　 <small>同层交叉　</small><b>0</b></div></div></header>
<main>
<div class="bar"><div class="nav"><label for="rid">路线 ID</label><button id="prev" aria-label="上一条">‹</button><input id="rid" type="number" min="1" max="1024" required><button id="next" aria-label="下一条">›</button><span class="muted">/ 1024</span></div>
<div class="nav"><button id="nextTurn">下一条边转边升降</button><button id="drop">升降减少最多</button><button id="more">下一条升降增加</button></div></div>
<div class="grid"><section><div class="head"><h2>板面投影 · XY</h2><label class="muted"><input id="context" type="checkbox"> 显示新版全板背景</label></div>
<div class="legend"><span class="legacy"><i></i>原版</span><span class="new"><i></i>新版</span><span class="both"><i></i>新版同步转弯与升降</span></div>
<canvas id="board" aria-label="路线在 150 毫米正方形板内的 XY 投影"></canvas>
<div class="head muted"><span>○ 起点　■ 终点</span><span>板宽与板高均为 150 mm</span></div></section>
<div class="right"><section><div class="head"><h2 id="name"></h2><span class="muted" id="ports"></span></div>
<table><thead><tr><th>单路指标</th><th class="legacy">原版</th><th class="new">新版</th><th>新版 − 原版</th></tr></thead><tbody id="metrics"></tbody></table>
<div id="details"></div></section>
<section><div class="head"><h2>沿线高度 · Z</h2><span class="muted">横轴为从起点出发的三维弧长</span></div>
<canvas id="profile" aria-label="按真实弧长比较两版高度曲线"></canvas>
<div id="probe" aria-live="polite"></div><small>移动或轻触高度图，联动查看两版相同弧长处的板面位置。</small></section></div></div>
<footer>圆弧经细分绘制，游标读数为图上插值。表中长度按三维线段与圆弧计算。投影相交不代表同层交叉，精确间距请核对 validation.json。</footer>
</main>
<script>
const [old,now]=__ARCHIVE__;
const $=x=>document.getElementById(x),A='#635b9c',B='#00766d',C='#e3660d',ink='#42606f';
let id=1,probe=null,xMax=1;
const ids=Array.from({length:1024},(_,i)=>i+1),turns=ids.filter(i=>now.rows[i][5].length),increased=ids.filter(i=>now.rows[i][0]>old.rows[i][0]);
const best=list=>list.reduce((i,j)=>old.rows[j][0]-now.rows[j][0]>old.rows[i][0]-now.rows[i][0]?j:i);
$('total').textContent=old.total.lifts+' → '+now.total.lifts;
function init(el){
 const rect=el.getBoundingClientRect(),w=rect.width,h=rect.height,dpr=window.devicePixelRatio||1;
 el.width=Math.round(w*dpr);el.height=Math.round(h*dpr);const c=el.getContext('2d');c.scale(dpr,dpr);c.font='12px Segoe UI, Microsoft YaHei, sans-serif';c.lineJoin='round';return [c,w,h]
}
function text(c,s,x,y,align='center'){c.fillStyle=ink;c.textAlign=align;c.fillText(s,x,y)}
function line(c,a,b,color,width=1){c.beginPath();c.moveTo(...a);c.lineTo(...b);c.strokeStyle=color;c.lineWidth=width;c.stroke()}
function curve(c,pts,map,color,width,dash=[],highlight=false){
 c.beginPath();for(let i=0;i<pts.length;i++){const q=map(pts[i]);if(!i||(highlight&&pts[i][4]!==2))c.moveTo(...q);else c.lineTo(...q)}
 c.lineWidth=width;c.strokeStyle=color;c.setLineDash(dash);c.stroke();c.setLineDash([])
}
function sample(pts,s){
 if(s==null||s>pts.at(-1)[3])return null;
 let i=1;while(i<pts.length-1&&pts[i][3]<s)i++;
 const a=pts[i-1],b=pts[i],t=(s-a[3])/(b[3]-a[3]||1);return a.map((n,j)=>n+t*(b[j]-n))
}
function dot(c,p,color){c.fillStyle=color;c.strokeStyle='#fff';c.lineWidth=1.5;c.beginPath();c.arc(...p,5,0,2*Math.PI);c.fill();c.stroke()}
function draw(){
 const o=old.rows[id][4],n=now.rows[id][4],u=sample(o,probe),v=sample(n,probe);
 const [c,w,h]=init($('board')),size=Math.min(w-51,h-55),X=x=>34+x*size/150,Y=y=>16+(150-y)*size/150,xy=p=>[X(p[0]),Y(p[1])];
 c.fillStyle='#f6fafb';c.fillRect(X(0),Y(150),size,size);
 for(let i=0;i<=150;i+=25){line(c,[X(i),Y(0)],[X(i),Y(150)],'#d8e3e8');line(c,[X(0),Y(i)],[X(150),Y(i)],'#d8e3e8');text(c,i,X(i),Y(0)+17);text(c,i,X(0)-7,Y(i)+4,'right')}
 text(c,'X / mm',X(75),Y(0)+34);text(c,'Y',11,10);
 if($('context').checked)for(let j=1;j<=1024;j++)curve(c,now.rows[j][4],xy,'#41647513',.65);
 const [z,W,H]=init($('profile')),sx=s=>48+s*(W-63)/xMax,sy=y=>15+(.65-y/1000)*(H-55),zz=p=>[sx(p[3]),sy(p[2])];
 for(let k=-325;k<=625;k+=50){line(z,[sx(0),sy(k)],[sx(xMax),sy(k)],k===25||k===525?'#9cb9be':'#edf2f5');if([625,525,375,225,25,-125,-325].includes(k))text(z,k,41,sy(k)+4,'right')}
 text(z,'μm',4,12,'left');
 for(let j=0;j<=4;j++){let s=j*xMax/4;line(z,[sx(s),sy(-350)],[sx(s),sy(650)],'#dbe5ea');text(z,s.toFixed(0),sx(s),H-22)}
 text(z,'弧长 / mm',sx(xMax/2),H-4);
 for(let [ctx,map] of [[c,xy],[z,zz]]){
   curve(ctx,o,map,A,4.5,[6,4]);curve(ctx,n,map,B,2.6);curve(ctx,n,map,C,4,[],true);
 }
 dot(c,xy(n[0]),B);const end=xy(n.at(-1));c.fillStyle=B;c.fillRect(end[0]-4,end[1]-4,8,8);
 if(probe!=null){
   line(z,[sx(probe),sy(-350)],[sx(probe),sy(650)],ink);
   for(let [p,col] of [[u,A],[v,B]])if(p){dot(c,xy(p),col);dot(z,zz(p),col)}
 }
 $('probe').textContent=probe==null?'':('弧长 '+probe.toFixed(2)+' mm　原版 '+(u?u[2].toFixed(1)+' μm':'已结束')+'　新版 '+(v?v[2].toFixed(1)+' μm':'已结束'))
}
function choose(i){
 if(!Number.isInteger(i)||i<1||i>1024){$('rid').value=id;return}
 id=i;$('rid').value=id;
 const a=old.rows[id],b=now.rows[id];
 $('name').textContent='路线 #'+id;$('ports').textContent=b[6]+'  →  '+b[7];
 $('metrics').replaceChildren();
 ['升降次数','长度 / mm','垂向行程 / μm','升降反向次数'].forEach((label,k)=>{
  let row=$('metrics').insertRow(),places=k===1?3:0,d=+(b[k]-a[k]).toFixed(places);
  for(let s of [label,a[k].toFixed(places),b[k].toFixed(places),(d>0?'+':'')+d.toFixed(places)])row.insertCell().textContent=s;
  row.cells[3].className=d<0?'neg':d>0?'pos':''
 });
 const arcs=b[5];
 $('details').textContent=arcs.length?arcs.map(([a,b,h])=>'同步转弯段　'+a.toFixed(2)+' – '+b.toFixed(2)+' mm　'+(h>=0?'上升 ':'下降 ')+Math.abs(h).toFixed(1)+' μm').join('　'):'新版此路线没有同时转弯与升降的圆弧。';
 xMax=Math.ceil(Math.max(a[1],b[1])/20)*20;
 probe=arcs.length?(arcs[0][0]+arcs[0][1])/2:null;draw()
}
$('rid').onchange=e=>choose(+e.target.value);
$('rid').onkeydown=e=>{if(e.key==='Enter'){choose(+$('rid').value);$('rid').select()}};
$('prev').onclick=()=>choose(id===1?1024:id-1);$('next').onclick=()=>choose(id%1024+1);
$('context').onchange=draw;$('drop').onclick=()=>choose(best(ids));
for(let [btn,list] of [['nextTurn',turns],['more',increased]]){$(btn).disabled=!list.length;$(btn).onclick=()=>choose(list.find(i=>i>id)||list[0])}
function move(e){let r=this.getBoundingClientRect();probe=xMax*Math.max(0,Math.min(1,(e.clientX-r.left-48)/(r.width-63)));draw()}
$('profile').onpointermove=move;$('profile').onpointerdown=move;
window.addEventListener('resize',draw);choose(best(turns.length?turns:ids))
</script></html>'''


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    args=cli.parse_args()
    boards=extract(OLD),extract(args.folder)
    require(all(boards[0]['rows'][i][6:]==boards[1]['rows'][i][6:] for i in range(1,1025)),'ports')
    payload=json.dumps(boards,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    target=args.folder/'view.html'
    target.write_text(PAGE.replace('__ARCHIVE__',payload),encoding='utf-8')
    print(target,target.stat().st_size,'bytes, 1024 routes,',sum(bool(x[5]) for x in boards[1]['rows'].values()),'with inclined arcs')


if __name__=='__main__':main()
