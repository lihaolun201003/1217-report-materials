// Limit the forbidden height band to the remaining vertical component of
// Euclidean clearance. Positions and lengths are mm. Grid levels are 0..19.
#include <iostream>
#include <vector>
#include <algorithm>
#include <iomanip>
#include <cmath>
#include <array>
#include <stdexcept>
#include <numeric>
using namespace std;
struct P{
    double x,y,z;
    P operator+(P b)const{return {x+b.x,y+b.y,z+b.z};}
    P operator-(P b)const{return {x-b.x,y-b.y,z-b.z};}
    P operator*(double s)const{return {x*s,y*s,z*s};}
    double sq()const{return x*x+y*y;}
    double dot(P b)const{return x*b.x+y*b.y;}
    double cross(P b)const{return x*b.y-y*b.x;}
};
struct Segment{
    P p,q,c; double angle,len;
    void read(){
        cin>>p.x>>p.y>>p.z>>q.x>>q.y>>q.z>>c.x>>c.y>>c.z>>angle;
        if(!cin)throw runtime_error("truncated input");
        P v=angle?p-c:p-q;
        len=sqrt(v.sq()+v.z*v.z)*(angle?angle:1);
    }
    P at(double u)const{
        if(!angle)return p+(q-p)*u;
        return c+((p-c)*sin((1-u)*angle)+(q-c)*sin(u*angle))*(1/sin(angle));
    }
};
double step;
bool sphere;
double sqdist(P p,P a,P b){
    P v=b-a;return (p-a-v*clamp((p-a).dot(v)/v.sq(),0.,1.)).sq();
}
double distance(P a,P b,P c,P d){
    if((b-a).cross(c-a)*(b-a).cross(d-a)<0 && (d-c).cross(a-c)*(d-c).cross(b-c)<0)return 0;
    return sqrt(min({sqdist(a,c,d),sqdist(b,c,d),sqdist(c,a,b),sqdist(d,a,b)}));
}
struct Bar{double lo,hi;};
struct Cell{
    P a,b; int id,seg,run=0; double u;
    double lo,hi;
    vector<Bar> bars;
    unsigned blocked=0;
};
vector<Cell> obs;
vector<int> bins[310][310];
constexpr int N=1024;
struct Route{
    int src,lifts,travel;
    double extra;
    vector<Segment> path,original;
    vector<Cell> cells;
    vector<array<int,3>> selected;
    bool updated=false;
};
Route board[N+1];
int bucket(double x){return 3+int(x*2);}
double level(double z){return (z+.325)*20;}
void put(Cell c){
    int ix=bucket(.5*(c.a.x+c.b.x)),iy=bucket(.5*(c.a.y+c.b.y));
    bins[ix][iy].push_back(int(obs.size())); obs.push_back(move(c));
}
void discretize(int id,int seg,const Segment &p,bool track){
    int count=ceil(p.len/step-1e-10),whole=floor(p.len/step+1e-10);
    P a=p.p;
    for(int i=0;i<count;i++){
        P b=i+1==count?p.q:p.at((i+1)*step/p.len);
        Cell c{a,b,id,seg,p.angle?0:whole-i,i*step,level(min(a.z,b.z)),level(max(a.z,b.z))};
        if(track)board[id].cells.push_back(move(c));else put(move(c));
        a=b;
    }
}
void nearby(Cell &c){
    c.bars.clear();c.blocked=0;
    int ix=bucket(.5*(c.a.x+c.b.x)),iy=bucket(.5*(c.a.y+c.b.y));
    // Each chord departs from its arc by <= step^2/(8R).
    for(int x=ix-1;x<=ix+1;x++)for(int y=iy-1;y<=iy+1;y++)for(int k:bins[x][y]){
        const auto &t=obs[k];
        if(t.id==c.id||t.id==0)continue;
        double d=max(0.,distance(c.a,c.b,t.a,t.b)-step*step/59.-1.e-8);
        if(d>.08)continue;
        if(t.hi-t.lo<1.e-10 && abs(t.lo-round(t.lo))<1.e-9)c.blocked|=1u<<int(round(t.lo));
        if(d>=.05)continue;
        double need=sphere?sqrt(.05*.05-d*d)*20:1.;
        double lo=t.lo-need,hi=t.hi+need;
        c.bars.push_back({lo,hi});
        for(int j=max(0,(int)ceil(lo+1e-10));j<20 && j<hi-1e-10;j++)c.blocked|=1u<<j;
    }
}
struct Ramp{
    int n; double pad,extra;
    vector<Bar> levels;
} ramp[19];
void init(){
    for(int dz=-9;dz<=9;dz++)if(dz){
        auto &r=ramp[dz+9];
        double h=abs(dz)*.05,w=sqrt(h*(60-h));
        r.n=ceil((w+.05)/step);r.pad=.5*(r.n*step-w);
        r.extra=30*acos(1-h/30)-w;
        double prev=0;
        for(int j=1;j<=r.n;j++){
            double s=clamp(j*step-r.pad,0.,w),v=min(s,w-s);
            double z=(15-sqrt(225-v*v))*20;
            if(s>w*.5)z=abs(dz)-z;
            if(dz<0)z=-z;
            r.levels.push_back({min(z,prev),max(z,prev)});prev=z;
        }
    }
}
struct Label{
    int score=100000000,from=-1,n=0;double extra=0;
};
bool solve(int id){
    auto &r=board[id];
    if(r.path.empty()||r.lifts==0)return false;
    auto &v=r.cells;
    int n=v.size();
    for(auto &c:v)nearby(c);
    vector<array<Label,20>> f(n+1);
    int cap=1000*r.lifts;
    f[0][r.src]={0,-1,0,0};
    for(int i=0;i<n;i++){
        auto &c=v[i];
        for(int a=0;a<20;a++){
            auto label=f[i][a];
            if(label.score>=cap)continue;
            if(!(c.blocked>>a&1) && label.score<f[i+1][a].score)
                f[i+1][a]={label.score,a,1,label.extra};
            if(c.run<ramp[10].n || label.score+1000>=cap)continue;
            for(int b=max(0,a-9);b<=min(a+9,19);b++)if(b!=a){
                auto &w=ramp[b-a+9];
                if(w.n>c.run)continue;
                int score=label.score+1000+abs(b-a);
                auto &dest=f[i+w.n][b];
                if(score>=dest.score||score>=cap||label.extra+w.extra>r.extra+1.e-9)continue;
                if((score%1000)>r.travel)continue;
                bool ok=true;
                for(int j=0;ok&&j<w.n;j++){
                    auto z=w.levels[j];
                    if((j==0||j==w.n-1)&&(v[i+j].blocked>>(j?b:a)&1)){ok=false;break;}
                    for(auto t:v[i+j].bars)if(a+z.hi>t.lo+1e-10 && a+z.lo<t.hi-1e-10){ok=false;break;}
                }
                if(ok)dest={score,a,w.n,label.extra+w.extra};
            }
        }
    }
    if(f[n][r.src].score>=cap)return false;
    r.selected.clear();
    int z=r.src;
    r.lifts=f[n][z].score/1000;r.travel=f[n][z].score%1000;r.extra=f[n][z].extra;
    for(int i=n;i>0;){
        auto label=f[i][z];i-=label.n;
        if(label.from==z)v[i].lo=v[i].hi=z;
        else{
            auto &jump=ramp[z-label.from+9];
            r.selected.push_back({i,label.from,z});
            for(int j=0;j<jump.n;j++){
                v[i+j].lo=label.from+jump.levels[j].lo;
                v[i+j].hi=label.from+jump.levels[j].hi;
                // Horizontal pads also need same-plane .08 at either endpoint.
                if(!j||j==jump.n-1){
                    Cell pad=v[i+j];pad.lo=pad.hi=j?z:label.from;
                    put(move(pad));
                }
            }
        }
        z=label.from;
    }
    reverse(r.selected.begin(),r.selected.end());
    r.updated=true;
    return true;
}
int main(int argc,char **argv){
    if(argc!=4)return 1;
    step=stod(argv[1]);sphere=stoi(argv[2]);int rounds=stoi(argv[3]);
    if(step<.05||step>.35)return 2;
    init();
    vector<int> order;
    for(int id=1;id<=N;id++){
        int k,n,m;
        Route &r=board[id];cin>>k>>r.src>>r.lifts>>r.travel>>r.extra>>n>>m;
        if(k!=id)throw runtime_error("order");
        r.path.resize(n);r.original.resize(m);
        for(int i=0;i<n;i++){r.path[i].read();discretize(id,i,r.path[i],true);}
        for(auto &p:r.original){p.read();discretize(id,0,p,false);}
        if(n)order.push_back(id);
    }
    vector<vector<int>> current(N+1);
    for(int i=0;i<int(obs.size());i++)current[obs[i].id].push_back(i);
    for(int pass=0;pass<rounds;pass++){
        stable_sort(order.begin(),order.end(),[](int a,int b){return board[a].lifts>board[b].lifts;});
        int changes=0,gain=0;
        for(int id:order){
            auto &r=board[id];
            int before=r.lifts,first=obs.size();
            if(!solve(id))continue;
            for(int k:current[id])obs[k].id=0;
            current[id].clear();
            for(auto &c:r.cells){c.bars.clear();put(c);}
            for(int k=first;k<int(obs.size());k++)current[id].push_back(k);
            gain+=before-r.lifts;changes++;
        }
        cerr<<"round "<<pass<<" changes "<<changes<<" gain "<<gain<<endl;
        if(!changes)break;
    }
    cout<<setprecision(16);
    for(int id=1;id<=N;id++)if(board[id].updated){
        auto &r=board[id];cout<<id;
        for(auto m:r.selected){
            const auto &c=r.cells[m[0]];
            cout<<" "<<c.seg<<" "<<c.u+ramp[m[2]-m[1]+9].pad<<" "<<m[2];
        }
        cout<<'\n';
    }
}
