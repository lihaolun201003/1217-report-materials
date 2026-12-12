// Keep the original files intact. Reuse the circular primitives and vertical
// profile construction; the occupancy, search and update logic below is new.
#define main old_bands_entry
#include "support/ten_ideas_1024/corridor/bands.cpp"
#undef main
#include <fstream>
#include <random>
#include <string>
#include <chrono>

struct XY{
    vector<Segment> s;
    double len=0;
};
struct Atom {
    P a,b;
    int id;
    float lo,hi;
    int mask;
};
struct Jump{int seg,to; double u;};
struct Plan{
    int key=-1,n=0,travel=0;
    double len=0;
    vector<Jump> js;
};
struct Net{
    int src;
    vector<XY> bank;
    vector<Segment> orig;
    Plan start,now;
    vector<int> keys;
};
struct Range{
    float lo,hi;
    int id,mask;
};
struct Tile{
    P a,b;
    int seg,run;
    double offset;
    int first,last,blocked,pinned;
};
struct D{
    float cost;
    unsigned short from,di;
};
Net nets[N+1];
constexpr int W=324;
vector<Atom> idx[W*W];
vector<Tile> v;
vector<Range> bars;
vector<array<D,20>> dp;
array<unsigned,N+1> mark;
int serial=1;
mt19937 gen;
int K;
double feeZ,feeLen;
double weight(const Plan&p){return p.n+feeZ*p.travel+feeLen*p.len;}
double rnd(){return double(gen())/4294967296.;}
int bin(P a,P b){return (4+int(a.x+b.x))*W+4+int(a.y+b.y);}
void add(int id,P a,P b,double l,double h,int mask){
    int k=bin(a,b);
    idx[k].push_back({a,b,id,float(l),float(h),mask});
    nets[id].keys.push_back(k);
}
void eraseNet(int id){
    Net&r=nets[id];
    for(int k:r.keys){
        auto &q=idx[k];
        int i=int(q.size())-1;
        while(i>=0&&q[i].id!=id)--i;
        if(i<0)throw runtime_error("index mismatch");
        q[i]=q.back();q.pop_back();
    }
    r.keys.clear();
}
template<class F> void each(const Segment&s,F f){
    const int n=int(ceil(s.len/step-1e-9)),whole=int(floor(s.len/step+1.e-10));
    P a=s.p;
    for(int t=0;t<n;t++){
        P b=t==n-1?s.q:s.at((t+1)*step/s.len);
        f(a,b,t,s.angle?0:whole-t);
        a=b;
    }
}
void install(int id,const Plan &plan){
    Net&r=nets[id];r.now=plan;
    if(plan.key<0){
        for(auto &s:r.orig)each(s,[&](P a,P b,int,int){
            double l=level(min(a.z,b.z)),h=level(max(a.z,b.z));
            int mask=(abs(l-h)<1.e-10&&abs(l-round(l))<1.e-8)?1<<int(round(l)):0;
            add(id,a,b,l,h,mask);
        });
        return;
    }
    int height=r.src,jump=0,seg=-1;
    for(auto&s:r.bank[plan.key].s){
        ++seg;int j=0;
        each(s,[&](P a,P b,int k,int){
            if(jump<int(plan.js.size()) && plan.js[jump].seg==seg){
                auto &m=plan.js[jump];auto &w=ramp[9+m.to-height];
                if(j>0||m.u<step*(k+1)){
                    auto y=w.levels[j];int mask=0;
                    if(j==0)mask|=1<<height;
                    if(j==w.n-1)mask|=1<<m.to;
                    add(id,a,b,y.lo+height,y.hi+height,mask);
                    if(++j==w.n){height=m.to;++jump;j=0;}
                    return;
                }
            }
            add(id,a,b,height,height,1<<height);
        });
    }
    if(height!=r.src||jump!=int(plan.js.size()))throw runtime_error("broken solution");
}
void tile(int id,int seg,P a,P b,int k,int run){
    int key=bin(a,b),first=bars.size(),mask=0,pin=0;
    double mx=a.x+b.x,my=a.y+b.y;
    double lim=step*step/59.+1.e-7;
    for(int dx=-W;dx<=W;dx+=W)for(int dy=-1;dy<=1;dy++){
        for(const auto&t:idx[key+dx+dy]){
            if(t.id==id)continue;
            if(abs(mx-t.a.x-t.b.x)>2*step+.165||abs(my-t.a.y-t.b.y)>2*step+.165)continue;
            if(max(min(a.x,b.x),min(t.a.x,t.b.x))>min(max(a.x,b.x),max(t.a.x,t.b.x))+.08+lim)continue;
            if(max(min(a.y,b.y),min(t.a.y,t.b.y))>min(max(a.y,b.y),max(t.a.y,t.b.y))+.08+lim)continue;
            double d=distance(a,b,t.a,t.b)-lim;
            if(d>=.08)continue;
            int blocked=t.mask;
            double lo=100,hi=-100;
            if(d<.05){
                double dz=(d<=0.?1.:sqrt(1.-400*d*d));
                lo=t.lo-dz;hi=t.hi+dz;
                for(int i=max(0,int(floor(lo+1.e-8))+1);i<20&&i<hi-1.e-8;i++)blocked|=1<<i;
            }else if(!blocked)continue;
            mask|=blocked;
#ifdef PIN_DIRECT
            if(!nets[t.id].now.n)pin|=blocked;
#endif
            bars.push_back({float(lo),float(hi),t.id,blocked});
        }
    }
    v.push_back({a,b,seg,run,k*step,first,int(bars.size()),mask,pin});
}
void capture(vector<int>&ids,int id){
    if(mark[id]!=unsigned(serial)){
        mark[id]=serial;ids.push_back(id);
    }
}
inline bool clash(const Tile &c,const Ramp &w,int j,int a,int b,vector<int>*hit=nullptr,bool *fixed=nullptr){
    if(c.first==c.last)return false;
    float lo=a+w.levels[j].lo,hi=a+w.levels[j].hi;
    int pad=j==0?1<<a:(j==w.n-1?1<<b:0);
    bool bad=false;
    for(int i=c.first;i<c.last;i++){
        auto &t=bars[i];
        if((t.mask&pad)||(hi>t.lo&&lo<t.hi)){
            if(!hit){
#ifdef PIN_DIRECT
                if(fixed){
                    if(!nets[t.id].now.n){*fixed=true;return true;}
                    bad=true;continue;
                }
#endif
                return true;
            }
            bad=true;capture(*hit,t.id);
        }
    }
    return bad;
}
inline int need(int delta){return (abs(delta)+8)/9;}
bool propose(int id,int key,Plan&out,vector<int>&hit,float price,double budget,double zcost=-1.){
    Net&r=nets[id];auto&xy=r.bank[key];
    if(xy.s.empty())return false;
    if(zcost<0)zcost=feeZ;
    float cap=budget-feeLen*xy.len;
    if(cap<=0)return false;
    int src=r.src;
    v.clear();bars.clear();
    int seg=0;
    for(auto&s:xy.s){
        each(s,[&](P a,P b,int k,int run){tile(id,seg,a,b,k,run);});seg++;
    }
    int n=v.size();dp.resize(n+1);
    for(auto &row:dp)for(auto &q:row)q.cost=cap;
    dp[0][src]={0,0,0};
    float cost[10];
    for(int k=0;k<=9;k++)cost[k]=1.+zcost*k;
    for(int i=0;i<n;i++){
        const auto &c=v[i];
        for(int a=0;a<20;a++){
            auto f=dp[i][a];
            if(f.cost>=cap)continue;
            float stay=f.cost;
            if(c.blocked&(1<<a))stay=price&&!(c.pinned&(1<<a))?stay+price:cap;
            if(stay<dp[i+1][a].cost)dp[i+1][a]={stay,(unsigned short)a,1};
            if(c.run<ramp[10].n||f.cost+1>=cap)continue;
            int lo=max(0,a-9),hi=min(19,a+9);
            if(f.cost+2>=cap){if(abs(src-a)>9)continue;lo=hi=src;}
            for(int b=lo;b<=hi;b++){
                if(b==a)continue;
                float next=f.cost+cost[abs(b-a)];
                if(next+need(b-src)>=cap)continue;
                auto &w=ramp[9+b-a];if(w.n>c.run)continue;
                auto &q=dp[i+w.n][b];
                if(next>=q.cost)continue;
                bool ok=true;
                for(int j=0;j<w.n;j++){
                    bool fixed=false;
                    if(clash(v[i+j],w,j,a,b,nullptr,price?&fixed:nullptr)){
                        if(price==0||fixed||(next+=price)>=q.cost){ok=false;break;}
                    }
                }
                if(ok&&next<q.cost)q={next,(unsigned short)a,(unsigned short)w.n};
            }
        }
    }
    if(dp[n][src].cost>=cap)return false;
    hit.clear();++serial;
    out=Plan();out.key=key;out.len=xy.len;
    int z=src;
    for(int i=n;i>0;){
        auto f=dp[i][z];
        i-=f.di;
        const auto &c=v[i];
        if(z==f.from){
            if(price&&(c.blocked&(1<<z)))for(int j=c.first;j<c.last;j++)
                if(bars[j].mask&(1<<z))capture(hit,bars[j].id);
        }else{
            auto&w=ramp[9+z-f.from];
            out.js.push_back({c.seg,z,c.offset+w.pad});
            out.n++;out.travel+=abs(z-f.from);out.len+=w.extra;
            if(price)for(int j=0;j<w.n;j++)clash(v[i+j],w,j,f.from,z,&hit);
        }
        z=f.from;
    }
    reverse(out.js.begin(),out.js.end());
    return true;
}
void readfile(){
    int n;cin>>n>>K;
    if(n!=N||K<2)throw runtime_error("bad header");
    for(int id=1;id<=N;id++){
        int i,m;
        Net&r=nets[id];cin>>i>>r.src>>r.start.n>>r.start.travel>>r.start.len>>m;
        if(i!=id)throw runtime_error("netlist");
        r.orig.resize(m);
        for(auto &p:r.orig)p.read();
        r.bank.resize(K);
        for(auto&xy:r.bank){
            int sz;cin>>sz;xy.s.resize(sz);
            for(auto&p:xy.s){p.read();xy.len+=p.len;}
        }
        install(id,r.start);
    }
}
int mainKey(int j){return max(0,nets[j].now.key);}
int choose(int j,int iteration){
    if(iteration==0)return 0;
    if(iteration<=16)return iteration<K?iteration:0;
    if(rnd()<.22)return mainKey(j);
    if(rnd()<.20)return 1+int(gen()%min(16,K-1));
    return 1+int(gen()%(K-1));
}
bool attempt(int id,int it,int width,double temp){
    Net&r=nets[id];Plan old=r.now;
    if(old.n==0)return false;
    if(old.n==2&&it>0&&rnd()<.85)return false;
    int key=choose(id,it);
    auto &xy=r.bank[key];
    if(xy.s.empty()||xy.len>r.start.len+8.)return false;
    float price=width>0&&it>0&&rnd()<.56?(.025+.22*rnd()):0.;
    double offset=temp*min(3.,-log(max(1.e-10,rnd())));
    double budget=weight(old)+offset;
    Plan candidate;vector<int>hit;
    if(!propose(id,key,candidate,hit,price,budget+.000005))return false;
    if(int(hit.size())>width)return false;
    double gain=weight(old)-weight(candidate);
    if(hit.empty()){
        if(gain+offset<0)return false;
        eraseNet(id);install(id,candidate);return true;
    }
    eraseNet(id);install(id,candidate);
    shuffle(hit.begin(),hit.end(),gen);
    vector<Plan> original;
    for(int j:hit){original.push_back(nets[j].now);eraseNet(j);}
    int done=0;
    for(int j:hit){
        Plan t;vector<int>dummy;
        double cap=weight(nets[j].now)+gain+offset+.001;
        int first=mainKey(j);
        bool ok=propose(j,first,t,dummy,0,cap);
        for(int iter=0;iter<2&&!ok;iter++){
            int k=iter?1+gen()%(K-1):1+gen()%min(16,K-1);
            if(nets[j].bank[k].len>nets[j].start.len+8.)continue;
            ok=propose(j,k,t,dummy,0,cap);
        }
        if(!ok)break;
        gain+=weight(nets[j].now)-weight(t);install(j,t);done++;
    }
    if(done==int(hit.size())&&gain+offset>=0)return true;
    for(int i=0;i<done;i++)eraseNet(hit[i]);
    eraseNet(id);
    install(id,old);
    for(int i=0;i<int(hit.size());i++)install(hit[i],original[i]);
    return false;
}
void save(string file){
    ofstream out(file);out<<setprecision(16);
    for(int i=1;i<=N;i++){
        auto &p=nets[i].now;if(p.key<0)continue;
        out<<i<<" "<<p.key;
        for(auto &j:p.js)out<<" "<<j.seg<<" "<<j.u<<" "<<j.to;
        out<<"\n";
    }
    if(!out)throw runtime_error("write failed");
}
#ifndef SEARCH_LIBRARY
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=9){cerr<<"search folder seed step rounds width travel_weight length_weight temperature\n";return 1;}
    string path=argv[1];
    gen.seed(atoi(argv[2]));step=atof(argv[3]);int rounds=atoi(argv[4]),width=atoi(argv[5]);
    feeZ=atof(argv[6]);feeLen=atof(argv[7]);double temp=atof(argv[8]);
    if(step<.05||step>.35)throw runtime_error("step");
    init();readfile();
    vector<int> order(N);iota(order.begin(),order.end(),1);
    int best=100000;double record=1e12;
    for(int it=-1;it<rounds;it++){
        int count=0;
        if(it>=0){
            shuffle(order.begin(),order.end(),gen);
            for(int j:order)count+=attempt(j,it,width,temp*max(0.,1.-it/(.9*rounds)));
        }
        int lifts=0,dz=0,m=0,direct=0;double len=0.;
        for(int i:order){
            auto &p=nets[i].now;lifts+=p.n;dz+=p.travel;m=max(m,p.n);len+=p.len;direct+=p.n==0;
        }
        double score=feeZ*dz+feeLen*len;
        cout<<it<<" changes "<<count<<" lifts "<<lifts<<" worst "<<m<<" direct "<<direct<<" dz "<<dz*.05<<" mm "<<setprecision(10)<<len<<endl;
        if(lifts<best||(lifts==best&&score<record-1.e-8)){
            save(path+"/moves.txt");best=lifts;record=score;
        }
        if(it==15||it==39||it==79||it==119)save(path+"/iter"+to_string(it)+".txt");
    }
}
#endif
