#define SPECIAL_MOVE targeted
#include "chain.cpp"
// Cost of collisions with individual nets. Direct connections are protected.
double priceNet[N+1];
int leftEdge[N+1],rightEdge[N+1];
bool initialized=false;
void initEdges(){
    auto boundary=[](P p){
        if(p.y<1.e-5)return p.x;
        if(p.x>149.99999)return 150+p.y;
        if(p.y>149.99999)return 450-p.x;
        return 600-p.y;
    };
    for(int i=1;i<=N;i++){
        auto &r=nets[i];
        int a=lround(1000*boundary(r.orig.front().p));
        int b=lround(1000*boundary(r.orig.back().q));
        leftEdge[i]=min(a,b);rightEdge[i]=max(a,b);priceNet[i]=1.;
    }
    initialized=true;
}
bool eligible(int id){
    auto between=[&](int a){return leftEdge[id]<a&&a<rightEdge[id];};
    for(int k=1;k<=N;k++)if(nets[k].src==nets[id].src&&nets[k].now.n==0&&
       between(leftEdge[k])!=between(rightEdge[k]))return false;
    return true;
}
double contactPrice(int j){
    return nets[j].now.n==0?1.e4:priceNet[j];
}
double flatcost(const Tile &c,int h){
    if(!(c.blocked&(1<<h)))return 0;
    double res=0;
    for(int j=c.first;j<c.last;j++)
        if(bars[j].mask&(1<<h))res=max(res,contactPrice(bars[j].id));
    return res;
}
double arcCost(const Tile&c,const Ramp&w,int j,int a,int b){
    if(c.first==c.last)return 0.;
    float lo=a+w.levels[j].lo,hi=a+w.levels[j].hi;
    int pad=j==0?1<<a:(j==w.n-1?1<<b:0);
    double val=0.;
    for(int i=c.first;i<c.last;i++){
        auto &t=bars[i];
        if((t.mask&pad)||(hi>t.lo&&lo<t.hi))val=max(val,contactPrice(t.id));
    }
    return val;
}
// Split at end of entry and start of exit: prefix, middle, suffix.
// No crossing-free one-ramp solutions exist for equal-height ports.
bool pairPlan(int id,int key,Plan&out,vector<int>&hit,bool direct){
    auto &r=nets[id];auto &xy=r.bank[key];int a=r.src;
    if(xy.s.empty()||xy.len>r.start.len+10.)return false;
    v.clear();bars.clear();int seg=0;
    for(auto&s:xy.s){
        each(s,[&](P p,P q,int k,int run){tile(id,seg,p,q,k,run);});seg++;
    }
    int n=int(v.size());double cap=5.+13.*rnd();
    vector<double> prefix(n+1);
    for(int i=0;i<n;i++)prefix[i+1]=prefix[i]+flatcost(v[i],a);
    int best=-1,begin=0,end=n;
    if(direct&&prefix[n]<2*cap)best=a;
    else if(r.now.n<=2)return false;
    else{
        double tilt=.09*rnd();
        for(int b=max(0,a-9);b<=min(19,a+9);b++)if(a!=b){
            auto &up=ramp[9+b-a],&down=ramp[9+a-b];
            int w=up.n;
            double opt=1.e12,fee=tilt*abs(a-b)+.19*rnd();
            int start=-1;
            for(int i=w;i<=n-w;i++){
                int e=i-w;
                if(v[e].run>=w&&prefix[e]+fee<min(cap,opt)){
                    double t=prefix[e]+fee;
                    for(int j=0;j<w&&t<min(cap,opt);j++)t+=arcCost(v[e+j],up,j,a,b);
                    if(t<opt){opt=t;start=e;}
                }
                if(opt<cap&&v[i].run>=w){
                    double t=opt+(prefix[n]-prefix[i+w]);
                    if(t<cap){
                        for(int j=0;j<w&&t<cap;j++)t+=arcCost(v[i+j],down,j,b,a);
                        if(t<cap){cap=t;best=b;begin=start;end=i;}
                    }
                }
                if(opt<cap)opt+=flatcost(v[i],b);
                if(opt>=cap&&prefix[e]+fee>=cap)break;
            }
        }
    }
    if(best<0)return false;
    hit.clear();++serial;
    out=Plan();out.key=key;out.len=xy.len;
    auto flat=[&](int i,int j,int h){
        for(;i<j;i++)if(v[i].blocked&(1<<h))
            for(int k=v[i].first;k<v[i].last;k++)if(bars[k].mask&(1<<h))capture(hit,bars[k].id);
    };
    auto jump=[&](int i,int from,int to){
        auto &w=ramp[9+to-from];
        for(int j=0;j<w.n;j++)clash(v[i+j],w,j,from,to,&hit);
        out.js.push_back({v[i].seg,to,v[i].offset+w.pad});
        out.n++;out.travel+=abs(to-from);out.len+=w.extra;
        return i+w.n;
    };
    if(best==a)flat(0,n,a);
    else{
        flat(0,begin,a);
        int mid=jump(begin,a,best);flat(mid,end,best);
        int last=jump(end,best,a);flat(last,n,a);
    }
    return int(hit.size())<=maxWidth;
}
bool targeted(int id,int it){
    if(!initialized)initEdges();
    auto &r=nets[id];
    if(!r.now.n)return false;
    if(rnd()<.18)return moveOne(id,it);
    bool direct=eligible(id);
    if(r.now.n==2&&(!direct||rnd()<.5))return false;
    Plan test;vector<int> hit;
    int key=it<=16?it:(rnd()<.42?pickOption(id,1):1+gen()%(K-1));
    if(!pairPlan(id,key,test,hit,direct))return false;
    auto contacts=hit;double slack=heat*min(3.,-log(max(1.e-9,rnd())));
    bool ok=settle(id,test,hit,slack);
    for(int j:contacts)priceNet[j]=ok?1.:.7+2.4*rnd();
    return ok;
}
