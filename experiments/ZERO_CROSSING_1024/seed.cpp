#define CHAIN_LIBRARY
#include "duo.cpp"
bool locked[N+1];
int removed[N+1];
void checkpoint(string path){
    ofstream out(path);out<<setprecision(16);
    for(int id=1;id<=N;id++){
        if(nets[id].keys.empty())throw runtime_error("incomplete");
        auto &p=nets[id].now;if(p.key<0)continue;
        out<<id<<" "<<(p.key==K?-2:p.key);
        for(auto &j:p.js)out<<" "<<j.seg<<" "<<j.u<<" "<<j.to;
        out<<"\n";
    }
    if(!out)throw runtime_error("write");
}
int main(int argc,char**argv){
    if(argc!=10)return 1;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string path=argv[1];
    gen.seed(atoi(argv[2]));step=atof(argv[3]);int rounds=atoi(argv[4]),attempts=atoi(argv[5]);
    feeZ=atof(argv[6]);feeLen=atof(argv[7]);double temp=atof(argv[8]);int mode=atoi(argv[9]);
    init();readfile();
    for(int i=1;i<=N;i++)eraseNet(i);
    ifstream f("work/locks.in");int m;f>>m;
    if(!f||m!=215)throw runtime_error("locks");
    for(int t=0;t<m;t++){
        int id,n;f>>id>>n;Net &r=nets[id];
        XY xy;xy.s.resize(n);
        for(auto &s:xy.s){
            f>>s.p.x>>s.p.y>>s.p.z>>s.q.x>>s.q.y>>s.q.z>>s.c.x>>s.c.y>>s.c.z>>s.angle;
            P d=s.angle?s.p-s.c:s.p-s.q;s.len=sqrt(d.sq())*(s.angle?s.angle:1.);
            xy.len+=s.len;
        }
        if(!f)throw runtime_error("truncated");
        if(mode==1 && n!=5)continue;
        if(mode==2 && (n!=5||id==609||id>=769))continue;
        if(mode==3 && (n!=5||id==609||id<769))continue;
        if(mode==4 && (n!=5||id==609))continue;
        r.bank.push_back(xy);Plan p;p.key=K;p.len=xy.len;install(id,p);locked[id]=true;
    }
    vector<int> missing,order;
    for(int id=1;id<=N;id++)if(!locked[id])missing.push_back(id);
    order=missing;
    int record=N;
    for(int pass=0;pass<attempts&&!missing.empty();pass++){
        shuffle(missing.begin(),missing.end(),gen);
        vector<int> next;
        int ejections=0,fail=0;
        for(int id:missing){
            if(!nets[id].keys.empty())throw runtime_error("duplicate");
            Net &r=nets[id];Plan p;vector<int> hit;
            bool done=false;
            int ntries=pass?18:7;
            for(int t=0;t<ntries;t++){
                int key=(t==0&&pass<3)?0:(t==1||t==4?1+gen()%16:17+gen()%(K-17));
                if(r.bank[key].s.empty())continue;
                double lim=(t<3?2.95:(t<5?4.5:7.5));
                if(propose(id,key,p,hit,0,lim+feeLen*r.bank[key].len)){
                    install(id,p);done=true;break;
                }
            }
            if(done)continue;
            Plan best;vector<int> kick;double val=1.e8;
            for(int t=0;t<(pass?24:5);t++){
                int key=t==0?0:1+gen()%(K-1);
                if(!propose(id,key,p,hit,.35+1.2*rnd(),13.+feeLen*r.bank[key].len))continue;
                double score=.14*p.n+.004*p.travel+.5*rnd();
                for(int j:hit)score+=locked[j]?1.e9:(1.+removed[j]*.8);
                if(score<val){best=p;kick=hit;val=score;}
                if(val<2.)break;
            }
            if(val>=1.e8){next.push_back(id);fail++;continue;}
            for(int j:kick){eraseNet(j);next.push_back(j);++ejections;++removed[j];}
            install(id,best);
        }
        missing=next;
        int cost=0,direct=0;
        for(int i=1;i<=N;i++)if(!nets[i].keys.empty()){cost+=nets[i].now.n;direct+=nets[i].now.n==0;}
        cout<<"init "<<pass<<" partial "<<cost<<" direct "<<direct<<" missing "<<missing.size()<<" ejected "<<ejections<<" failed "<<fail<<endl;
        if(int(missing.size())<record){
            record=missing.size();
            ofstream log(path+"/missing.txt");
            for(int i:missing)log<<i<<" ";
        }
    }
    if(!missing.empty())return 2;
    maxWidth=6;tries=3;
    int best=100000;double record2=1.e12;
    for(int pass=-1;pass<rounds;pass++){
        int count=0;
        if(pass>=0){
            heat=temp*max(0.,1.-pass/(.94*rounds));
            shuffle(order.begin(),order.end(),gen);
            for(int j:order)count+=moveOne(j,pass);
        }
        int lifts=0,dz=0,m=0,direct=0;double len=0;
        for(int i=1;i<=N;i++){
            auto&p=nets[i].now;lifts+=p.n;dz+=p.travel;m=max(m,p.n);len+=p.len;direct+=p.n==0;
        }
        double score=feeZ*dz+feeLen*len;
        cout<<pass<<" changes "<<count<<" lifts "<<lifts<<" worst "<<m<<" direct "<<direct<<" dz "<<dz*.05<<" mm "<<setprecision(10)<<len<<endl;
        if(lifts<best||(lifts==best&&score<record2-1.e-8)){
            checkpoint(path+"/moves.txt");best=lifts;record2=score;
        }
        if(pass==-1||pass==39||pass==119)checkpoint(path+"/iter"+to_string(pass)+".txt");
    }
}
