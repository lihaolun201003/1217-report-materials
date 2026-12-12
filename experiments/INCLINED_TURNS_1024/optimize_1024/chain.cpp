// Bounded displacement chains with deferred solution of obstructing routes.
// Every tentative chain is transactional, including the proximity index.
#define SEARCH_LIBRARY
#include "search.cpp"
int maxWidth,tries;
double heat;
int pickOption(int j, int favor){
    double x=rnd();
    if(x<.30)return mainKey(j);
    if(x<.49)return 1+int(gen()%16);
    if(x<.61)return 0;
    return 17+gen()%(K-17);
}
struct State{
    vector<int> pending,fixed;
    vector<Plan> old;
    array<unsigned char,1025> flag{};
    double gain=0;
    void eject(int j){
        if(flag[j])throw runtime_error("double eject");
        flag[j]=1;pending.push_back(j);eraseNet(j);
    }
    void bind(int id,Plan &newplan){
        auto&r=nets[id];flag[id]=2;
        old.push_back(r.now);gain+=weight(r.now)-weight(newplan);
        fixed.push_back(id);install(id,newplan);
    }
    void rollback(){
        for(int j:fixed)eraseNet(j);
        for(int i=0;i<int(fixed.size());i++)install(fixed[i],old[i]);
        for(int j:pending){Plan p=nets[j].now;install(j,p);}
    }
};
bool settle(int focus,Plan &prop,vector<int>&hit,double slack){
    Plan old=nets[focus].now;
    if(hit.empty()){
        if(weight(old)+slack<weight(prop))return false;
        eraseNet(focus);install(focus,prop);return true;
    }
    for(int j:hit)if(nets[j].now.key==K)return false;
    State s;eraseNet(focus);s.bind(focus,prop);
    shuffle(hit.begin(),hit.end(),gen);
    for(int j:hit)s.eject(j);
    while(!s.pending.empty()){
        int id=s.pending.back();
        auto &r=nets[id];
        bool ok=false;
        double allow=weight(r.now)+s.gain+slack;
        int can=maxWidth+1-int(s.pending.size()+s.fixed.size());
        for(int k=0;k<=tries;k++){
            bool soft=k>=tries-1;
            if(soft&&can<=0)break;
            int next=k==0||k==tries-1?mainKey(id):pickOption(id,0);
            if(k>0&&!soft&&next==mainKey(id))next=1+gen()%min(16,K-1);
            if(r.bank[next].s.empty()||r.bank[next].len>r.start.len+8.)continue;
            float p=soft?.04+.12*rnd():0;
            double local=allow+.0001;
            if(k==0&&rnd()<.53)local=min(local,weight(r.now)+.32);
            if(!propose(id,next,prop,hit,p,local))continue;
            if(soft&&(int(hit.size())>can || any_of(hit.begin(),hit.end(),[&](int j){return s.flag[j]||nets[j].now.key==K;})))continue;
            s.pending.pop_back();s.bind(id,prop);
            for(int j:hit)s.eject(j);
            ok=true;break;
        }
        if(!ok){s.rollback();return false;}
    }
    if(s.gain+slack<-1e-8){s.rollback();return false;}
    return true;
}
bool moveOne(int focus,int it){
    Plan old=nets[focus].now;
    if(old.n==0)return false;
    int key=it<17?it:pickOption(focus,1);
    if(old.n==2&&it>0&&rnd()<.87)return false;
    if(nets[focus].bank[key].len>nets[focus].start.len+8.)return false;
    bool trade=old.n>2&&rnd()<.7;
    double slack=heat*min(-log(max(1.e-9,rnd())),3.);
    float price=trade?.012+.12*rnd():0;
    vector<int>hit;Plan prop;
    double budget=weight(old)+slack+.00001;
    if(!propose(focus,key,prop,hit,price,budget)||int(hit.size())>maxWidth)return false;
    return settle(focus,prop,hit,slack);
}
#ifndef SPECIAL_MOVE
#define SPECIAL_MOVE moveOne
#else
bool SPECIAL_MOVE(int,int);
#endif
#ifndef CHAIN_LIBRARY
int main(int argc,char **argv){
    if(argc!=10)return 1;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string path=argv[1];
    gen.seed(atoi(argv[2]));step=atof(argv[3]);int rounds=atoi(argv[4]);maxWidth=atoi(argv[5]);
    feeZ=atof(argv[6]);feeLen=atof(argv[7]);double temp=atof(argv[8]);tries=atoi(argv[9]);
    if(step<.05||step>.35)throw runtime_error("step");
    init();readfile();if(K<=17)throw runtime_error("bank");
    int best=100000;double record=1.e12;
    vector<int> order(N);iota(order.begin(),order.end(),1);
    for(int pass=-1;pass<rounds;pass++){
        int count=0;
        if(pass>=0){
            heat=temp*max(0.,1.-pass/(.94*rounds));
            shuffle(order.begin(),order.end(),gen);
            for(int j:order)count+=SPECIAL_MOVE(j,pass);
        }
        int lifts=0,dz=0,m=0,direct=0;double len=0.;
        for(int i:order){
            auto &p=nets[i].now;lifts+=p.n;dz+=p.travel;m=max(m,p.n);len+=p.len;direct+=p.n==0;
        }
        double score=feeZ*dz+feeLen*len;
        cout<<pass<<" changes "<<count<<" lifts "<<lifts<<" worst "<<m<<" direct "<<direct<<" dz "<<dz*.05<<" mm "<<setprecision(10)<<len<<endl;
        if(lifts<best||(lifts==best&&score<record-1.e-8)){
            save(path+"/moves.txt");best=lifts;record=score;
        }
        if(pass==39||pass==79||pass==119||pass==199)save(path+"/iter"+to_string(pass)+".txt");
    }
}
#endif
