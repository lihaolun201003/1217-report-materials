#define PIN_DIRECT
#define SPECIAL_MOVE pivot
#include "chain.cpp"
// Foreground changes are mostly targeted for exactly two lifts.
// Protect existing plane routes even during the tentative pricing step.
bool pivot(int id,int pass){
    auto &r=nets[id];auto &p=r.now;
    if(p.n==0)return false;
    if(p.n==2&&rnd()<.90)return false;
    bool focus=p.n>=3&&rnd()<.8;
    int key=pass<17?pass:pickOption(id,1);
    if(pass>=17&&K>225&&rnd()<.32)key=225+gen()%(K-225);
    auto &xy=r.bank[key];
    if(xy.s.empty()||xy.len>r.start.len+10.)return false;
    double slack=heat*min(3.,-log(max(1.e-9,rnd())));
    float price=focus?.012+.10*rnd():(rnd()<.80?0.:.2*rnd()+.05);
    double budget=weight(p)+slack+.00001;
    if(focus)budget=min(budget,feeLen*xy.len+2.998);
    Plan prop;vector<int> hit;
    if(!propose(id,key,prop,hit,price,budget,focus?feeZ*rnd():feeZ)||int(hit.size())>maxWidth)return false;
    return settle(id,prop,hit,slack);
}
