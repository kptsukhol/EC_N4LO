#pragma once
#include "../reduce/pencil.h"

namespace cf4::cut {
// Lower cuts use the same padded 14-slot encoding as the four-loop code.
template<int Slots,int Operators>
struct LowerCut {
    int d,epsilon,mask;
    array<int,Slots> shifts;
    vector<U> masters;
    array<Op,Operators> op;
    int slope(int j) const {return shifts[j];}
    bool fixed(int j) const {return j<Slots && !slope(j) && (mask>>j&1);}
    pair<int,int> grade(U u) const {
        int h=0,s=0;
        for(int j=0;j<Slots;j++) {
            int t=power(u,j)-fixed(j);
            h+=max(t,0);
            s+=max(-t,0);
        }
        return {h,s};
    }
    template<class Put> void equation(U u,int gen,Put put) const {
        auto& e=op[gen];
        put(u,I(e.div)*d);
        for(auto [i,j,c]:e.terms){
            if(i!=j && fixed(j) && power(u,j)==1)continue;
            int a=power(u,i);
            if(a||slope(i))put(u+unit(i)-unit(j),(a+I(epsilon)*slope(i))*c);
        }
    }
    vector<U> learn(const vector<Index>& inputs) const {
        if(inputs.empty())return {};
        NM=masters.size();
        Columns pool;
        auto& seeds=pool.vars;
        Index origin{};
        for(int i=0;i<Slots;i++)origin[i]=fixed(i);
        for(int i=-1;i<Slots;i++)if(i<0||fixed(i)||slope(i)) {
            U u=code(origin)+(i<0?0:unit(i));
            pool.insert(u);
            for(int j=0;j<Slots;j++)if(!fixed(j))pool.insert(u-unit(j));
        }
        for(auto& n:inputs)pool.insert(code(n));
        for(int run=0;run<8;run++) {
            Columns id;
            auto& v=id.vars;
            for(U m:masters)id.insert(m);
            for(U u:seeds) {
                if constexpr(Slots==5)for(int i=0;i<Slots;i++)
                    if(abs(power(u,i))>=15)throw overflow_error("2-loop seed range");
                id.insert(u);
                for(int i=0;i<Slots;i++)if(power(u,i)||slope(i))
                    for(int j=0;j<=Slots;j++)if(j!=i&&(!fixed(j)||power(u,j)>1))
                        id.insert(u+unit(i)-unit(j==Slots?14:j));
            }
            for(size_t j=NM;j<v.size();j++) {
                auto [h,s]=grade(v[j]);
                v[j]|=U(64*(h+s)+h)<<72;
            }
            sort(v.begin()+NM,v.end());
            for(size_t j=NM;j<v.size();j++)v[j]&=(U(1)<<72)-1;
            id.reindex();
            vector<pair<int,int>> rows;
            for(int k=0;k<int(seeds.size())*Operators;k++){
                int hi=0,count=0;
                equation(seeds[k/Operators],k%Operators,[&](U q,I c){
                    if(c){hi=max(hi,id.at(q));++count;}
                });
                assert(hi<16777216 && count<128);
                if(count)rows.emplace_back(128*hi+count,k);
            }
            sort(rows.begin(),rows.end());
            fprintf(stderr,"  %d targets %zu seeds %zu vars %zu masters %d cpu %.2f\n",mask,inputs.size(),seeds.size(),v.size(),NM,double(clock())/CLOCKS_PER_SEC);
            Solver sys(v.size());
            for(auto [_,k]:rows) {
                // The restored library images may be redundant on a cut.
                // Select rows only modulo their span. Pencil re-inserts every
                // master coefficient and preserves all pinches on replay.
                equation(seeds[k/Operators],k%Operators,[&](U q,I c){
                    int j=id.at(q);
                    if(j>=NM)sys.row.put(j,c);
                });
                sys.push(k);
            }
            sys.compact(v.size());
            int leak=0,old=seeds.size();
            auto expand=[&](U u) {
                if constexpr(Slots==5)for(int i=0;i<Slots;i++)
                    if(abs(power(u,i))>=14)throw overflow_error("2-loop neighbour range");
                pool.insert(u);
                for(int i=0;i<Slots;i++){
                    if(run){
                        if(fixed(i)||slope(i))pool.insert(u+unit(i));
                        if(!fixed(i))pool.insert(u-unit(i));
                    }
                    int z=power(u,i)-fixed(i);
                    if(!z)continue;
                    U a=u+(z<0?unit(i):-unit(i));
                    pool.insert(a);
                    for(int j=0;j<Slots;j++) {
                        if(fixed(j)||slope(j))pool.insert(a+unit(j));
                        if(!fixed(j))pool.insert(a-unit(j));
                    }
                }
            };
            vector<char> need(sys.nodes.size());
            for(auto& n:inputs){
                int j=id.at(code(n));
                if(j<NM)continue;
                if(sys.status[j]==2)need.at(sys.version[j])=1;
                else {
                    ++leak;
                    expand(v[j]);
                    for(auto [k,_]:sys.piv[j])if(k>=NM)expand(v[k]);
                }
            }
            fprintf(stderr,"  rank %d links %zu leak %d add %d cpu %.2f\n",sys.rank,sys.links.size(),leak,int(seeds.size())-old,double(clock())/CLOCKS_PER_SEC);
            if(leak){
                // On the first pass the lowering neighbors can already
                // be present. Try the enlarged seed layer before failing.
                if(run && old==int(seeds.size()))throw runtime_error("stalled lower cut");
                continue;
            }
            vector<U> selected;
            // Include the shortening events that changed a later row's fill.
            vector<int> slots(need.size(),-1);
            for(int j=NM;j<int(v.size());j++)if(sys.version[j]>=0)slots[sys.version[j]]=j;
            int end=sys.links.size();
            for(int j=int(sys.nodes.size())-1;j>=0;j--) {
                auto [first,prev,mul]=sys.nodes[j];
                if(prev>=0)slots[prev]=slots[j];
                if(need[j]) {
                    if(prev>=0){
                        need[prev]=1;
                        selected.push_back(v.at(slots[j])+(U(255)<<72));
                    }
                    else {
                        int k=-prev-1;
                        selected.push_back(seeds[k/Operators]+(U(k%Operators)<<72));
                    }
                    for(int k=first;k<end;++k)need[sys.links[k].first]=1;
                }
                end=first;
            }
            reverse(selected.begin(),selected.end());
            return selected;
        }
        throw runtime_error("unresolved lower cut");
    }
};
using Three=LowerCut<9,12>;
using Two=LowerCut<5,6>;
}
