#pragma once
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <unistd.h>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include "native.h"

namespace cf4::cut {
using namespace std;
using I=long long;
using U=unsigned __int128;
inline int P,NM;
inline unsigned long long reciprocal;
inline int mod(I x) {
    I q=(__int128(x)*reciprocal)>>64;
    I r=x-q*P;
    return int(r<0?r+P:r>=P?r-P:r);
}
inline int inv(int a) {
    assert(a);
    int r=1;
    for(int h=P-2;h;h>>=1) {if(h&1)r=mod(I(a)*r);a=mod(I(a)*a);}
    return r;
}
#include "../nonplanar/trace.h"
#ifdef CF4_FIVE
constexpr int nslots=20, nops=30, tag_bit=104;
#else
constexpr int nslots=14, nops=20, tag_bit=72;
#endif
#include "selection.h"
constexpr U unit(int i) {return i==nslots?0:U(1)<<(5*i);}
constexpr int power(U code,int i) {return int(code>>(5*i)&31)-16;}
inline U code(const Index& n) {
    U u=0;
    for(int j=0;j<nslots;j++) {
        assert(n[j]>=-14 && n[j]<=14);
        u+=unit(j)*(n[j]+16);
    }
    return u;
}
inline Index index(U u) {
    Index n{};
    for(int i=0;i<nslots;i++) n[i]=power(u,i);
    return n;
}
struct Hash {
    size_t operator()(U x) const {
        uint64_t h=(uint64_t(x)+uint64_t(x>>64)*0x517cc1b727220a95ULL)*0x9e3779b97f4a7c15ULL;
        return (h^(h>>27))*0x94d049bb133111ebULL;
    }
};
// Linear probing with one 32-bit reference per bucket. Keys live in vars.
struct Columns {
    vector<U> vars;
    vector<int> ids;
    void insert(U u) {
        if(2*vars.size()>=ids.size()) {
            ids.assign(max(size_t(4096),ids.size()*2),-1);
            for(int j=0;j<int(vars.size());j++)ids[slot(vars[j])]=j;
        }
        int& t=ids[slot(u)];
        if(t<0) {t=vars.size();vars.push_back(u);}
    }
    size_t slot(U u) const {
        size_t h=Hash{}(u)&(ids.size()-1);
        while(ids[h]!=-1&&vars[ids[h]]!=u) h=(h+1)&(ids.size()-1);
        return h;
    }
    int at(U u) const {
        int j=ids[slot(u)];assert(j>=0);return j;
    }
    void reindex() {
        fill(ids.begin(),ids.end(),-1);
        for(int j=0;j<int(vars.size());j++)ids[slot(vars[j])]=j;
    }
};
struct Op {
    int div;
    struct Move { int i,j,c; };
    vector<Move> terms;
};
struct Cut {
    int delta,mask,d,epsilon;
    vector<U> masters;
    array<Op,nops> op;
    Cut(istream& in,int p,int dim):d(dim) {
        P=p;
        reciprocal=(__uint128_t(1)<<64)/P;
        epsilon=mod(I(4-d)*((P+1)/2));
        in>>delta>>mask>>NM;
        assert(delta==-1||(nslots==14&&0<=delta&&delta<11&&((mask>>delta)&1)));
        masters.resize(NM);
        for(auto& m:masters) {
            Index n{};
            for(int i=0,v;i<nslots;i++) {in>>v;n[i]=v;}
            m=code(n);
        }
        for(auto& e:op) {
            int count;
            in>>e.div>>count;
            assert(in&&count>0&&count<512);
            e.terms.resize(count);
            for(auto& t:e.terms) in>>t.i>>t.j>>t.c;
        }
        assert(in);
    }
    int slope(int i) const {return i==delta;}
    bool fixed(int j) const {return j!=delta && mask>>j&1;}
    pair<int,int> grade(U u) const {
        int h=0,s=0;
        for(int i=0;i<nslots;i++) {
            int x=power(u,i)-fixed(i);
            h+=max(x,0);
            s+=max(-x,0);
        }
        return {h,s};
    }
    template<class Put> void equation(U u,const Op& e,Put add) const {
        add(u,I(e.div)*d,false);
        for(auto [i,j,c]:e.terms) {
            int a=power(u,i)+(i==delta?epsilon:0);
            if(!a) continue;
            bool lower=j!=i && fixed(j) && power(u,j)==1;
            add(u+unit(i)-unit(j),I(a)*c,lower);
        }
    }
    template<bool lean=false,class Emit>
    void solve(const vector<Weight>& inputs,Emit emit,int halo,vector<U>* select=nullptr,vector<U> extra_seeds={},int retry=0) const {
        if(inputs.empty()) return;
        NM=masters.size();
        Columns id;
        vector<U> seeds;
        auto& vars=id.vars;
        auto insert=[&](U u){id.insert(u);};
        for(auto m:masters)insert(m);
        assert(int(vars.size())==NM);
        for(auto& w:inputs)insert(code(w.n));
        int H=0,S=0;
        for(U u:vars) { auto [h,s]=grade(u); H=max(h,H); S=max(s,S); }
        Index base{};
        for(int i=0;i<nslots;i++)base[i]=fixed(i);
        auto generate=[&](auto&& self,U u,int a,int b,int start)->void{
            if(a) {
                for(int i=start;i<nslots;i++) if(fixed(i)||i==delta)
                    self(self,u+unit(i),a-1,b,a==1?0:i);
            } else if(b) {
                for(int i=start;i<nslots;i++) if(!fixed(i)&&(i!=delta||power(u,i)<=0))
                    self(self,u-unit(i),0,b-1,i);
            } else seeds.push_back(u);
        };
        int Hs=max(1,H-1), Ss=max(1,S-1);
        if(halo<0){Hs=1;Ss=1;}
        for(int rank=0;rank<=Hs+Ss;rank++) for(int h=0;h<=min(Hs,rank);h++)
            if(rank-h<=Ss)generate(generate,code(base),h,rank-h,0);
        if(halo) {
            unordered_map<U,int,Hash> extra;
            for(auto& x:inputs) {
                U u=code(x.n);
                auto [h,s]=grade(u);
                if(halo>=-2 || h==0){
                    if(h>Hs || s>Ss)extra[u]=1;
                }
                if(halo>=2 || halo<=-2) for(int j=0;j<nslots;j++) {
                    int z=power(u,j)-fixed(j);
                    if((halo>=-2 && h>Hs && z<0)||(halo>=-2 && s>Ss && z>0)||(halo<=-3 && z>0)) {
                        U v=u+(z<0?unit(j):-unit(j));
                        auto [a,b]=grade(v);
                        if(a>Hs||b>Ss)extra[v]=1;
                    }
                }
            }
            for(U u:extra_seeds)extra[u]=1;
            for(auto [u,_]:extra) seeds.push_back(u);
        }
        for(U u:seeds) {
            insert(u);
            for(int i=0;i<nslots;i++) if(power(u,i)||i==delta)
                for(int j=0;j<=nslots;j++) if(j!=i && (!fixed(j)||power(u,j)>1))
                    insert(u+unit(i)-unit(j));
        }
        // Sort columns by total distance to the corner, then by dots.
        vector<pair<U,U>> order;
        order.reserve(vars.size());
        for(size_t j=NM;j<vars.size();j++) {
            U u=vars[j];
            auto [h,s]=grade(u);
            order.emplace_back((U(64*(h+s)+h)<<tag_bit)+u,u);
        }
        sort(order.begin(),order.end());
        for(size_t i=0;i<order.size();i++) {
            U u=order[i].second;
            vars[NM+i]=u;

        }
        id.reindex();
        order.clear();order.shrink_to_fit();
        fprintf(stderr,"cut %d H%d S%d seeds %zu vars %zu preferred %d\n",mask,H,S,seeds.size(),vars.size(),NM);
        vector<pair<int,int>> sorted;
        sorted.reserve(nops*seeds.size());
        int raw=0;
        for(U u:seeds) for(auto& e:op) {
            int hi=0,count=0;
            equation(u,e,[&](U q,I val,bool lower){
                if(!lower && val){hi=max(hi,id.at(q));count++;}
            });
            assert(count<128 && hi<16777216);
            if(count) sorted.emplace_back(128*hi+count,raw);
            ++raw;
        }
        sort(sorted.begin(),sorted.end());
        using System=conditional_t<lean,Selection,Solver>;
        System sys(vars.size());
        for(auto [_,k]:sorted) {
            auto u=seeds[k/nops];
            auto& e=op[k%nops];
            equation(u,e,[&](U q,I val,bool lower){
                if(!lower) {
                    int j=id.at(q);
                    // Library images can satisfy a relation modulo pinches.
                    // Keep every image and use only pivots on the other columns.
                    if(j>=NM)sys.row.put(j,val);
                }
            });
            sys.push(k);
        }
        sys.compact(vars.size());
        Row w;
        int leak=0;
        for(auto& a:inputs) {
            int j=id.at(code(a.n));
            if(j>=NM&&sys.status[j]!=2) {
                if(leak<3) {
                    fprintf(stderr,"Unresolved");
                    for(int i=0;i<nslots;i++) fprintf(stderr," %d",a.n[i]);
                    fprintf(stderr,"\n");
                }
                ++leak;
            }
            w.emplace_back(j,a.c);
        }
        fprintf(stderr,"rank %d links %zu leak %d/%zu cpu %.2f\n",sys.rank,sys.links.size(),leak,inputs.size(),double(clock())/CLOCKS_PER_SEC);
        if(leak) {
            if(retry>=5)throw runtime_error("expand seed support");
            // Follow the unresolved tails. Seeding the full rectangular
            // (dot,numerator) window generates many unused high columns.
            unordered_map<U,int,Hash> add;
            for(U u:seeds)add[u]=1;
            int old=extra_seeds.size();
            for(auto [j,c]:w)if(j>=NM&&sys.status[j]!=2){
                auto append=[&](U u){if(add.emplace(u,1).second)extra_seeds.push_back(u);};
                auto visit=[&](U u){
                    append(u);
                    for(int k=0;k<nslots;k++) {
                        if(retry){
                            if(fixed(k)||k==delta)append(u+unit(k));
                            if(!fixed(k))append(u-unit(k));
                        }
                        int z=power(u,k)-fixed(k);
                        if(z){
                            U v=u+(z<0?unit(k):-unit(k));
                            append(v);
                            for(int t=0;t<nslots;t++) {
                                if(fixed(t)||t==delta)append(v+unit(t));
                                if(!fixed(t))append(v-unit(t));
                            }
                        }
                    }
                };
                visit(vars[j]);
                for(auto [k,v]:sys.piv[j])if(k>=NM)visit(vars[k]);
            }
            fprintf(stderr,"adding %zu more seeds\n",extra_seeds.size()-old);
            if(retry&&int(extra_seeds.size())==old)throw runtime_error("stalled seed support");
            sys=System(0);id=Columns();sorted.clear();sorted.shrink_to_fit();
            return solve<lean>(inputs,emit,halo,select,move(extra_seeds),retry+1);
        }
        if constexpr(lean) {
            assert(select);
            sys.collect(*select,w,vars,seeds);
            fprintf(stderr,"scheduled %zu events from %d pivots\n",select->size(),sys.rank);
        }else {
        vector<int> ans(NM),images(NM);
        sys.reverse(w,ans.data(),[&](int k,int coeff,auto& check){
            equation(seeds[k/nops],op[k%nops],[&](U q,I val,bool lower){
                int v=mod(-I(mod(val))*coeff);
                if(lower)emit(index(q),v);
                else {
                    int j=id.at(q);
                    int& z=(j<NM?images:check)[j];
                    z=mod(I(z)+v);
                }
            });
        });
        if(select)throw logic_error("use lean factorization for row selection");
        for(int m=0;m<NM;m++) {
            int v=mod(ans[m]+I(images[m]));
            if(v)emit(index(masters[m]),v);
        }
        }
    }
};
}
