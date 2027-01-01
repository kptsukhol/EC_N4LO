#pragma once
#include "bubble.h"
#include <cstring>
#include <map>

namespace cf4 {
// d = d0 + x. Clear the common denominator of the requested tensor moments
// before expanding the weights, then divide once per collected output.
class BubbleSeries : private Bubble {
    int N;
    Key reciprocal;
    int residue(Key v) const {
        Key q=(__uint128_t(v)*reciprocal)>>64;
        Key r=v-q*p;
        return int(r>=Key(p)?r-p:r);
    }
    using Factors=std::map<int,int>;  // (x + constant) -> signed multiplicity
    struct Moment {
        int scale=-1;
        Factors factors;
        std::vector<int> poly;
    };
    void factor(Moment& t,int a,int b,Tag tag,Factors& common) const {
        auto [r,h,k]=tag;
        a-=r;
        if((ka==0&&a<=0)||(kb==0&&b<=0)){t.scale=0;return;}
        auto powers=shifts(a,b,h,k);
        I slope[6]={-1LL-ka-kb,1LL+kb,1LL+ka,-I(ka),-I(kb),2LL+ka+kb};
        int up=1,dn=1;
        for(int j=0;j<6;j++){
            int s=mul(norm(slope[j]),half),e=powers[j];
            bool numerator=(j<3)==(e>0);
            int& scale=numerator?up:dn;
            for(int i=std::min(e,0);i<std::max(e,0);i++){
                int c=norm(I(z[j])+i);
                if(!c&&!numerator)throw std::domain_error("bubble Taylor pole");
                if(s)t.factors[mul(c,inv(s))]+=numerator?1:-1;
                scale=mul(scale,s?s:c);
            }
        }
        for(int i=0;i<k;i++)up=mul(up,half);
        t.scale=mul(up,inv(dn));
        for(auto [c,e]:t.factors)if(e<0)common[c]=std::max(common[c],-e);
    }
    void expand(Moment& t,const Factors& common) const {
        for(auto [c,e]:common)t.factors[c]+=e;
        auto& f=t.poly;
        f={t.scale};
        for(auto [c,e]:t.factors)for(int k=0;k<e;k++){
            if(int(f.size())<N)f.push_back(0);
            for(int i=int(f.size())-1;i>0;i--)f[i]=residue(Key(c)*f[i]+f[i-1]);
            f[0]=mul(f[0],c);
        }
    }
    struct OutputHash {
        size_t operator()(const Index& key) const noexcept {
            Key a,b;
            std::memcpy(&a,key.data(),8);
            std::memcpy(&b,key.data()+8,8);
            return Hash{}(a+b*0x9e3779b97f4a7c15ULL);
        }
    };
    struct Accumulator {
        std::vector<Key> sum;
        int used=0;
    };
    void accumulate(Accumulator& acc,const int* w,const std::vector<int>& f) const {
        if(!acc.used)acc.sum.resize(N);
        Key* dst=acc.sum.data();
        for(int i=0;i<int(f.size());i++)if(f[i]){
            // Sixteen products of canonical residues plus one residue fit in 64 bits.
            if(acc.used==16){
                for(int j=0;j<N;j++)dst[j]=residue(dst[j]);
                acc.used=0;
            }
            ++acc.used;
            for(int j=0;j<N-i;j++)dst[i+j]+=Key(f[i])*w[j];
        }
    }
public:
    BubbleSeries(std::istream& config,int prime,int d0,int orders):
        Bubble(config,prime,d0),N(orders),reciprocal((__uint128_t(1)<<64)/prime){
        if(p>=(1<<30)||N<1)throw std::invalid_argument("bubble Taylor parameters");
    }

    int carpet_slot()const{
        if(n!=15||qslot!=-2||x<5||x>11||!(ka==-5||ka==-6))
            throw std::invalid_argument("invalid four-loop carpet");
        return x;
    }

    // N canonical residues per input in ascending degree. Output rows are
    // unique within this call and borrowed only for the duration of emit.
    template<class Emit> void reduce(const std::vector<Index>& indices,
                                    const std::vector<int>& weights,Emit emit){
        if(indices.size()*N!=weights.size())throw std::invalid_argument("bubble weight count");
        struct Row {int base[14]{}; const int* weight;};
        struct Group {Moment rc[256]; Map<std::vector<Row>> rows;};
        Map<Group> groups;
        Factors common;
        for(size_t i=0;i<indices.size();i++){
            const auto& nu=indices[i];
            Row row;
            row.weight=weights.data()+i*N;
            if(std::any_of(row.weight,row.weight+N,[&](int c){return unsigned(c)>=unsigned(p);}))
                throw std::invalid_argument("invalid Taylor residue");
            auto seq=encode(nu,row.base);
            if(std::all_of(row.weight,row.weight+N,[](int c){return !c;}))continue;
            int a=power(nu,x),b=power(nu,y);
            auto& group=groups[(Key(a+128)<<8)|Key(b+128)];
            auto& rows=group.rows[seq];
            if(rows.empty())for(auto [key,c]:polynomial(seq)){
                int t=key>>56;
                if(group.rc[t].scale<0)factor(group.rc[t],a,b,tags().which[t],common);
            }
            rows.push_back(row);
        }
        std::unordered_map<Index,Accumulator,OutputHash> result;
        result.reserve(indices.size());
        for(auto& [ab,g]:groups){
            for(auto& t:g.rc)if(t.scale>0)expand(t,common);
            for(auto& [seq,rows]:g.rows){
                Map<std::vector<int>> images;
                for(auto [key,c]:polynomial(seq)){
                    auto& f=g.rc[key>>56].poly;
                    if(f.empty())continue;
                    auto& v=images[key&low];
                    if(v.size()<f.size())v.resize(f.size());
                    for(size_t i=0;i<f.size();i++)v[i]=residue(v[i]+Key(c)*f[i]);
                }
                for(auto& [powers,f]:images){
                    while(!f.empty()&&!f.back())f.pop_back();
                    if(!f.empty())for(auto& row:rows)
                        accumulate(result[output(row.base,powers)],row.weight,f);
                }
            }
        }
        std::vector<int> out(N);
        std::vector<int> inverses;
        for(auto [c,e]:common)inverses.insert(inverses.end(),e,inv(c));
        for(auto& [idx,v]:result){
            for(int i=0;i<N;i++)out[i]=residue(v.sum[i]);
            for(int inverse:inverses){
                int prev=0;
                for(int& c:out)prev=c=residue(Key(c+p-prev)*inverse);
            }
            if(std::any_of(out.begin(),out.end(),[](int c){return c!=0;}))emit(idx,out.data());
        }
    }
};
}
