#pragma once
#include "native.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <istream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace cf4 {

// Euler derivative IBP in a fixed sector. Shifted exponents n+s*(2-d/2)
// remain active at every integer n. Only an unshifted active slot can pinch.
class Triangle {
    friend class TriangleSeries;
    friend struct ParallelTriangle;
    struct Hash {
        std::size_t operator()(const Index& n) const noexcept {
            std::uint64_t x,y;
            std::uint32_t z;
            std::memcpy(&x,n.data(),8);
            std::memcpy(&y,n.data()+8,8);
            std::memcpy(&z,n.data()+16,4);
            x=(x^0x4f0a6b71c40bf581ULL)*0x9e3779b97f4a7c15ULL;
            x=(x^y)*0xbf58476d1ce4e5b9ULL;
            x=(x^z)*0x94d049bb133111ebULL;
            return x^(x>>32);
        }
    };
    using Table=std::unordered_map<Index,int,Hash>;
    using Wide=std::int64_t;
    struct Term {int j,coef,drop;};
    struct Derivative {int i,diag;std::vector<Term> terms;};
    std::vector<Derivative> deriv;
    int p,d,size,lines,mask,a,b,c,u,v,offset;
    int shift[20]{},grade[21]{};
    bool removable[21]{};
    std::unordered_map<int,int> inverse_cache;

    static void require(bool ok){
        if(!ok)throw std::runtime_error("invalid triangle config, sector or index");
    }
    int mod(Wide x)const{x%=p;return x<0?int(x+p):int(x);}
    int inverse(int x)const{
        if(!x)throw std::domain_error("singular triangle denominator");
        int y=1;
        for(int e=p-2;e;e>>=1,x=mod(Wide(x)*x))if(e&1)y=mod(Wide(y)*x);
        return y;
    }
    int recip(int t){
        auto [it,added]=inverse_cache.try_emplace(t,0);
        if(added)it->second=inverse(mod(Wide(offset)+t));
        return it->second;
    }
    void add(Table& table,const Index& n,int w)const{
        if(!w)return;
        auto [it,added]=table.try_emplace(n,w);
        if(!added){
            unsigned sum=unsigned(it->second)+unsigned(w);
            it->second=int(sum>=unsigned(p)?sum-p:sum);
        }
    }
    int level(const Index& x)const{
        int g=0;
        for(int i=0;i<size;i++){
            if(i>=lines||!shift[i])require((x[i]>0)==bool(mask>>i&1));
            g+=grade[i]*x[i];
        }
        for(int i=size;i<20;i++)require(x[i]==0);
        require(g>=3);
        return g;
    }
public:
    // The caller supplies a prime p and d in F_p.
    Triangle(std::istream& config,int prime,int dimension):p(prime),d(dimension){
        std::string tag;
        config>>tag>>size>>lines>>mask>>a>>b>>c>>u>>v;
        require(config&&tag=="tri1"&&size<=20&&lines<=size&&lines>=5&&p>2&&d>=0&&d<p);
        require(mask>0&&!(mask>>lines));
        int eps=mod(2-Wide(d)*((p+1LL)/2));
        for(int i=0;i<lines;i++){
            int s;config>>s;require(config&&(!s||(mask>>i&1)));
            removable[i]=(mask>>i&1)&&!s;
            shift[i]=mod(Wide(eps)*s);
            if(s&&!shift[i])throw std::domain_error("shift vanishes at chosen d");
        }
        for(int i:{a,b,c,u,v})require(i>=0&&i<lines&&(mask>>i&1));
        require(removable[a]&&removable[u]&&removable[v]);
        offset=mod(Wide(d)-shift[b]-shift[c]);
        for(int i=0;i<=size;i++)config>>grade[i];
        int count;config>>count;require(config&&count>=0&&count<=size);
        for(int k=0;k<count;k++){
            int i,diag,num;config>>i>>diag>>num;
            require(config&&i>=0&&i<size&&!(mask>>i&1)&&num>=0&&num<=size);
            deriv.push_back({i,diag,{}});
            for(int h=0;h<num;h++){
                int j,x,y;config>>j>>x>>y;
                require(config&&j>=0&&j<=size&&grade[j]>grade[i]);
                deriv.back().terms.push_back({j,mod(Wide(x)*inverse(mod(y))),grade[j]-grade[i]});
            }
        }
    }
    template<class Emit> void reduce(const std::vector<Weight>& input,Emit emit,bool combine=true){
        // Process each distinct intermediate once, in decreasing grade.
        std::vector<Table> work;
        Table tails;
        for(auto& w:input){
            require(w.c>=0&&w.c<p);
            int g=level(w.n);
            if(int(work.size())<=g)work.resize(g+1);
            add(work[g],w.n,w.c);
        }
        for(int g=int(work.size())-1;g>=3;g--){
            for(const auto& [x,t]:work[g])if(t){
                int den=-2*x[a]-x[b]-x[c];
                for(auto& row:deriv)den-=x[row.i]*row.diag;
                Wide r=mod(Wide(t)*recip(den));
                auto branch=[&](int i,int j,int w,int drop){
                    if(!w)return;
                    Index y=x;
                    require(y[i]<127);++y[i];
                    if(j!=size){require(y[j]>-128);--y[j];}
                    if(removable[j]&&!y[j]){
                        if(combine)add(tails,y,w);
                        else emit(y,w);
                    }else{
                        require(g-drop>=3);
                        add(work[g-drop],y,w);
                    }
                };
                for(int j:{b,c}){
                    int w=mod(r*(Wide(x[j])+shift[j]));
                    if(w){branch(j,a,w,1);branch(j,j==b?u:v,p-w,1);}
                }
                for(auto& row:deriv)if(x[row.i]&&!row.terms.empty()){
                    Wide w=mod(r*x[row.i]);
                    for(auto& z:row.terms)branch(row.i,z.j,mod(w*z.coef),z.drop);
                }
            }
            Table().swap(work[g]);
        }
        if(combine)for(auto& [n,t]:tails)if(t)emit(n,t);
    }
};

} // namespace cf4
