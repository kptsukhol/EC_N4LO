#pragma once
#include "triangle.h"
#include <cstdlib>
#include <memory>

namespace cf4 {

// Truncated polynomials in x, d=d0+x. Rows have N consecutive coefficients
// in increasing order. All output arrays are borrowed for the callback only.
class TriangleSeries {
    friend struct ParallelTriangle;
    Triangle plan;
    using U=std::uint64_t;
    int p,N;
    int slope[20]{},den_slope;
    std::size_t workspace;
    int component[21]{};
    unsigned rises=0,falls=0;

    // Every branch transfers one unit from j to i, with plan.size
    // denoting the constant. Component sums not involving the constant
    // are conserved, including single untouched coordinates.
    void connect(int i,int j){
        rises|=1u<<i;
        falls|=1u<<j;
        int src=component[i],dst=component[j];
        for(int& c:component)if(c==src)c=dst;
    }
    U invariant(const Index& x)const{
        int totals[21]{};
        for(int i=0;i<plan.size;i++)totals[component[i]]+=x[i];
        U key=0;
        for(int i=0;i<=plan.size;i++)if(component[i]==i&&i!=component[plan.size])
            key=(key^U(totals[i]))*0x9e3779b97f4a7c15ULL;
        // A hash collision only puts two disjoint classes in the same batch.
        return key;
    }

    // Multiply by a known constant with no integer division in the degree loops.
    // The quotient underestimates by at most one, so the remainder is <2p.
    struct Scale {
        unsigned a,q;
        Scale(unsigned val,int p):a(val),q(unsigned((U(val)<<32)/p)){}
        int operator()(unsigned x,unsigned p)const noexcept{
            unsigned z=a*x-unsigned((U(q)*x)>>32)*p;
            return int(z>=p?z-p:z);
        }
    };
    int sum(int a,int b)const{
        int z=a+b;
        return z>=p?z-p:z;
    }
    void accumulate(int* dst,const int* src,bool negative=false)const{
        if(negative){
            for(int i=0;i<N;i++){
                int z=dst[i]-src[i];dst[i]=z<0?z+p:z;
            }
        }else for(int i=0;i<N;i++)dst[i]=sum(dst[i],src[i]);
    }
    void times(int* dst,const int* src,int a,int b)const{
        if(N==1){dst[0]=plan.mod(Wide(a)*src[0]);return;}
        Scale s(a,p);
        if(!b){
            for(int i=0;i<N;i++)dst[i]=s(src[i],p);
        }else{
            Scale t(b,p);
            dst[0]=s(src[0],p);
            for(int i=1;i<N;i++)dst[i]=sum(s(src[i],p),t(src[i-1],p));
        }
    }
    void divide(int* dst,const int* src,int inverse)const{
        // D0*R[k] = W[k] - D1*R[k-1].
        if(N==1){dst[0]=plan.mod(Wide(inverse)*src[0]);return;}
        Scale base(inverse,p),prev(plan.mod(-Wide(den_slope)*inverse),p);
        int last=0;
        for(int k=0;k<N;k++){
            last=sum(base(src[k],p),prev(last,p));
            dst[k]=last;
        }
    }
    // A scalar fits in the signed slot itself. Store +/-(residue+1) so
    // a cancelled entry remains occupied and keeps its pinch status.
    void add_cell(int* dst,const int* src,bool negative=false)const{
        if(N!=1){accumulate(dst,src,negative);return;}
        int z=std::abs(*dst)-1+(negative?-*src:*src);
        z=z<0?z+p:z>=p?z-p:z;
        *dst=*dst<0?-(z+1):z+1;
    }
    struct Full {};
    struct Budget {
        std::size_t left;
        void take(std::size_t n){
            if(n>left)throw Full{};
            left-=n;
        }
    };
    // Open-addressed map with 24-byte slots. Negative entries mark pinches.
    // For N>1, store one-based row IDs into pages of coefficients.
    struct Level {
        static constexpr int rows=128;
        std::vector<Weight> slots;
        std::vector<std::unique_ptr<int[]>> pages;
        int used=0;
        Weight& locate(const Index& key){
            auto k=Triangle::Hash{}(key)&(slots.size()-1);
            while(slots[k].c&&slots[k].n!=key)k=(k+1)&(slots.size()-1);
            return slots[k];
        }
        int* row(int id,int N){
            int j=(id>0?id:-id)-1;
            return pages[j/rows].get()+(j%rows)*N;
        }
        int* insert(const Index& key,int N,bool pinch,Budget& budget){
            if(used*4ULL>=slots.size()*3ULL){
                std::size_t count=slots.empty()?32:2*slots.size();
                budget.take(count*sizeof(Weight));
                std::vector<Weight> old;
                old.swap(slots);
                slots.resize(count);
                for(auto& cell:old)if(cell.c)locate(cell.n)=cell;
                budget.left+=old.size()*sizeof(Weight);
            }
            Weight& cell=locate(key);
            if(!cell.c){
                if(N!=1&&!(used%rows)){
                    budget.take(N*rows*sizeof(int));
                    pages.push_back(std::make_unique<int[]>(N*rows));
                }
                cell.n=key;
                ++used;
                cell.c=(pinch?-1:1)*(N==1?1:used);
            }
            return N==1?&cell.c:row(cell.c,N);
        }
        void release(int N,Budget& budget){
            budget.left+=slots.size()*sizeof(Weight)+pages.size()*N*rows*sizeof(int);
            *this=Level{};
        }
    };
    using Wide=std::int64_t;
    template<class Send>
    void apply(const Index& x,const int* w,int g,Send& send){
        int den=-2*x[plan.a]-x[plan.b]-x[plan.c];
        for(auto& row:plan.deriv)den-=x[row.i]*row.diag;
        int z[128],t[128];
        divide(z,w,plan.recip(den));
        auto branch=[&](int i,int j,int drop,bool negative=false){
            Index y=x;
            Triangle::require(y[i]<127);++y[i];
            if(j!=plan.size){Triangle::require(y[j]>-128);--y[j];}
            bool pinch=plan.removable[j]&&!y[j];
            Triangle::require(g-drop>=(pinch?2:3));
            send(y,t,g-drop,pinch,negative);
        };
        for(int j:{plan.b,plan.c}){
            times(t,z,plan.mod(Wide(x[j])+plan.shift[j]),slope[j]);
            branch(j,plan.a,1);
            branch(j,j==plan.b?plan.u:plan.v,1,true);
        }
        for(auto& row:plan.deriv)if(x[row.i]){
            for(auto& term:row.terms){
                times(t,z,plan.mod(Wide(x[row.i])*term.coef),0);
                branch(row.i,term.j,term.drop);
            }
        }
    }

    using Input=std::vector<std::vector<std::size_t>>;
    struct Region {
        unsigned cut=0;
        Index lo{},hi{};
        int ceiling;
    };
    // Every branch lowers the grade by at least one and a pinch has grade
    // at least two. Thus no exponent can move more than g-2 steps.
    bool reachable(const Index& x,int steps,const Region& target)const{
        for(unsigned bits=target.cut;bits;bits&=bits-1){
            int i=__builtin_ctz(bits);
            if(x[i]<target.lo[i]&&(!(rises>>i&1)||x[i]+steps<target.lo[i]))return false;
            if(x[i]>target.hi[i]&&(!(falls>>i&1)||x[i]-steps>target.hi[i]))return false;
        }
        return true;
    }
    void bounds(Region& target,const Input& input,const std::vector<Index>& indices)const{
        std::fill_n(target.lo.begin(),plan.size,127);
        std::fill_n(target.hi.begin(),plan.size,-128);
        for(int g=3;g<int(input.size());g++)for(auto k:input[g]){
            const auto& x=indices[k];
            for(int j=0;j<plan.size;j++){
                int l=x[j]-((falls>>j&1)?g-2:0),h=x[j]+((rises>>j&1)?g-2:0);
                if(plan.removable[j])l=std::max(0,l);
                if(!(plan.mask>>j&1))h=std::min(0,h);
                target.lo[j]=int8_t(std::max(-128,std::min(int(target.lo[j]),l)));
                target.hi[j]=int8_t(std::min(127,std::max(int(target.hi[j]),h)));
            }
        }
    }
    // Favor a coordinate separating many live rows. Sampling affects
    // efficiency only. The two child regions partition the parent exactly.
    std::pair<int,int> split(const Region& target,const std::vector<Level>& work)const{
        int axis=-1,pivot=0,width=0;
        Wide best=-1;
        for(int j=0;j<plan.size;j++)if(target.lo[j]<target.hi[j]){
            int lower[256]{},upper[256]{},total=0;
            for(int g=2;g<int(work.size());g++){
                const auto& tab=work[g].slots;
                for(std::size_t k=0;k<tab.size();k+=std::max<std::size_t>(1,tab.size()/512)){
                    const auto& cell=tab[k];
                    if(!cell.c)continue;
                    int steps=cell.c<0?0:g-2;
                    int lo=cell.n[j]-((falls>>j&1)?steps:0);
                    int hi=cell.n[j]+((rises>>j&1)?steps:0);
                    lower[128+std::max(lo,int(target.lo[j]))]++;
                    upper[128+std::min(hi,int(target.hi[j]))]++;
                    ++total;
                }
            }
            int left=0,right=total;
            for(int t=target.lo[j];t<target.hi[j];t++){
                left+=upper[128+t];
                right-=lower[128+t];
                Wide score=Wide(std::min(left,right))*(total+1)+left+right;
                int span=std::min(t-target.lo[j]+1,target.hi[j]-t);
                if(score>best||(score==best&&span>width)){
                    best=score;axis=j;pivot=t;width=span;
                }
            }
        }
        return {axis,pivot};
    }
    // A singleton output cannot be split further. Sum its coefficient
    // along individual paths without allocating another table.
    void coefficient(const Index& x,const int* w,int g,bool minus,const Region& target,int* result){
        if(!reachable(x,g-2,target))return;
        auto send=[&](const Index& y,const int* t,int h,bool pinch,bool neg){
            if(pinch){
                if(h<=target.ceiling&&y==target.lo)accumulate(result,t,minus!=neg);
            }else coefficient(y,t,h,minus!=neg,target,result);
        };
        apply(x,w,g,send);
    }
    bool nonzero(const int* t)const{
        return std::any_of(t,t+N,[](int c){return c!=0;});
    }

    template<class Emit>
    void batch(const Input& input,const std::vector<Index>& indices,
               const std::vector<int>& weights,Emit& emit,bool additive,int ceiling){
        int top=int(input.size())-1;
        std::vector<Region> pending(1);
        pending[0].ceiling=std::min(top,ceiling);
        while(!pending.empty()){
            auto target=pending.back();
            pending.pop_back();
            std::vector<Level> work(input.size());
            Budget budget{workspace};
            auto send=[&](const Index& y,const int* t,int h,bool pinch,bool neg){
                if(pinch&&h>target.ceiling)return;
                if(target.cut&&!reachable(y,pinch?0:h-2,target))return;
                add_cell(work[h].insert(y,N,pinch,budget),t,neg);
            };
            int g=top;
            try{
                for(;g>=2;g--){
                    Level& current=work[g];
                    for(auto i:input[g]){
                        const Index& x=indices[i];
                        if(target.cut&&!reachable(x,g-2,target))continue;
                        const int* t=weights.data()+i*N;
                        if(current.used){
                            int& id=current.locate(x).c;
                            if(id){add_cell(N==1?&id:current.row(id,N),t);continue;}
                        }
                        if(nonzero(t))apply(x,t,g,send);
                    }
                    // Emit only after all allocations for this grade succeed.
                    for(const auto& cell:current.slots)if(cell.c>0){
                        int scalar=std::abs(cell.c)-1;
                        const int* t=N==1?&scalar:current.row(cell.c,N);
                        if(nonzero(t))apply(cell.n,t,g,send);
                    }
                    if(g<=target.ceiling)for(const auto& cell:current.slots)if(cell.c<0){
                        int scalar=std::abs(cell.c)-1;
                        const int* t=N==1?&scalar:current.row(cell.c,N);
                        if(nonzero(t))emit(cell.n,t);
                    }
                    current.release(N,budget);
                }
            }catch(const Full&){
                // Previously emitted grades are complete. A replay needs
                // their active rows only, never their pinches a second time.
                target.ceiling=std::min(target.ceiling,g);
                if(additive&&!target.cut){
                    std::size_t n=0;
                    for(const auto& rows:input)n+=rows.size();
                    if(n>1){
                        // These consumers sum duplicate pinches. Replay both
                        // halves from the top, suppressing only emitted grades.
                        work.clear();
                        Input halves[2]={Input(input.size()),Input(input.size())};
                        std::size_t i=0;
                        for(int h=3;h<=top;h++)for(auto k:input[h])
                            halves[i++>=n/2][h].push_back(k);
                        for(const auto& part:halves)
                            batch(part,indices,weights,emit,true,target.ceiling);
                        return;
                    }
                }
                if(!target.cut)bounds(target,input,indices);
                auto [j,t]=split(target,work);
                if(j>=0){
                    target.cut|=1u<<j;
                    Region upper=target;
                    upper.lo[j]=int8_t(t+1);
                    target.hi[j]=int8_t(t);
                    pending.push_back(upper);
                    pending.push_back(target);
                }else{
                    int result[128]{};
                    for(int h=top;h>=3;h--)for(auto i:input[h]){
                        const int* w=weights.data()+i*N;
                        if(nonzero(w))coefficient(indices[i],w,h,false,target,result);
                    }
                    if(nonzero(result))emit(target.lo,result);
                }
            }
        }
    }
public:
    // Limit simultaneous hash slots and coefficient pages, including a
    // table rehash. Caller arrays and the input ordering live separately.
    TriangleSeries(std::istream& config,int prime,int d0,int orders,
                   std::size_t bytes=std::size_t(512)<<20):
        plan(config,prime,d0),p(prime),N(orders),workspace(bytes){
        Triangle::require(p<(1<<30)&&N>=1&&N<=128);
        Triangle::require(workspace>=Level::rows*N*sizeof(int)+32*sizeof(Weight));
        // A stored shift equals s*(4-d0)/2. Its slope in x is -s/2.
        for(int i=0;i<plan.lines;i++)if(plan.shift[i])
            slope[i]=plan.mod(Wide(plan.shift[i])*plan.inverse(plan.mod(d0-4)));
        den_slope=plan.mod(1LL-slope[plan.b]-slope[plan.c]);
        for(int j=0;j<=plan.size;j++)component[j]=j;
        connect(plan.b,plan.a);connect(plan.b,plan.u);
        connect(plan.c,plan.a);connect(plan.c,plan.v);
        for(const auto& r:plan.deriv)for(const auto& t:r.terms)connect(r.i,t.j);
    }

    template<class Emit> void reduce(const std::vector<Index>& indices,
                                    const std::vector<int>& weights,Emit emit,bool additive=false){
        Triangle::require(indices.size()*N==weights.size());
        for(int c:weights)Triangle::require(unsigned(c)<unsigned(p));
        Input input;
        auto append=[&](std::size_t i){
            int g=plan.level(indices[i]);
            if(int(input.size())<=g)input.resize(g+1);
            input[g].push_back(i);
        };
        // Coalesce short runs to avoid resetting the tables for each
        // individual spectator assignment. Never split an invariant class.
        const std::size_t minimum=N==1?128:8192;
        if(indices.size()<=minimum||(plan.size<20&&N==1)){
            for(std::size_t i=0;i<indices.size();i++)append(i);
            batch(input,indices,weights,emit,additive,int(input.size()));
            return;
        }
        std::vector<std::pair<U,std::size_t>> order;
        order.reserve(indices.size());
        for(std::size_t i=0;i<indices.size();i++)order.emplace_back(invariant(indices[i]),i);
        std::sort(order.begin(),order.end());
        std::size_t begin=0;
        for(std::size_t i=0;i<order.size();i++){
            append(order[i].second);
            if(i+1==order.size()||(i+1-begin>=minimum&&order[i+1].first!=order[i].first)){
                batch(input,indices,weights,emit,additive,int(input.size()));
                input.clear();
                begin=i+1;
            }
        }
    }
};
} // namespace cf4
