#pragma once
#include "native.h"
#include <algorithm>
#include <cstring>
#include <istream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

namespace cf4 {

// Exact linear change of scalar coordinates on a fixed four- or five-loop sector.
// The transform is independent of d, so the same scalar applies to every
// coefficient of the input series. All output pinches remain in dst's chart.
class MapSeries {
    using U=std::uint64_t;
    using I=std::int64_t;
    // The four-loop path retains the original 24-byte workspace keys.
    template<int S> using Key=std::array<int8_t,S==14?24:40>;
    struct Term {int slot,c;unsigned reciprocal;};
    int p,N,mask,shifts,size;
    int direct[20],axes[20],count=0;
    unsigned touches[20]{};
    size_t workspace;
    std::vector<Term> row[20];

    static void require(bool ok){
        if(!ok)throw std::runtime_error("invalid integral map, indices or series");
    }
    int norm(I x)const { x%=p;return x<0?x+p:x; }
    int power(int a,int k)const {
        int b=1;
        for(;k;k>>=1,a=norm(I(a)*a))if(k&1)b=norm(I(a)*b);
        return b;
    }
    template<int S> int degree(const Index& a)const {
        int h=0;
        for(int i=0;i<S;i++){
            if(!(shifts>>i&1))require((a[i]>0)==bool(mask>>i&1));
            if(direct[i]<0)h-=a[i];
        }
        for(int i=S;i<20;i++)require(!a[i]);
        return h;
    }

    // Linear probing with paged series storage. Reuse two
    // layers, independently of the degree of the numerator polynomial.
    struct Full {};
    template<int S> struct Layer {
        static constexpr int B=256;
        std::vector<int> ids;
        std::vector<std::unique_ptr<Key<S>[]>> keys;
        std::vector<std::unique_ptr<int[]>> pages;
        int used=0,limit;
        explicit Layer(int cap):limit(cap){}
        const Key<S>& key(int i)const{return keys[i/B][i%B];}
        static U hash(const Key<S>& key){
            U a,b,c;
            std::memcpy(&a,key.data(),8);
            std::memcpy(&b,key.data()+8,8);
            std::memcpy(&c,key.data()+16,8);
            U z=(a*0x9e3779b97f4a7c15ULL)^(b*0xe7037ed1a0b428dbULL)^(c*0xa0761d6478bd642fULL);
            if constexpr(S==20){
                U d,e;
                std::memcpy(&d,key.data()+24,8);
                std::memcpy(&e,key.data()+32,8);
                z^=(d*0x8ebc6af09c88c6e3ULL)^(e*0x589965cc75374cc3ULL);
            }
            z=(z^(z>>29))*0x94d049bb133111ebULL;
            return z^(z>>32);
        }
        int& locate(const Key<S>& k){
            size_t h=hash(k)&(ids.size()-1);
            while(ids[h] && key(ids[h]-1)!=k)h=(h+1)&(ids.size()-1);
            return ids[h];
        }
        int* get(int j,int N)const{return pages[j/B].get()+(j%B)*N;}
        int* insert(const Key<S>& k,int N){
            if(size_t(used)*10>=ids.size()*7){
                ids.assign(std::max<size_t>(128,ids.size()*2),0);
                for(int i=0;i<used;i++)locate(key(i))=i+1;
            }
            int& id=locate(k);
            if(id)return get(id-1,N);
            if(used==limit)throw Full{};
            if(used/B==int(pages.size())){
                keys.emplace_back(new Key<S>[B]);
                pages.emplace_back(new int[B*N]);
            }
            keys[used/B][used%B]=k;
            id=++used;
            int* w=get(id-1,N);
            std::fill_n(w,N,0);
            return w;
        }
        void clear(){
            std::fill(ids.begin(),ids.end(),0);
            used=0;
        }
    };

    void add(int *dst,const int *src,int c,unsigned q) const {
        if(c==1){
            for(int i=0;i<N;i++){
                int v=dst[i]+src[i];dst[i]=v>=p?v-p:v;
            }
        }else if(c==p-1){
            for(int i=0;i<N;i++){
                int v=dst[i]-src[i];dst[i]=v<0?v+p:v;
            }
        }else{
            for(int i=0;i<N;i++){
                unsigned v=unsigned(c)*src[i]-unsigned((U(q)*src[i])>>32)*unsigned(p);
                int t=dst[i]+int(v>=unsigned(p)?v-p:v);
                dst[i]=t>=p?t-p:t;
            }
        }
    }
    template<int S> int start(Key<S>& key,const Index& a)const {
        int c=1;
        for(int j=0;j<S;j++){
            int k=direct[j];
            if(k>=0&&a[j]){
                if(k<S){
                    int t=key[k]+int(a[j]);
                    require(t>=-128&&t<=127);
                    key[k]=int8_t(t);
                }
                if(row[j][0].c!=1)c=norm(I(c)*power(row[j][0].c,-int(a[j])));
            }
        }
        for(int h=0;h<count;h++)key[S+h]=a[axes[h]];
        return c;
    }

public:
    // Budget for the two Horner layers, excluding caller inputs, row indices
    // and callback storage. Small tests may supply a lower limit explicitly.
    MapSeries(std::istream& config,int prime,int orders,size_t bytes=size_t(1)<<30):
        p(prime),N(orders),workspace(bytes){
        std::string tag;
        config>>tag>>mask>>shifts;
        size=tag=="map5"?20:14;
        require(config && (tag=="map1"||tag=="map5") && p>2 && p<(1<<30) && N>=1 && N<=128 &&
                mask>0 && mask<(1<<(size==20?14:11)) && !(shifts&~mask));
        for(int i=0;i<size;i++){
            int n;config>>n;
            require(config && n>=1 && n<=size+1);
            for(int j=0;j<n;j++){
                I a,b;int slot;
                config>>slot>>a>>b;
                require(config && slot>=0 && slot<=size && norm(b));
                int c=norm(I(norm(a))*power(norm(b),p-2));
                if(c)row[i].push_back({slot,c,unsigned((U(c)<<32)/p)});
            }
            if(mask>>i&1)require(row[i].size()==1&&row[i][0].slot<size&&row[i][0].c==1);
            if(row[i].size()==1)direct[i]=row[i][0].slot;
            else{
                direct[i]=-1;
                require(count<(size==14?10:20));
                axes[count++]=i;
            }
        }
        // Leave the largest linear forms for the final steps, after
        // cheaper substitutions have enabled cancellations.
        std::stable_sort(axes,axes+count,[&](int i,int j){return row[i].size()<row[j].size();});
        for(int h=0;h<count;h++)for(auto t:row[axes[h]])
            if(t.slot<size)touches[t.slot]|=1u<<h;
    }

    // The series is borrowed for the callback only. Each nonzero output
    // index is emitted once after all contributions have been combined.
    template<class Emit>
    void reduce(const std::vector<Index>& indices,const std::vector<int>& weights,Emit emit)const{
        require(indices.size()*N==weights.size());
        if(size==20)run<20>(indices,weights,emit);
        else run<14>(indices,weights,emit);
    }
private:
    // An expansion can only decrease a target exponent. Each unresolved
    // factor that contains slot j can decrease it by at most one.
    struct Box {
        Index lo,hi;
        unsigned restricted=0;
        Box(){lo.fill(-128);hi.fill(127);}
    };
    template<int S> int lower(const Key<S>& key,int j)const{
        int v=key[j];
        for(unsigned a=touches[j];a;a&=a-1)v+=key[S+__builtin_ctz(a)];
        return v;
    }
    template<int S> bool feasible(const Key<S>& key,const Box& box)const{
        for(unsigned a=box.restricted;a;a&=a-1){
            int j=__builtin_ctz(a);
            if(key[j]<box.lo[j]||lower<S>(key,j)>box.hi[j])return false;
        }
        return true;
    }
    // Pick a cut that separates many reachable intervals. Sampling affects
    // cost only. The lower and upper child tiles always partition the parent.
    template<int S> std::pair<int,int> split(const Layer<S>& layer,const Box& box)const{
        int slot=-1,cut=0,best=-1,extra=-1;
        for(int j=0;j<S;j++)if(box.lo[j]<box.hi[j]){
            int lo[256]{},hi[256]{},total=0,first=127,last=-128;
            for(int i=0;i<layer.used;i+=std::max(1,layer.used/4096)){
                const auto& k=layer.key(i);
                int a=std::max(int(box.lo[j]),lower<S>(k,j));
                int b=std::min(int(box.hi[j]),int(k[j]));
                lo[128+a]++; hi[128+b]++;
                first=std::min(first,a);last=std::max(last,b);
                total++;
            }
            int left=0,right=total;
            for(int t=first;t<last;t++){
                left+=hi[t+128];right-=lo[t+128];
                int score=std::min(left,right)*(total+1)+left+right;
                int middle=std::min(t-first,last-t-1);
                if(score>best||(score==best&&middle>extra)){
                    slot=j;cut=t;best=score;extra=middle;
                }
            }
        }
        // Even if every sample is forced to the same target monomial,
        // tighten a free coordinate before falling back to one coefficient.
        if(slot<0)for(int j=0;j<S;j++)if(box.lo[j]<box.hi[j]){
            slot=j;
            cut=std::min(int(box.hi[j])-1,int(layer.key(0)[j]));
            break;
        }
        return {slot,cut};
    }

    // At an individual output monomial there is nothing left to split.
    // A depth-first coefficient extraction keeps even this rare fallback
    // bounded if the partial sum has many distinct unresolved monomials.
    template<int S> int coefficient(Key<S>& key,const Box& box,int g)const{
        if(!feasible<S>(key,box))return 0;
        if(!g)return 1;
        int h=0;
        while(!key[S+h])h++;
        key[S+h]++;
        int c=0;
        for(auto t:row[axes[h]]){
            if(t.slot<S){require(key[t.slot]>-128);key[t.slot]--;}
            c=norm(c+I(t.c)*coefficient<S>(key,box,g-1));
            if(t.slot<S)key[t.slot]++;
        }
        key[S+h]--;
        return c;
    }

    using Input=std::vector<std::vector<size_t>>;
    template<int S,class Emit>
    void evaluate(const Input& input,const std::vector<Index>& indices,
                  const std::vector<int>& weights,Emit& emit)const{
        // Paged storage avoids doubling the key vector at peak occupancy.
        // Allow 20 B/entry for linear-probing IDs (including a resize),
        // page pointers and allocator overhead, and round down to whole pages.
        constexpr int B=Layer<S>::B;
        size_t blocks=workspace/(2*B*(sizeof(Key<S>)+sizeof(int)*N+20));
        require(blocks>0);
        int cap=int(std::min<size_t>(blocks,1u<<21))*B;
        std::vector<Box> pending(1);
        while(!pending.empty()){
            Box box=pending.back();
            pending.pop_back();
            Layer<S> current(cap),next(cap);
            try{
                // Every unresolved monomial arrives before its one expansion.
                // No callback occurs until the final table fits in full.
                for(int g=int(input.size())-1;g>=0;g--){
                    for(size_t i:input[g]){
                        Key<S> key{};
                        int c=start<S>(key,indices[i]);
                        if(feasible<S>(key,box))
                            add(current.insert(key,N),weights.data()+N*i,c,unsigned((U(c)<<32)/p));
                    }
                    if(!g)break;
                    for(int i=0;i<current.used;i++){
                        const int* w=current.get(i,N);
                        if(std::all_of(w,w+N,[](int c){return c==0;}))continue;
                        auto key=current.key(i);
                        int h=0;
                        while(!key[S+h])h++;
                        key[S+h]++;
                        for(auto t:row[axes[h]]){
                            if(t.slot<S){require(key[t.slot]>-128);key[t.slot]--;}
                            if(feasible<S>(key,box))
                                add(next.insert(key,N),w,t.c,t.reciprocal);
                            if(t.slot<S)key[t.slot]++;
                        }
                    }
                    current.clear();
                    std::swap(current,next);
                }
            }catch(const Full&){
                auto [j,t]=split<S>(next.used==cap?next:current,box);
                if(j>=0){
                    box.restricted|=1u<<j;
                    auto upper=box;
                    upper.lo[j]=int8_t(t+1);box.hi[j]=int8_t(t);
                    pending.push_back(upper);
                    pending.push_back(box);
                }else{
                    int sum[128]{};
                    for(int g=0;g<int(input.size());g++)for(size_t i:input[g]){
                        Key<S> key{};
                        int c=start<S>(key,indices[i]);
                        c=norm(I(c)*coefficient<S>(key,box,g));
                        if(c)add(sum,weights.data()+N*i,c,unsigned((U(c)<<32)/p));
                    }
                    if(std::any_of(sum,sum+N,[](int c){return c!=0;})){
                        Index a{};
                        std::copy_n(box.lo.begin(),S,a.begin());
                        emit(a,sum);
                    }
                }
                continue;
            }
            for(int i=0;i<current.used;i++){
                const int* w=current.get(i,N);
                if(std::all_of(w,w+N,[](int c){return c==0;}))continue;
                Index a{};
                std::copy_n(current.key(i).begin(),S,a.begin());
                emit(a,w);
            }
        }
    }

    template<int S,class Emit>
    void run(const std::vector<Index>& indices,const std::vector<int>& weights,Emit& emit)const{
        Input input;
        auto append=[&](size_t i){
            int g=degree<S>(indices[i]);
            if(int(input.size())<=g)input.resize(g+1);
            input[g].push_back(i);
        };
        for(int c:weights)require(unsigned(c)<unsigned(p));
        // Powers untouched by all mixed forms are exact invariants. Group
        // once up front so even large images can often be emitted in one
        // pass with no retries. Distinct groups cannot cancel each other.
        int fixed[20],nf=0;
        for(int j=0;j<S;j++)if(direct[j]>=0&&direct[j]<S&&!touches[direct[j]])
            fixed[nf++]=j;
        if(S==14||!count||!nf||indices.size()<4096){
            for(size_t i=0;i<indices.size();i++)append(i);
            evaluate<S>(input,indices,weights,emit);
            return;
        }
        std::vector<std::pair<Index,size_t>> groups;
        groups.reserve(indices.size());
        for(size_t i=0;i<indices.size();i++){
            Index key{};
            for(int a=0;a<nf;a++){
                int j=fixed[a],k=direct[j],v=key[k]+int(indices[i][j]);
                require(v>=-128&&v<=127);
                key[k]=int8_t(v);
            }
            groups.emplace_back(key,i);
        }
        std::sort(groups.begin(),groups.end());
        size_t begin=0;
        for(size_t i=0;i<groups.size();i++){
            append(groups[i].second);
            if(i+1==groups.size()||(i+1-begin>=4096&&groups[i+1].first!=groups[i].first)){
                evaluate<S>(input,indices,weights,emit);
                input.clear();
                begin=i+1;
            }
        }
    }
};
}
