#pragma once
#include "native.h"
#include <algorithm>
#include <array>
#include <cstring>
#include <istream>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

namespace cf4 {

// Tensor bubble with delayed substitution of the lower scalar forms.
// Same input, external G factor and Taylor normalization as BubbleSeries.
class FastBubbleSeries {
    using I=std::int64_t;
    using U=std::uint64_t;
    using Poly=std::vector<int>;
    int p,orders,n,m,x,y,qslot,ka,kb,half,z[6],direct[21]{},A[21]{};
    U reciprocal;
    static constexpr int degree=12;
    static void check(bool ok){
        if(!ok)throw std::runtime_error("invalid fast tensor bubble data");
    }
    int norm(I a)const{a%=p;return int(a<0?a+p:a);}
    static int residue(U a,int p,U reciprocal){
        U r=a-U((__uint128_t(a)*reciprocal)>>64)*p;
        return int(r>=U(p)?r-p:r);
    }
    int residue(U a)const{return residue(a,p,reciprocal);}
    int mul(int a,int b)const{return residue(U(a)*b);}
    int inv(int a)const{return inv(a,p,reciprocal);}
    static int inv(int a,int p,U reciprocal){
        auto mul=[&](int u,int v){return residue(U(u)*v,p,reciprocal);};
        if(!a)throw std::domain_error("bubble Taylor pole");
        int v=1;
        for(int j=p-2;j;j>>=1,a=mul(a,a))if(j&1)v=mul(v,a);
        return v;
    }
    int sum(int a,int b)const{int v=a+b;return v>=p?v-p:v;}
    struct Scale {
        unsigned c,q;
        Scale(int a,int p):c(unsigned(a)),q(unsigned((U(a)<<32)/p)){}
        int operator()(unsigned x,unsigned p)const{
            unsigned r=c*x-unsigned((U(q)*x)>>32)*p;
            return int(r>=p?r-p:r);
        }
    };
    static std::int8_t narrow(int v){
        if(v<-128||v>127)throw std::overflow_error("bubble output index");
        return std::int8_t(v);
    }

    // A singleton is substituted immediately. Otherwise only the ID of the
    // linear form is carried, including in the Wick pairing polynomials.
    struct Form {int id=0,c=0;};
    struct Term {int j;Scale s;};
    Form W[21],L[21],pair[21][21];
    bool tensor[21]{};
    std::vector<std::vector<Term>> forms;
    struct Key {
        std::array<std::int8_t,14> base{};
        std::array<std::uint8_t,degree> pending{};
        bool operator<(const Key& b)const{
            return base!=b.base?base<b.base:pending<b.pending;
        }
        bool operator==(const Key& b)const{return base==b.base&&pending==b.pending;}
        U hash()const{
            U a,b,c;std::uint16_t e;
            const auto* bytes=reinterpret_cast<const unsigned char*>(this);
            std::memcpy(&a,bytes,8);std::memcpy(&b,bytes+8,8);
            std::memcpy(&c,bytes+16,8);std::memcpy(&e,bytes+24,2);
            U h=(a*0x9e3779b97f4a7c15ULL)^(b*0xe7037ed1a0b428dbULL)
                ^(c*0xa0761d6478bd642fULL)^(U(e)*0x8ebc6af09c88c6e3ULL);
            h=(h^(h>>29))*0x94d049bb133111ebULL;
            return h^(h>>32);
        }
    };
    static_assert(sizeof(Key)==26);
    // Resolve the short forms first, leaving the longest to benefit from
    // coefficient cancellations at the earlier stages of Horner expansion.
    bool earlier(int a,int b)const{
        auto sa=forms[a].size(),sb=forms[b].size();
        return sa==sb?a<b:sa>sb;
    }
    int insert(Key& key,int h,int id)const{
        if(id<m)key.base[id]=narrow(key.base[id]-1);
        else if(id>m){
            check(h<degree);
            int k=h++;
            while(k&&earlier(id,key.pending[k-1])){
                key.pending[k]=key.pending[k-1];--k;
            }
            key.pending[k]=std::uint8_t(id);
        }
        return h;
    }
    int power(const Index& nu,int i)const{
        if(n!=21)return nu[i];
        if(i!=x)return nu[i-(i>x)];
        int a=12;for(int k:nu)a-=k;
        return narrow(a);
    }

    // Factor the moment relative to the common scalar bubble. The argument
    // a here has already been decreased for all extracted u^2 factors.
    using Factors=std::map<int,int>;
    struct Moment {int scale=0;Factors powers;Poly coeff;};
    using Moments=std::map<std::array<int,4>,Moment>;
    void factor(Moment& t,int a,int b,int h,int k,Factors& common)const{
        int shifts[]={a+b-2-k,1-b+k,1-a+h-k,a-1,b-1,2-a-b+h};
        I slope[]={-1LL-ka-kb,1LL+kb,1LL+ka,-I(ka),-I(kb),2LL+ka+kb};
        int up=1,dn=1;
        for(int j=0;j<6;j++){
            int s=mul(norm(slope[j]),half),e=shifts[j];
            bool numerator=(j<3)==(e>0);
            int& scale=numerator?up:dn;
            for(int i=std::min(e,0);i<std::max(e,0);i++){
                int c=norm(I(z[j])+i);
                if(!c&&!numerator)throw std::domain_error("bubble Taylor pole");
                if(s)t.powers[mul(c,inv(s))]+=numerator?1:-1;
                scale=mul(scale,s?s:c);
            }
        }
        for(int i=0;i<k;i++)up=mul(up,half);
        t.scale=mul(up,inv(dn));
        for(auto [c,e]:t.powers)if(e<0)common[c]=std::max(common[c],-e);
    }
    void expand(Moment& t,const Factors& common)const{
        for(auto [c,e]:common)t.powers[c]+=e;
        t.coeff={t.scale};
        auto& f=t.coeff;
        for(auto [c,e]:t.powers)for(int k=0;k<e;k++){
            if(int(f.size())<orders)f.push_back(0);
            for(int i=int(f.size())-1;i>0;i--)f[i]=residue(U(c)*f[i]+f[i-1]);
            f[0]=mul(f[0],c);
        }
    }

    struct Part {
        int depth=0;
        std::vector<std::pair<const Moment*,int>> factors;
        Poly coeff;
    };
    using Images=std::map<Key,Part>;
    using Powers=std::array<std::int8_t,21>;
    struct Row {Key key;const int* w;int scale;};
    using Rows=std::vector<Row>;
    struct Group {Images images;std::array<Rows,degree+1> inputs;};

    // Only slots actually containing u enter the Wick recursion. Pure W
    // powers stay with each row and never multiply the number of moments.
    void contract(Powers& counts,int count,int a,int b,int h,int k,Key key,int depth,int scale,
                  Images& out,Moments& table,Factors& common)const{
        if(!scale||(!ka&&a<=0)||(!kb&&b<=0))return;
        if(!count){
            auto [it,fresh]=table.try_emplace({a,b,h,k});
            if(fresh)factor(it->second,a,b,h,k,common);
            auto& part=out[key];
            part.depth=depth;
            part.factors.push_back({&it->second,scale});
            return;
        }
        int i=0;while(!counts[i])++i;
        --counts[i];
        auto branch=[&](Form f,int r,int dh,int dk,int coeff){
            if(!f.c)return;
            Key next=key;
            int g=insert(next,depth,f.id);
            if((r||dk)&&qslot>=0)next.base[qslot]=narrow(next.base[qslot]-1);
            contract(counts,count-1-dk,a-r,b,h+dh,k+dk,next,g,mul(coeff,f.c),out,table,common);
        };
        branch(W[i],0,0,0,scale);
        branch({m,A[i]},1,0,0,scale);
        branch(L[i],0,1,0,scale);
        for(int j=i;j<n;j++)if(counts[j]&&pair[i][j].c){
            int f=mul(scale,counts[j]);
            --counts[j];
            branch(pair[i][j],0,2,1,f);
            ++counts[j];
        }
        ++counts[i];
    }

    template<class K> struct Table {
        static constexpr int B=256;
        std::vector<int> ids;
        std::vector<K> keys;
        std::vector<std::unique_ptr<int[]>> pages;
        int& find(const K& key){
            size_t j=key.hash()&(ids.size()-1);
            while(ids[j]&&!(keys[ids[j]-1]==key))j=(j+1)&(ids.size()-1);
            return ids[j];
        }
        int* ptr(int i,int N)const{return pages[i/B].get()+N*(i%B);}
        int* get(const K& key,int N,bool zero=true){
            if(keys.size()*10>=ids.size()*7){
                ids.assign(std::max<size_t>(128,ids.size()*2),0);
                for(int i=0;i<int(keys.size());i++)find(keys[i])=i+1;
            }
            int& id=find(key);
            if(id)return ptr(id-1,N);
            int i=int(keys.size());id=i+1;
            keys.push_back(key);
            if(i/B==int(pages.size()))pages.emplace_back(new int[N*B]);
            int* dst=ptr(i,N);
            if(zero)std::fill_n(dst,N,0);
            return dst;
        }
        void clear(){keys.clear();std::fill(ids.begin(),ids.end(),0);}
    };
    using Layer=Table<Key>;
    // Invert the common linear factors on a block of independent series.
    // The recurrence runs across contiguous lanes after one transpose.
    static constexpr int lanes=32;
    void divide_block(int* data,const std::vector<Scale>& inv,int N)const{
        alignas(64) int tile[129][lanes];
        std::fill_n(tile[0],lanes,0);
        for(int k=0;k<lanes;k++)for(int i=0;i<N;i++)tile[i+1][k]=data[k*N+i];
        for(auto s:inv)for(int i=1;i<=N;i++)for(int k=0;k<lanes;k++){
            int r=tile[i][k]-tile[i-1][k];
            tile[i][k]=s(r<0?r+p:r,p);
        }
        for(int k=0;k<lanes;k++)for(int i=0;i<N;i++)data[k*N+i]=tile[i+1][k];
    }
    void scaled(int* dst,const int* src,Scale scale,int N)const{
        if(scale.c==1){
            for(int i=0;i<N;i++)dst[i]=sum(dst[i],src[i]);
        }else if(scale.c==unsigned(p-1)){
            for(int i=0;i<N;i++){
                int r=dst[i]-src[i];dst[i]=r<0?r+p:r;
            }
        }else{
            for(int i=0;i<N;i++)dst[i]=sum(dst[i],scale(src[i],p));
        }
    }
    void product(int* dst,const int* w,int scale,const Poly& f,int N)const{
        if(f.size()==1){
            scaled(dst,w,Scale(mul(scale,f[0]),p),N);
            return;
        }
        alignas(32) U tmp[128];
        std::copy_n(dst,N,tmp);
        int used=0;
        for(int j=0;j<int(f.size());j++)if(f[j]){
            if(used==16){
                for(int k=0;k<N;k++)tmp[k]=residue(tmp[k]);
                used=0;
            }
            ++used;
            U c=mul(scale,f[j]);
            for(int k=0;k<N-j;k++)tmp[k+j]+=c*w[k];
        }
        for(int k=0;k<N;k++)dst[k]=residue(tmp[k]);
    }
#ifdef CF4_BUBBLE_RANK
    using FormRow=std::array<int,15>;
    struct Rule {int i; std::vector<std::pair<int,int>> terms;};
    std::vector<Rule> rules;
    void add_form(FormRow& row,Form f,int c)const{
        int a=mul(f.c,c);
        if(!a)return;
        if(f.id<=m)row[f.id]=sum(row[f.id],a);
        else for(auto t:forms[f.id])row[t.j]=sum(row[t.j],t.s(a,p));
    }
    // X=u², Y=(u-Q)², R=Q². Eliminate dependent tensor slots in
    // F_i=A_i X+2u.v_i+W_i using L_i=2Q.v_i modulo R. A relation
    // sum b_i L_i = -2 gamma R must also hold against every v_t.
    template<class Intern>
    void tensor_basis(Intern intern){
        int R=qslot<0?m:qslot;
        struct Pivot {FormRow row{}; std::array<int,21> b{}; int col;};
        std::vector<Pivot> pivots;
        // Prefer linear tensor numerators. Keeping a quadratic as a pivot
        // adds an extracted-square branch to every contraction using it.
        auto size=[&](Form f){return !f.c?0u:f.id<=m?1u:unsigned(forms[f.id].size());};
        std::vector<int> candidates;
        for(int i=0;i<n;i++)if(tensor[i])candidates.push_back(i);
        auto cost=[&](int i){return std::make_pair(A[i]!=0,size(W[i])+size(L[i]));};
        std::stable_sort(candidates.begin(),candidates.end(),[&](int a,int b){return cost(a)<cost(b);});
        for(int i:candidates){
            Pivot a{};
            add_form(a.row,L[i],1);a.b[i]=1;
            for(auto& q:pivots)if(int c=a.row[q.col]){
                for(int j=0;j<=m;j++)a.row[j]=sum(a.row[j],mul(p-c,q.row[j]));
                for(int j=0;j<n;j++)a.b[j]=sum(a.b[j],mul(p-c,q.b[j]));
            }
            int j=0;while(j<=m&&(j==R||!a.row[j]))++j;
            if(j<=m){
                int den=inv(a.row[j]);a.col=j;
                for(int& v:a.row)v=mul(v,den);
                for(int& v:a.b)v=mul(v,den);
                pivots.push_back(a);
                continue;
            }
            int gamma=mul(p-half,a.row[R]);
            for(int t=0;t<n;t++){
                FormRow check_pair{};
                add_form(check_pair,L[t],sum(gamma,gamma));
                for(int k=0;k<n;k++)if(a.b[k])add_form(check_pair,pair[k][t],a.b[k]);
                check(check_pair==FormRow{});
            }
            // sum b_i F_i = beta X + gamma Y + S, with b_i=1 for
            // the slot being removed. Store S in that slot as a spectator.
            int beta=gamma?p-gamma:0;
            FormRow S{};S[R]=beta;
            Rule r{i,{}};
            for(int k=0;k<n;k++)if(a.b[k]){
                beta=sum(beta,mul(a.b[k],A[k]));
                add_form(S,W[k],a.b[k]);
                if(k!=i)r.terms.emplace_back(k,p-a.b[k]);
            }
            W[i]=intern(S);
            tensor[i]=false;
            if(W[i].c)r.terms.emplace_back(i,1);
            if(beta)r.terms.emplace_back(x,beta);
            if(gamma)r.terms.emplace_back(y,gamma);
            rules.push_back(std::move(r));
        }
    }
    struct RankIndex {
        Powers v{};
        bool operator==(const RankIndex& other)const{return v==other.v;}
        U hash()const{
            U a,b,c=0;
            std::memcpy(&a,v.data(),8);std::memcpy(&b,v.data()+8,8);
            std::memcpy(&c,v.data()+16,5);
            U h=(a*0x9e3779b97f4a7c15ULL)^(b*0xe7037ed1a0b428dbULL)^(c*0xa0761d6478bd642fULL);
            h=(h^(h>>29))*0x94d049bb133111ebULL;
            return h^(h>>32);
        }
    };
    // Collect each substitution before expanding the next. A surviving
    // factor X or Y lowers its bubble power, including the dependent
    // carpet power, so the subsequent qslot initialization is unchanged.
    Table<RankIndex> substitute(const std::vector<Index>& ns,const Poly& w)const{
        Table<RankIndex> cur,next;
        bool first=true;
        for(const auto& rule:rules){
            using Shift=std::pair<Powers,Scale>;
            std::array<std::vector<Shift>,degree+1> powers;
            powers[0].push_back({{},Scale(1,p)});
            int built=0;
            auto apply=[&](const RankIndex& key,const int* c){
                int e=-key.v[rule.i];
                check(0<=e&&e<=degree);
                while(built<e){
                    std::map<Powers,int> coeff;
                    for(auto& [delta,s]:powers[built])for(auto [slot,a]:rule.terms){
                        auto u=delta;++u[rule.i];--u[slot];
                        int& v=coeff[u];v=sum(v,s(a,p));
                    }
                    ++built;
                    for(auto& [u,a]:coeff)if(a)powers[built].push_back({u,Scale(a,p)});
                }
                for(auto& [delta,s]:powers[e]){
                    if((!ka&&key.v[x]+delta[x]<=0)||(!kb&&key.v[y]+delta[y]<=0))continue;
                    RankIndex u;
                    for(int j=0;j<n;j++)u.v[j]=narrow(key.v[j]+delta[j]);
                    scaled(next.get(u,orders),c,s,orders);
                }
            };
            if(first){
                for(size_t r=0;r<ns.size();r++){
                    const int* c=w.data()+r*orders;
                    check(std::all_of(c,c+orders,[&](int v){return unsigned(v)<unsigned(p);}));
                    if(std::all_of(c,c+orders,[](int v){return !v;}))continue;
                    RankIndex key;
                    int total=0;
                    for(int j=0;j<n;j++){
                        int v=key.v[j]=power(ns[r],j);
                        if(j!=x&&j!=y&&direct[j]==-1)check(v<=0&&(total-=v)<=degree);
                    }
                    apply(key,c);
                }
                first=false;
            }else for(int r=0;r<int(cur.keys.size());r++){
                const int* c=cur.ptr(r,orders);
                if(std::any_of(c,c+orders,[](int v){return v!=0;}))apply(cur.keys[r],c);
            }
            cur.clear();std::swap(cur,next);
        }
        return cur;
    }
#endif
#if defined(CF4_BUBBLE_PREFIX) || defined(CF4_PACK5)
public:
    // Berlekamp-Massey gives a trial D from one projection. Only the
    // exhaustive test D*w = 0 at k >= L for every row licenses a short solve.
    static int prefix(const Poly& weights,int F,Poly& D,int orders,int p){
        check(orders>0&&orders<=128&&weights.size()%orders==0&&D.empty()&&p>2&&p<(1<<30));
        const size_t rows=weights.size()/orders;
        if(orders<32||rows<64||F>=orders/2)return orders;
        const U reciprocal=(__uint128_t(1)<<64)/p;
        auto residue=[&](U a){return FastBubbleSeries::residue(a,p,reciprocal);};
        auto mul=[&](int a,int b){return residue(U(a)*b);};
        auto sum=[&](int a,int b){int v=a+b;return v>=p?v-p:v;};
        // Rare denominators can occur in only a handful of input rows.
        // Project every row, bounding each uint64 sum by sixteen products.
        alignas(32) U sample[128]{};
        int coefficient=1;
        for(size_t j=0;j<rows;j++){
            if(j&&j%16==0)for(int k=0;k<orders;k++)sample[k]=residue(sample[k]);
            auto w=weights.data()+j*orders;
            for(int k=0;k<orders;k++)sample[k]+=U(coefficient)*w[k];
            coefficient=sum(coefficient,coefficient);
        }
        for(int k=0;k<orders;k++)sample[k]=residue(sample[k]);
        Poly d{1},prev{1};
        int L=0,lag=1,last=1;
        for(int k=0;k<orders;k++){
            int err=0;
            for(int j=0;j<int(d.size());j++)err=sum(err,mul(d[j],sample[k-j]));
            if(!err){++lag;continue;}
            auto old=d;
            int c=mul(p-err,inv(last,p,reciprocal));
            d.resize(std::max(d.size(),prev.size()+lag));
            for(int j=0;j<int(prev.size());j++)d[j+lag]=sum(d[j+lag],mul(c,prev[j]));
            if(2*L<=k){
                L=k+1-L;
                if(3*(L+F)>2*orders)return orders;
                last=err;lag=1;prev=std::move(old);
            }else ++lag;
        }
        if(!L)return orders;
        while(!d.back())d.pop_back();
        check(d[0]==1&&int(d.size())<=L+1);
        for(size_t r=0;r<rows;r++){
            const int* w=weights.data()+r*orders;
            alignas(32) U tmp[128];
            std::copy(w+L,w+orders,tmp+L);
            for(int j=1;j<int(d.size());j++){
                if(j>1&&(j-1)%16==0)for(int k=L;k<orders;k++)tmp[k]=residue(tmp[k]);
                for(int k=L;k<orders;k++)tmp[k]+=U(d[j])*w[k-j];
            }
            for(int k=L;k<orders;k++)if(residue(tmp[k]))return orders;
        }
        D=std::move(d);
        return L+F;
    }
#endif
public:
    // One recurrence per reduce() call, including separate batches of a mask.
    // A non-null Prefix* requests only width coefficients in emit(). The
    // denominator has constant term 1, or is empty for full-width records.
    struct Prefix {
        int width=0;
        Poly denominator;
        size_t partition=0;
        void restore(int* out,const int* t,int orders,int p)const{
            check(width>0&&width<=orders&&orders<=128&&p>2&&p<(1<<30));
            check(width==orders ? denominator.empty() :
                  !denominator.empty()&&denominator[0]==1&&int(denominator.size())<=orders);
            if(t!=out)std::copy_n(t,width,out);
            if(width==orders)return;
            U reciprocal=(__uint128_t(1)<<64)/p;
            for(int k=width;k<orders;k++){
                U v=0;
                int end=std::min(k+1,int(denominator.size()));
                for(int j=1;j<end;j+=16){
                    if(j>1)v=residue(v,p,reciprocal);
                    int stop=std::min(end,j+16);
                    for(int i=j;i<stop;i++)v+=U(denominator[i])*out[k-i];
                }
                int a=residue(v,p,reciprocal);out[k]=a?p-a:0;
            }
        }
        // Restore independent rows together. The last incomplete tile and
        // full-width records use the scalar routine.
        void restore_block(int* out,const int* compact,int rows,int orders,int p)const{
            constexpr int lanes=16;
            check(width>0&&width<=orders&&orders<=128&&p>2&&p<(1<<30));
            check(width==orders ? denominator.empty() :
                  !denominator.empty()&&denominator[0]==1&&int(denominator.size())<=orders);
            const U reciprocal=(__uint128_t(1)<<64)/p;
            int r=0;
            if(width<orders)for(;r+lanes<=rows;r+=lanes){
                alignas(32) unsigned v[128][lanes];
                for(int j=0;j<lanes;j++)for(int k=0;k<width;k++)v[k][j]=compact[(r+j)*width+k];
                for(int k=width;k<orders;k++){
                    alignas(32) U sum[lanes]{};
                    int end=std::min(k+1,int(denominator.size()));
                    for(int i=1;i<end;i++){
                        if(i>1&&(i-1)%16==0)for(U& u:sum)u=residue(u,p,reciprocal);
                        U c=denominator[i];
                        for(int j=0;j<lanes;j++)sum[j]+=c*v[k-i][j];
                    }
                    for(int j=0;j<lanes;j++){
                        int a=residue(sum[j],p,reciprocal);v[k][j]=a?p-a:0;
                    }
                }
                for(int j=0;j<lanes;j++)for(int k=0;k<orders;k++)out[(r+j)*orders+k]=v[k][j];
            }
            for(;r<rows;r++)restore(out+r*orders,compact+r*width,orders,p);
        }
    };
    // Header of one child4.py or route3.py chart. All remaining Horner
    // operations subtract a unit power or insert a constant. They cannot
    // reintroduce a pinched line. Epsilon-shifted lines are always live.
    struct ChildSupport {
        int fixed,top=0;
        std::array<bool,2048> active{};
        std::array<std::uint16_t,2048> required{};
        explicit ChildSupport(std::istream& in,int lower_gid=-1){
            int count,prev=2048;
            if(lower_gid<0){
                int delta;
                in>>delta>>count;
                check(in&&delta>=-1&&delta<11);
                fixed=delta<0?0:1<<delta;
            }else{
                int gid,r,value;
                in>>gid>>r>>count;
                check(in&&gid==lower_gid&&r>0);
                fixed=0;prev=512;
                for(int j=0;j<9;j++){
                    in>>value;
                    check(in&&value>=0&&value<=2);
                    if(value)fixed|=1<<j;
                }
                for(int i=0;i<r;i++)for(int j=0;j<9;j++)in>>value;
            }
            check(in&&count>0&&count<prev);
            for(int i=0;i<count;i++){
                int mask;
                in>>mask;
                if(lower_gid>=0){char kind;in>>kind;}
                check(in&&mask>0&&mask<prev&&(mask&fixed)==fixed);
                if(!i)top=mask;
                active[mask]=true;
                prev=mask;
            }
            check(!(top&(top+1)));
            // Verify upward closure before discarding any partial image.
            for(int mask=1;mask<=top;mask++)if(active[mask]){
                for(int bit=1;bit<=top;bit<<=1){
                    check(active[mask|bit]);
                    if(!(bit&fixed)&&!active[mask&~bit])required[mask]|=bit;
                }
            }
        }
        int mask(const std::array<std::int8_t,14>& base)const{
            int bits=fixed;
            for(int j=0;j<11;j++)bits|=int(base[j]>0)<<j;
            return bits;
        }
    };

    void validate_child(const ChildSupport& child,int support)const{
        check((n==20||n==21)&&m==14&&support>0&&support<(1<<14));
        int top=qslot<0?0:1<<qslot;
        check(child.fixed==top);
        for(int i=0;i<14;i++)if((support>>i&1)&&i!=x&&i!=y){
            check(direct[i]!=-1);
            if(direct[i]>=0)top|=1<<direct[i];
        }
        check(top==child.top);
    }

    FastBubbleSeries(std::istream& in,int prime,int d,int N):p(prime),orders(N){
        int dyn;
        in>>n>>m>>x>>y>>qslot>>ka>>kb>>dyn;
        check(in&&p>2&&p<(1<<30)&&N>=1&&N<=128&&n>1&&n<=21&&m>=1&&m<=14&&
              (n!=21||(x==14&&ka==-6&&qslot==-2))&&x>=0&&x<n&&y>=0&&y<n&&
              x!=y&&qslot<m&&dyn>=0&&dyn<=n);
        reciprocal=(__uint128_t(1)<<64)/p;
        half=inv(2);
        int t=mul(norm(d),half),eps=norm(2-t);
        z[3]=norm(1+I(ka)*eps);z[4]=norm(1+I(kb)*eps);
        z[0]=norm(I(z[3])+z[4]-t);
        z[1]=norm(t-z[4]);z[2]=norm(t-z[3]);
        z[5]=norm(I(d)-z[3]-z[4]);
        for(int i=0;i<n;i++){in>>direct[i];check(in&&direct[i]>=-2&&direct[i]<m);}
        auto rational=[&](){
            I a,b;in>>a>>b;check(bool(in));
            return b==1?norm(a):mul(norm(a),inv(norm(b)));
        };
        forms.resize(m+1);
        std::map<std::vector<std::pair<int,int>>,int> intern;
        auto make_form=[&](const std::array<int,15>& f)->Form{
            int base=0,den=0;
            std::vector<std::pair<int,int>> terms;
            for(int j=0;j<=m;j++)if(f[j]){
                if(!base){base=f[j];den=inv(base);}
                terms.push_back({j,mul(f[j],den)});
            }
            if(!base)return {};
            if(terms.size()==1)return {terms[0].first,base};
            auto [it,fresh]=intern.emplace(terms,forms.size());
            if(fresh){
                check(forms.size()<256);
                forms.emplace_back();
                for(auto [j,c]:terms)forms.back().push_back({j,Scale(c,p)});
            }
            return {it->second,base};
        };
        auto form=[&](){
            int count;in>>count;check(in&&count>=0);
            std::array<int,15> f{};
            for(int j=0;j<count;j++){
                int i;in>>i;check(in&&i>=0&&i<=m);
                f[i]=sum(f[i],rational());
            }
            return make_form(f);
        };
        int ids[21];
        for(int h=0;h<dyn;h++){
            int i;in>>i;check(in&&i>=0&&i<n);
            ids[h]=i;A[i]=rational();W[i]=form();L[i]=form();
            tensor[i]=A[i]||L[i].c;
        }
        for(int h=0;h<dyn;h++)for(int k=0;k<=h;k++){
            int i=ids[h],j=ids[k];
            auto f=pair[i][j]=pair[j][i]=form();
            if(f.c)tensor[i]=tensor[j]=true;
        }
#ifdef CF4_BUBBLE_RANK
        if(n>=20&&std::count(tensor,tensor+n,true)>=CF4_BUBBLE_RANK)tensor_basis(make_form);
#endif
    }

#ifdef CF4_BUBBLE_RANK
    bool substitutes()const{return !rules.empty();}
#endif
    int carpet_slot()const{
        check(n==15&&qslot==-2&&x>=5&&x<=11&&(ka==-5||ka==-6));
        return x;
    }

    template<class Emit>
    void reduce(const std::vector<Index>& indices,const std::vector<int>& weights,Emit emit,
                const ChildSupport* child=nullptr,Prefix* packed=nullptr)const{
        check(indices.size()*orders==weights.size());
        std::map<Powers,Group> groups;
        size_t rows=indices.size();
#ifdef CF4_BUBBLE_RANK
        Table<RankIndex> reduced;
        if(!rules.empty()){
            reduced=substitute(indices,weights);
            rows=reduced.keys.size();
        }
#endif
        for(size_t r=0;r<rows;r++){
            const int* w;
#ifdef CF4_BUBBLE_RANK
            if(!rules.empty())w=reduced.ptr(r,orders);
            else
#endif
            w=weights.data()+r*orders;
            auto at=[&](int i)->int{
#ifdef CF4_BUBBLE_RANK
                if(!rules.empty())return reduced.keys[r].v[i];
#endif
                return power(indices[r],i);
            };
            check(std::all_of(w,w+orders,[&](int v){return unsigned(v)<unsigned(p);}));
            if(std::all_of(w,w+orders,[](int v){return !v;}))continue;
            if(n<20)check(std::all_of(indices[r].begin()+n,indices[r].end(),[](int v){return !v;}));
            int a=at(x),b=at(y);
            Key base;
            if(qslot>=0)base.base[qslot]=narrow(a+b-2);
            int depth=0,total=0,scale=1;
            Powers seq{};
            for(int i=0;i<n;i++)if(i!=x&&i!=y){
                int v=at(i);
                if(!v)continue;
                if(direct[i]>=0){
                    auto& dest=base.base[direct[i]];
                    dest=narrow(dest+v);
                }else if(direct[i]==-1){
                    check(v<0&&(total-=v)<=degree);
                    if(tensor[i])seq[i]=-v;
                    else{
                        if(!W[i].c){scale=0;break;}
                        for(int j=0;j<-v;j++){
                            scale=mul(scale,W[i].c);
                            depth=insert(base,depth,W[i].id);
                        }
                    }
                }
            }
            if(!scale)continue;
            seq[x]=narrow(a);seq[y]=narrow(b);
            groups[seq].inputs[depth].push_back({base,w,scale});
        }
        // Equal tensor exponents share one contraction. Large families
        // can generate many more Wick images than input rows. Retire
        // each block separately when the child will merge all its rows.
        auto first=groups.begin();
        size_t partition=0;
        while(first!=groups.end()){
            Moments moments;
            Factors common;
            size_t images=0;
            auto last=first;
            do{
                auto seq=last->first;
                int a=seq[x],b=seq[y],count=0;
                seq[x]=seq[y]=0;
                for(int v:seq)count+=v;
                contract(seq,count,a,b,0,0,{},0,1,last->second.images,moments,common);
                images+=last->second.images.size();
                ++last;
            }while(last!=groups.end()&&(!child||images<(1u<<21)));
            if(packed)*packed=Prefix{orders,{},++partition};
            emit_groups(first,last,moments,common,weights,emit,child,packed);
            first=groups.erase(first,last);
        }
    }
private:
    template<class Iter,class Emit>
    void emit_groups(Iter first,Iter last,Moments& moments,const Factors& common,const Poly& weights,
                     Emit& emit,const ChildSupport* child,Prefix* packed)const{
        for(auto& [_,v]:moments)expand(v,common);
        struct Batch {const Rows* rows; const Key* offsets; const Part* part;};
        std::vector<Batch> batches[degree+1];
        for(auto it=first;it!=last;++it)for(auto& [key,part]:it->second.images){
            auto& g=it->second;
            auto& f=part.coeff;
            for(auto [term,c]:part.factors){
                if(f.size()<term->coeff.size())f.resize(term->coeff.size());
                for(int i=0;i<int(term->coeff.size());i++)f[i]=sum(f[i],mul(c,term->coeff[i]));
            }
            while(!f.empty()&&!f.back())f.pop_back();
            if(f.empty())continue;
            for(int j=0;j<=degree;j++)if(!g.inputs[j].empty()){
                check(j+part.depth<=degree);
                batches[j+part.depth].push_back({&g.inputs[j],&key,&part});
            }
        }
        std::vector<Scale> inverses;
        for(auto [c,e]:common)for(int i=0;i<e;i++)inverses.emplace_back(inv(c),p);
        int N=orders;
#ifdef CF4_BUBBLE_PREFIX
        // Every output z has B*z = sum(f_i*w_i) for deg f_i <= F.
        // Hence D*B*z has no terms from L+F on, modulo x^orders.
        Prefix local;
        auto& result=packed?*packed:local;
        auto& tail=result.denominator;
        int F=0;
        for(auto& layer:batches)for(auto& b:layer)
            F=std::max(F,int(b.part->coeff.size())-1);
        result.width=N=n<20?orders:prefix(weights,F,tail,orders,p);
        if(N<orders)for(auto s:inverses){
            if(int(tail.size())<orders)tail.push_back(0);
            for(int j=int(tail.size())-1;j>0;j--)tail[j]=sum(tail[j],mul(tail[j-1],s.c));
        }
#endif
        Layer current,next;
        for(int h=degree;h>=0;h--){
            for(auto& batch:batches[h]){
                const auto& shift=*batch.offsets;
                auto& f=batch.part->coeff;
                for(auto& row:*batch.rows){
                    Key key=row.key;
                    for(int i=0;i<m;i++)key.base[i]=narrow(key.base[i]+shift.base[i]);
                    if(child&&!child->active[child->mask(key.base)])continue;
                    int len=h-batch.part->depth;
                    for(int i=0;i<batch.part->depth;i++)len=insert(key,len,shift.pending[i]);
                    product(current.get(key,N),row.w,row.scale,f,N);
                }
            }
            // Large Horner layers issue random updates to short series, almost
            // all with scale +/-1. Find destinations ahead of arithmetic,
            // then execute in the original order so a fresh slot can be
            // assigned by its first update without first clearing it.
            struct Update {Key key;const int* src;const Term* term;int* dst;size_t pos;bool fresh;};
            constexpr int block=64;
            Update ops[block];
            int used=0;
            const bool batch=h&&n>=20&&N>=16&&current.keys.size()>=1024;
            auto flush=[&](){
                if(!used)return;
                if(!next.ids.empty()){
                    for(int i=0;i<used;i++){
                        auto& op=ops[i];
                        op.pos=op.key.hash()&(next.ids.size()-1);
                        __builtin_prefetch(&next.ids[op.pos]);
                    }
                    for(int i=0;i<used;i++)if(int id=next.ids[ops[i].pos])
                        __builtin_prefetch(&next.keys[id-1]);
                }
                for(int i=0;i<used;i++){
                    auto& op=ops[i];
                    size_t size=next.keys.size();
                    op.dst=next.get(op.key,N,false);
                    op.fresh=next.keys.size()!=size;
                    // Coefficient pages keep stable addresses during insertions.
                    if(!op.fresh)for(int j=0;j<N;j+=16)__builtin_prefetch(op.dst+j,1,1);
                }
                for(int i=0;i<used;i++){
                    auto& op=ops[i];
                    auto s=op.term->s;
                    int* dst=op.dst;
                    const int* src=op.src;
                    if(!op.fresh)scaled(dst,src,s,N);
                    else if(s.c==1)std::copy_n(src,N,dst);
                    else if(s.c==unsigned(p-1))for(int k=0;k<N;k++)dst[k]=src[k]?p-src[k]:0;
                    else for(int k=0;k<N;k++)dst[k]=s(src[k],p);
                }
                used=0;
            };
            static_assert(Layer::B%lanes==0);
            int blocked=(!h&&N>=16&&inverses.size()>=2)?current.keys.size()/lanes*lanes:0;
            for(int j=0;j<int(current.keys.size());j++){
                if(j<blocked&&j%lanes==0)divide_block(current.ptr(j,N),inverses,N);
                int* t=current.ptr(j,N);
                if(std::all_of(t,t+N,[](int c){return !c;}))continue;
                auto key=current.keys[j];
                if(h){
                    int id=key.pending[h-1];key.pending[h-1]=0;
                    int required=child?child->required[child->mask(key.base)]:0;
                    for(auto& f:forms[id]){
                        if(f.j<m){
                            if((required>>f.j&1)&&key.base[f.j]==1)continue;
                            key.base[f.j]=narrow(key.base[f.j]-1);
                        }
                        if(batch){
                            auto& op=ops[used++];
                            op.key=key;op.src=t;op.term=&f;
                            if(used==block)flush();
                        }else scaled(next.get(key,N),t,f.s,N);
                        if(f.j<m)key.base[f.j]++;
                    }
                }else{
                    if(j>=blocked)for(auto s:inverses){
                        int last=0;
                        for(int i=0;i<N;i++){
                            int r=t[i]-last;
                            last=t[i]=s(r<0?r+p:r,p);
                        }
                    }
                    Index out{};
                    std::copy_n(key.base.begin(),m,out.begin());
#ifdef CF4_BUBBLE_PREFIX
                    int full[128];
                    if(!packed&&N<orders){local.restore(full,t,orders,p);t=full;}
#endif
                    emit(out,t);
                }
            }
            flush();
            current.clear();std::swap(current,next);
        }
    }
};
}
