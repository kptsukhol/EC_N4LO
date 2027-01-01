#pragma once
// One tensor bubble per config. The caller supplies the factor G(1+ka*eps,1+kb*eps).
#include "native.h"
#include <algorithm>
#include <istream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace cf4 {
class Bubble {
    friend class BubbleSeries;
    using Key=uint64_t;
    using I=int64_t;
    using Form=std::vector<std::pair<Key,int>>;
    struct Hash {
        size_t operator()(Key n) const {
            n^=n>>30; n*=0xbf58476d1ce4e5b9ULL;
            n^=n>>27; n*=0x94d049bb133111ebULL;
            return n^(n>>31);
        }
    };
    template<class T> using Map=std::unordered_map<Key,T,Hash>;
    int p,n,m,x,y,qslot,ka,kb;
    Key qpow;
    int direct[21]{},A[21]{};
    int z[6],half;
    Form W[21],L[21],pairing[21][21];
    // Lower monomials use four bits per slot. Upper eight bits encode
    // (r = extracted u^2, n = linear u, k = pairs among n) up to degree 12.
    static constexpr int max_degree=12;
    static constexpr Key low=(Key(1)<<56)-1;
    struct Tag {int r,n,k;};
    struct Codes {
        Tag which[256]{};
        uint8_t idx[13][13][7]{};
        Key next[256][3]{};
        Codes() {
            int j=0;
            for(int r=0;r<=max_degree;r++)
                for(int h=0;h<=max_degree-r;h++)
                    for(int k=0;k<=h/2;k++){
                        idx[r][h][k]=j;
                        which[j++]={r,h,k};
                    }
            for(int t=0;t<j;t++){
                auto [r,h,k]=which[t];
                if(r+h<max_degree){
                    next[t][0]=Key(idx[r+1][h][k])<<56;
                    next[t][1]=Key(idx[r][h+1][k])<<56;
                }
                if(r+h+2<=max_degree)
                    next[t][2]=Key(idx[r][h+2][k+1])<<56;
            }
        }
    };
    static const Codes& tags(){ static const Codes c;return c; }
    struct Moments {
        int rc[256];
        Map<Form> images;
        Moments(){std::fill_n(rc,256,-1);}
    };
    Map<Moments> moments;
    Map<Form> polys;
    int norm(I a) const { a%=p;return a<0?a+p:a; }
    int mul(int a,int b) const {return I(a)*b%p;}
    int inv(int a) const {
        if(!a)throw std::domain_error("bubble pole: choose another prime/d");
        int r=1;
        for(int i=p-2;i;i>>=1,a=mul(a,a))if(i&1)r=mul(r,a);
        return r;
    }
    void add(int& a,int b) const { I v=I(a)+b; a=v<p?v:v-p; }
    static std::array<int,6> shifts(int a,int b,int h,int k){
        return {a+b-2-k,1-b+k,1-a+h-k,a-1,b-1,2-a-b+h};
    }
    int rc(int a,int b,int h,int k) const {
        // Ratio of the tensor gamma factors to the scalar bubble at
        // integer parts (1,1). See bubbles_all/bi_core.py:rc_exact.
        if((ka==0&&a<=0)||(kb==0&&b<=0))return 0;
        int up=1,dn=1;
        auto powers=shifts(a,b,h,k);
        for(int j=0;j<6;j++){
            int e=powers[j];
            int& factor=((j<3)==(e>0))?up:dn;
            for(int i=std::min(e,0);i<std::max(e,0);i++)
                factor=mul(factor,norm(I(z[j])+i));
        }
        for(int i=0;i<k;i++)up=mul(up,half);
        return mul(up,inv(dn));
    }
    static void squeeze(Form& dest,const Map<int>& sum){
        dest.reserve(sum.size());
        for(auto [key,c]:sum)if(c)dest.emplace_back(key,c);
    }

    // F_i = A_i u^2 + 2 u.v_i + W_i. For each u.v choose either
    // Q.v or an unordered Wick partner. Each extracted u^2 and each
    // pair restores one factor of Q^2 in the lower numerator.
    const Form& polynomial(Key seq){
        auto [it,inserted]=polys.try_emplace(seq);
        auto& dest=it->second;
        if(!inserted)return dest;
        if(!seq){
            dest.emplace_back(0,1);
            return dest;
        }
        Map<int> sum;
        int i=int(seq&31)-1;
        Key tail=seq>>5;
        const auto& code=tags();
        for(auto [key,c]:polynomial(tail)){
            auto tag=key>>56;
            for(auto [f,w]:W[i]) add(sum[key+f],mul(c,w));
            if(A[i])add(sum[(key&low)+qpow+code.next[tag][0]],mul(c,A[i]));
            for(auto [f,w]:L[i])
                add(sum[(key&low)+f+code.next[tag][1]],mul(c,w));
        }
        for(Key rest=tail,shift=0;rest;){
            int j=int(rest&31)-1;
            int count=0;
            Key mask=(Key(1)<<shift)-1;
            Key smaller=(tail&mask)|((tail>>5)&~mask);
            do {++count;rest>>=5;shift+=5;} while((rest&31)==Key(j+1));
            const auto& pair=pairing[std::max(i,j)][std::min(i,j)];
            if(pair.empty())continue;
            for(auto [key,c]:polynomial(smaller)){
                auto base=(key&low)+qpow+code.next[key>>56][2];
                int t=mul(c,count);
                for(auto [f,w]:pair)add(sum[base+f],mul(t,w));
            }
        }
        squeeze(dest,sum);
        return dest;
    }

    const Form& integrated(int a,int b,Key seq){
        auto& memo=moments[(Key(a+128)<<8)|Key(b+128)];
        auto [it,inserted]=memo.images.try_emplace(seq);
        auto& dest=it->second;
        if(!inserted)return dest;
        Map<int> sum;
        for(auto [key,c]:polynomial(seq)){
            int t=key>>56;
            int& factor=memo.rc[t];
            if(factor<0){
                auto [r,h,k]=tags().which[t];
                factor=rc(a-r,b,h,k);
            }
            if(factor)add(sum[key&low],mul(c,factor));
        }
        squeeze(dest,sum);
        return dest;
    }

    static int8_t narrow(int n){
        if(n < -128 || n > 127)throw std::overflow_error("bubble output index");
        return int8_t(n);
    }
    // A five-loop carpet carries one dependent t² coordinate, inserted
    // before the six ISPs. Keep the input rows at their native width.
    int power(const Index& nu,int i) const {
        if(n!=21)return nu[i];
        if(i!=x)return nu[i-(i>x)];
        int a=12;
        for(auto v:nu)a-=v;
        if(a < -128 || a>127)throw std::overflow_error("carpet exponent");
        return a;
    }
    Key encode(const Index& nu,int* base) const {
        if(n<20&&std::any_of(nu.begin()+n,nu.end(),[](int v){return v!=0;}))
            throw std::invalid_argument("invalid bubble padding");
        if(qslot>=0)base[qslot]=power(nu,x)+power(nu,y)-2;
        int degree=0;
        Key seq=0;
        for(int i=0;i<n;i++){
            if(i==x||i==y)continue;
            int exponent=power(nu,i);
            if(!exponent)continue;
            if(direct[i]>=0)base[direct[i]]+=exponent;
            else if(direct[i]==-1){
                if(exponent>0)throw std::invalid_argument("bubble positive numerator");
                degree-=exponent;
                if(degree>max_degree)throw std::overflow_error("bubble numerator degree >12");
                for(int j=0;j<-exponent;j++)seq=(seq<<5)|Key(i+1);
            }
        }
        return seq;
    }
    Index output(const int* base,Key powers) const {
        Index out{};
        for(int j=0;j<m;j++)
            out[j]=narrow(base[j]-int((powers>>(4*j))&15));
        return out;
    }

public:
    Bubble(std::istream& config,int prime,int d):p(prime){
        int dyn;
        if(!(config>>n>>m>>x>>y>>qslot>>ka>>kb>>dyn)||
           n>21||(n==21&&(x!=14||ka!=-6||qslot!=-2))||m>14||m<1||x<0||y<0||x>=n||y>=n||x==y||
           qslot>=m||dyn>n||p<=2)throw std::runtime_error("invalid bubble config");
        half=inv(2);
        int h=mul(norm(d),half),eps=norm(2-h);
        z[3]=norm(1+I(ka)*eps);
        z[4]=norm(1+I(kb)*eps);
        z[0]=norm(I(z[3])+z[4]-h);
        z[1]=norm(h-z[4]);
        z[2]=norm(h-z[3]);
        z[5]=norm(I(d)-z[3]-z[4]);
        qpow=qslot<0?0:Key(1)<<(4*qslot);
        for(int i=0;i<n;i++){
            if(!(config>>direct[i])||direct[i]<-2||direct[i]>=m)
                throw std::runtime_error("invalid bubble spectator");
        }
        auto rational=[&](){
            I num,den;
            if(!(config>>num>>den))throw std::runtime_error("bubble rational");
            return den==1?norm(num):mul(norm(num),inv(norm(den)));
        };
        auto form=[&](Form& f){
            int count,slot;
            if(!(config>>count))throw std::runtime_error("bubble form");
            for(int i=0;i<count;i++){
                if(!(config>>slot)||slot>m||slot<0)throw std::runtime_error("bubble slot");
                int c=rational();
                if(c)f.emplace_back(slot==m?0:Key(1)<<(4*slot),c);
            }
        };
        int ids[21];
        for(int h=0;h<dyn;h++){
            int i;
            if(!(config>>i)||i<0||i>=n)throw std::runtime_error("bubble dynamic slot");
            ids[h]=i;
            A[i]=rational(); form(W[i]); form(L[i]);
        }
        for(int h=0;h<dyn;h++)for(int j=0;j<=h;j++)
            form(pairing[ids[h]][ids[j]]);
    }

    template<class Emit>
    void reduce(const std::vector<Weight>& input,Emit emit){
        for(const auto& w:input){
            auto& nu=w.n;
            if(!w.c)continue;
            if(w.c<0||w.c>=p)throw std::invalid_argument("invalid weight");
            int base[14]{};
            auto seq=encode(nu,base);
            for(auto [powers,c]:integrated(power(nu,x),power(nu,y),seq))
                emit(output(base,powers),mul(c,w.c));
        }
    }
};
}
