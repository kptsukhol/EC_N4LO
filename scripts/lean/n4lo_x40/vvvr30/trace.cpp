// Dimensionally continued Clifford trace in an ordered basis of pair products.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using I = int64_t;
using U = uint64_t;
using Poly = unordered_map<U,I>;
const int vectors = 14;
struct Word { vector<int> s; };
int dot(int a,int b) {return min(a,b)*16+max(a,b);}
U pack(const int *ds,int degree) {
    U key=degree;
    for (int j=5;j>=0;--j) key=(key<<8)|ds[j];
    return key;
}
int ds[6];
void spin(const vector<int>& w,int deg,I c,Poly& pol) {
    // Lorentz indices 14..17. Pick their shortest cyclic contraction.
    int best=100,first=-1,seen[4]={-1,-1,-1,-1};
    int n=w.size();
    for(int i=0;i<n;i++) if(w[i]>=vectors) {
        int& j=seen[w[i]-vectors];
        if(j<0) j=i;
        else {
            if(i-j<best) best=i-j,first=j;
            if(n+j-i<best) best=n+j-i,first=i;
        }
    }
    if(first>=0) {
        vector<int> b;
        for(int h=1;h<n;h++) if(h!=best) b.push_back(w[(first+h)%n]);
        int r=best-1;
        spin(b,deg+1,(r&1)?-c:c,pol);
        // gamma^mu B1 ... Br gamma_mu, moving the last gamma to the left.
        for(int j=r-1;j>=0;--j){
            rotate(b.begin(),b.begin()+j,b.begin()+j+1);
            spin(b,deg,((r-1-j)&1)?-2*c:2*c,pol);
            rotate(b.begin(),b.begin()+1,b.begin()+j+1);
        }
        return;
    }
    // Wick pairings of the remaining slashes, trace(1)=4 supplied externally.
    auto pairs=[&](auto&& self,unsigned mask,int s,int t)->void {
        if(!mask){
            int v[6];copy_n(ds,6,v);sort(v,v+6);
            pol[pack(v,deg)]+=s*c;
            return;
        }
        int i=__builtin_ctz(mask);
        mask^=1u<<i;
        for(unsigned h=mask;h;h&=h-1,s=-s){
            int j=__builtin_ctz(h);
            if(w[i]==w[j]&&w[i]<3) continue;
            ds[t]=dot(w[i],w[j]);
            self(self,mask^(1u<<j),s,t+1);
        }
    };
    assert(n==12);
    pairs(pairs,4095,1,0);
}
void replaceVector(Poly& pol,int slot,const vector<int>& v){
    Poly next;
    next.reserve(2*pol.size()+1);
    for(auto [key,c]:pol)if(c) {
        int rest[6],n=0,q=-1;
        for(int j=0;j<6;j++){
            int t=(key>>(8*j))&255,a=t>>4,b=t&15;
            if(slot==a||slot==b)q=a+b-slot;
            else rest[n++]=t;
        }
        assert(n==5&&q!=-1);
        for(int a=0;a<6;a++) if(v[a]&&!(a==q&&a<3)){
            int val=dot(a,q);
            int i=5;
            for(;i>0&&rest[i-1]>val;--i)rest[i]=rest[i-1];
            rest[i]=val;
            next[pack(rest,key>>48)]+=v[a]*c;
            for(;i<5;++i)rest[i]=rest[i+1];
        }
    }
    pol.swap(next);
}
int main() {
    string word,tree;
    int tag;
    while(cin>>word>>tree>>tag) {
        vector<vector<int>> props(8,vector<int>(6));
        vector<int> order;
        for(int i=0;i<8;i++){
            for(int& x:props[i])cin>>x;
            order.push_back(i);
        }
        stable_sort(order.begin(),order.end(),[&](int i,int j){
            return count(props[i].begin(),props[i].end(),0)>count(props[j].begin(),props[j].end(),0);
        });
        auto idx=[tag](char x){
            return x=='J'?tag-1:x=='G'?17:14+x-'A';
        };
        vector<int> w{0};
        for(int i=0;i<8;i++){
            w.push_back(idx(word[i]));
            if(i<7)w.push_back(6+i);
        }
        w.insert(w.end(),{1,idx(tree[1]),13,idx(tree[0])});
        Poly pol;
        spin(w,0,-4,pol);
        for(int j:order)replaceVector(pol,6+j,props[j]);
        vector<pair<uint32_t,int32_t>> out;
        for(auto [key,c]:pol)if(c){
            // 21 symmetric scalar products with null squares omitted.
            uint32_t id=key>>48;
            int n=0;
            for(int j=5;j>=0;j--){
                int t=(key>>(8*j))&255,a=t>>4,b=t&15;
                assert(a<=b&&b<6);
                n+=(a==b);
                int k=b*(b+1)/2+a-min(b,3);
                assert(k>=0&&k<18);
                id=id*18+k;
            }
            I val=c*(1<<n);
            assert(val==int32_t(val));
            out.emplace_back(id,val);
        }
        sort(out.begin(),out.end());
        uint32_t size=out.size();
        cout.write((char*)&size,4);
        for(auto [k,v]:out){cout.write((char*)&k,4);cout.write((char*)&v,4);}
    }
}
