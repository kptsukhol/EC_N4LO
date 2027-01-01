// Clifford traces in d dimensions, followed by an exact ISP substitution.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <unordered_map>
#ifdef DIS_JET4
#include "../../n4lo_cf4/source/collect.h"
#include "../../n4lo_cf4/source/expand.h"
#endif
using namespace std;
using U=uint64_t;
using I=int64_t;
using SpinPoly=array<I,8>;
using Table=unordered_map<U,SpinPoly>;
constexpr U zero=0x88888888888888ULL;
struct Factor{U shift; int c;};
vector<Factor> dot[256];
int dim[12];
int id(int i,int j){return 1+12*min(i,j)+max(i,j);}
int pop(unsigned x){return __builtin_popcount(x);}
struct Part{ int blocks[6], n, c; };
vector<Part> partitions(int m,const int *mask){
    // For each crossing of two contracted chords the sign is 2 delta_ab - 1.
    // Expand by connected components of the equality constraints.
    map<array<int,6>,int> terms;
    array<int,6> a{};
    for(int i=0;i<m;i++) a[i]=1<<i;
    terms[a]=1;
    for(int i=0;i<m;i++)for(int j=0;j<i;j++)if(mask[i]>>j&1){
        auto next=terms;
        for(auto [key,c]:terms){
            next[key]-=2*c;
            auto b=key;
            int u=b[i],v=b[j];
            for(int& x:b)if(x==u||x==v)x=u|v;
            next[b]+=2*c;
        }
        terms.swap(next);
    }
    vector<Part> out;
    for(auto [b,c]:terms)if(c){
        Part p{}; p.c=c;
        for(int i=0;i<m;i++)if(__builtin_ctz(b[i])==i)p.blocks[p.n++]=b[i];
        out.push_back(p);
    }
    return out;
}

// A product of normalized spin traces. Wick pairs stay inside their own
// trace. Joined Lorentz indices transmit a metric between different traces.
// Slot labels stand for distinct vectors until the final substitution.
using Word = array<unsigned char,32>;
void wick(Word word,int n,int degree,int sign,U dots,Table& out){
    while(n && word[n-1]==25)--n;
    if(!n){
        assert(degree<=6);
        out[dots][degree]+=sign;
        return;
    }
    // Commute a repeated Lorentz index through the intervening gammas.
    // The final contraction gives (-1)^k d. Each anticommutator moves
    // its gamma to the end of the intervening word with factor +/-2.
    if(n>=10){
        int last[7]={},a=-1,b=n;
        for(int i=n-1;i>=0 && word[i]!=25;--i)if(word[i]>=16){
            int& j=last[word[i]-16];
            if(j && j-i<b-a){a=i;b=j;}
            j=i;
        }
        if(a>=0){
            Word r=word;
            copy(word.begin()+a+1,word.begin()+b,r.begin()+a);
            copy(word.begin()+b+1,word.begin()+n,r.begin()+b-1);
            wick(r,n-2,degree+1,((b-a-1)&1)?-sign:sign,dots,out);
            for(int i=a;i<b-1;i++,sign=-sign){
                Word t=r;
                rotate(t.begin()+i,t.begin()+i+1,t.begin()+b-1);
                wick(t,n-2,degree,2*sign,dots,out);
            }
            return;
        }
    }
    for(int i=n-2;i>=0&&word[i]!=25;i--,sign=-sign){
        Word rest=word;
        int x=word[i],y=word[n-1],d=degree;
        for(int j=i;j<n-2;j++)rest[j]=word[j+1];
        U key=dots;
        if(x<16&&y<16){
            int t=id(x,y);
            // Keep the packed vector pairs sorted for cancellation.
            int pos=0;
            while(((key>>pos)&255)>unsigned(t))pos+=8;
            U low=(U(1)<<pos)-1;
            key=((key&~low)<<8)|(U(t)<<pos)|(key&low);
        }else if(x==y)++d;
        else{
            if(x<16)swap(x,y);
            int j=0;
            while(j<n-2&&rest[j]!=x)++j;
            assert(j<n-2);
            rest[j]=y;
        }
        wick(rest,n-2,d,sign,key,out);
    }
}

void multiple(Word w,int len,Table& tab,const int* ds,int off,int c,int e){
    static unordered_map<string,Table> cache;
    int v[12],nv=0,degree=0,labels[7]={};
    for(int i=0;i<len;i++){
        int x=w[i];
        if(x==25){assert(degree>0&&!(degree&1));degree=0;continue;}
        ++degree;
        if(x<16){
            assert(x<12&&nv<12);
            v[nv]=x;w[i]=nv++;
        }else{assert(x<=22);++labels[x-16];}
    }
    assert(degree>0&&!(degree&1)&&!(nv&1)&&nv/2+off<=7);
    for(int x:labels)assert(!x||x==2);
    assert(count(labels,labels+7,2)<=6);
    auto [it,fresh]=cache.try_emplace(string((char*)w.data(),len));
    if(fresh)wick(w,len,0,1,0,it->second);
    for(const auto& [pairs,coeff]:it->second){
        int products[7],n=off;
        copy_n(ds,off,products);
        for(U key=pairs;key;key>>=8){
            int t=(key&255)-1;
            products[n++]=id(v[t/12],v[t%12]);
        }
        assert(n==off+nv/2);
        sort(products,products+n);
        U key=0;
        for(int i=0;i<n;i++)key=key*256+products[i];
        auto& p=tab[key];
        for(int k=0;k<7;k++){
            p[k]+=coeff[k]*c;
            p[k+1]+=coeff[k]*e;
        }
    }
}

struct Trace{
    int v[12],mask[12],pairmask[7],ds[7],m=0,n=0,off=0;
    vector<Part> parts;
    void pairs(unsigned left,int at,int sign,Table& tab,int c,int e){
        if(left){
            assert(at<6&&at+off<7);
            int i=__builtin_ctz(left);
            left^=1u<<i;
            for(unsigned y=left;y;y&=y-1,sign=-sign){
                int j=__builtin_ctz(y);
                ds[at+off]=id(v[i],v[j]);
                pairmask[at]=mask[i]^mask[j];
                pairs(left^(1u<<j),at+1,sign,tab,c,e);
            }
            return;
        }
        // Give each pair of slashes a distinct orthogonal component. For a
        // block of equal dummy indices k components flip the crossing parity.
        int hit[70]={};
        for(int i=0;i<at;i++){
            sign=(pop(pairmask[i])&1)?-sign:sign;
            for(int x=pairmask[i];x;x&=x-1) hit[__builtin_ctz(x)]|=1<<i;
        }
        for(int b=2;b<(1<<m);b++)if(b&(b-1)){
            int x=b&(b-1);
            hit[6+b]= ((x&(x-1))?hit[6+x]:hit[__builtin_ctz(x)])^hit[__builtin_ctz(b)];
        }
        int sum[7]={};
        for(auto& part:parts){
            int p[7]={part.c};
            for(int r=0;r<part.n;r++){
                int b=part.blocks[r];
                int f=-2*pop((b&(b-1))?hit[6+b]:hit[__builtin_ctz(b)]);
                p[r+1]=p[r];
                for(int k=r;k>0;k--)p[k]=p[k]*f+p[k-1];
                p[0]*=f;
            }
            for(int k=0;k<=part.n;k++)sum[k]+=p[k];
        }
        int order[7];
        for(int i=0;i<at+off;i++){
            int j=i;
            while(j>0 && order[j-1]>ds[i])order[j]=order[j-1],j--;
            order[j]=ds[i];
        }
        U key=0;
        for(int i=0;i<at+off;i++)key=key*256+order[i];
        SpinPoly& val=tab[key];
        for(int k=0;k<=m;k++){
            val[k]+=I(sign*c)*sum[k]; val[k+1]+=I(sign*e)*sum[k];
        }
    }
    void read(Table& tab,int c,int e){
        int count,x,y;
        cin>>off;assert(off>=0 && off<=7);
        for(int i=0;i<off;i++){cin>>x>>y; ds[i]=id(x,y);}
        cin>>count;
        Word word{};
        assert(count>0&&count<=int(word.size()));
        bool multi=false;
        for(int i=0;i<count;i++){
            cin>>x;
            assert(cin&&x>=0&&x<=25);
            word[i]=x;multi|=x==25;
        }
        if(multi){multiple(word,count,tab,ds,off,c,e);return;}
        int pos[7]={},open=0,cross[6]={};
        for(int i=0;i<count;i++){
            x=word[i];
            if(x<16){v[n]=x;mask[n++]=open;continue;}
            int& k=pos[x-16];
            if(!k){k=1<<m++; cross[m-1]=open;}
            else cross[__builtin_ctz(k)]^=open^k;
            open^=k;
        }
        assert(cin&&open==0&&m<=6&&n<=12&&n/2+off<=7);
        parts=partitions(m,cross);
        pairs((1u<<n)-1,0,1,tab,c,e);
    }
};

#ifdef DIS_JET4
// Collect common dot products before expanding in the JTJ scalar basis.
// expand pads to ten factors of 2 so the native normalization is 1024.
void weighted(const map<U,Table>& raw,const string& sectors,Collector& collector){
    Forms forms{};
    array<uint8_t,256> ids{};
    int count=0;
    for(int i=0;i<256;i++)if(!dot[i].empty()){
        assert(count<120);
        ids[i]=++count;
        for(auto t:dot[i])forms[count][t.shift?__builtin_ctzll(t.shift)/4:20]=t.c;
    }
    for(auto& [powers,tab]:raw){
        assert(!(powers>>56));
        array<int,14> den{};
        for(int k=0;k<14;k++)den[k]=8-int((powers>>(4*k))&15);
        vector<Product> products;
        for(auto& [key,p]:tab)if(p!=SpinPoly{}){
            Product term{};
            copy(p.begin(),p.end(),term.poly.begin());
            int n=0;
            for(U x=key;x;x>>=8){
                assert(ids[x&255]);
                term.dots.at(n++)=ids[x&255];
            }
            products.push_back(term);
        }
        expand(products,forms,den,false,[&](const auto& nu,const auto& coeff){
            unsigned sector=0;
            for(int k=0;k<14;k++)if(nu[k]>0)sector|=1<<k;
            if(sectors.at(sector)=='1')collector.add(nu,coeff);
        });
    }

}
#else
void substitute(Table& res,U powers,U key,const SpinPoly& p,I scale){
    if(!key){
        auto& r=res[powers];
        for(int i=0;i<8;i++)r[i]+=scale*p[i];
        return;
    }
    for(auto t:dot[key&255])substitute(res,powers+t.shift,key>>8,p,scale*t.c);
}
#endif

int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
#ifdef DIS_JET4
    assert(argc==4);
#else
    assert(argc==3);
#endif
    string sectors;
    ifstream mk(argv[2]);
    mk>>sectors;
    assert(!sectors.empty()&&sectors.back()=='1');
    ifstream f(argv[1]);
    int i,j,a,c,e,n;
    while(f>>i>>j){
        for(int k=0;k<15;k++){
            f>>c;assert(f);
            if(c){
                dot[id(i,j)].push_back({k?U(1)<<(4*k-4):0,c});
                if(i==j){assert(c==2);dim[i]=k;}
            }
        }
    }
    map<U,Table> raw;
#ifdef DIS_JET4
    Collector collector(argv[3],1u<<18);
    size_t entries=0;
#endif
    while(cin>>a>>c>>e>>n){
        U powers=zero|(U(a)<<60);
        for(int h=0;h<n;h++){
            cin>>i;
            assert(i==0||dim[i]);
            if(dim[i]){
                assert((powers>>(4*dim[i]-4))&15);
                powers-=U(1)<<(4*dim[i]-4);
            }
        }
        Trace t;
        auto& table=raw[powers];
#ifdef DIS_JET4
        entries-=table.size();
#endif
        t.read(table,c,e);
#ifdef DIS_JET4
        entries+=table.size();
        if(entries>=1500000){
            weighted(raw,sectors,collector);
            raw.clear();
            entries=0;
        }
#endif
    }
    assert(cin.eof());
    cerr<<"trace "<<double(clock())/CLOCKS_PER_SEC<<" s\n";
#ifdef DIS_JET4
    weighted(raw,sectors,collector);
    collector.finish();
    cout<<collector.output_rows<<"\n";
#else
    Table res;
    for(auto& [powers,tab]:raw)for(auto& [key,p]:tab)if(p!=SpinPoly{}){
        int ndot=0;
        for(U x=key;x;x>>=8){assert(!dot[x&255].empty()); ndot++;}
        substitute(res,powers,key,p,128>>ndot);
    }
    cerr<<"map "<<double(clock())/CLOCKS_PER_SEC<<" s, "<<res.size()<<" terms\n";
    for(auto& [powers,p]:res)if(p!=SpinPoly{}){
        unsigned sector=0;
        for(int k=0;k<14;k++)if(((powers>>(4*k))&15)<8)sector|=1<<k;
        if(sectors.at(sector)=='0')continue;
        SpinPoly ep{};
        for(int k=7;k>=0;k--){
            for(int j=7;j>0;j--)ep[j]=4*ep[j]-2*ep[j-1];
            ep[0]=p[k]+4*ep[0];
        }
        cout<<"+rat(";
        for(int k=0;k<8;k++)if(ep[k]){
            if(ep[k]>0)cout<<"+";
            cout<<ep[k];
            if(k>0)cout<<"*ep^"<<k;
        }
        cout<<",128)";
        if(powers>>60)cout<<"*lab";
        for(int k=1;k<=14;k++){
            int b=((powers>>(4*k-4))&15)-8;
            if(b)cout<<"*i"<<k<<"^"<<b;
        }
        cout<<"\n";
    }
#endif
    return 0;
}
