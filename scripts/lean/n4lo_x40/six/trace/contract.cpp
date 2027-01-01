// Collect FORM Wick products and multiply their six linear forms in s_ij.
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using I=int64_t;
using Coef=array<I,5>;
using Letter=array<unsigned,12>;
struct Match { Letter m; U a,b; int sign; };
struct Order { U a,b; int weight,power; };

string polynomial(istream& in){
    string s;
    if(!getline(in,s,';'))return "";
    s.erase(remove_if(s.begin(),s.end(),[](char c){return isspace(c)||c=='\\';}),s.end());
    return s;
}
int coef(const char*&p){
    int sign=1;
    if(*p=='-'){sign=-1;++p;}else if(*p=='+')++p;
    if(!isdigit(*p))return sign;
    int n=0;
    while(isdigit(*p)) n=n*10+*p++-'0';
    assert(*p=='*');++p;
    return sign*n;
}
int indexof(const char*&p,char c) {
    assert(*p==c);++p; assert(isdigit(*p));
    int n=*p++-'0';
    if(isdigit(*p))n=n*10+*p++-'0';
    assert(n<12);return n;
}
vector<Match> matches(istream &in){
    string s=polynomial(in); const char*p=s.c_str();
    vector<Match> out;
    while(*p){
        Match r{};
        r.sign=coef(p);assert(abs(r.sign)==4);
        for(int j=0;j<12;j+=2){
            if(j){assert(*p=='*');++p;}
            unsigned a=r.m[j]=indexof(p,'v');
            assert(*p=='.');++p;
            unsigned b=r.m[j+1]=indexof(p,'v');
            assert(a<b);
            int k=b*(b-1)/2+a;
            (k<64?r.a:r.b)|=U(1)<<(k%64);
        }
        out.push_back(r);
    }
    assert(out.size()==10395);
    return out;
}
vector<Order> orders(const string &s){
    vector<Order> out; const char*p=s.c_str();
    while(*p) {
        Order w{}; w.weight=coef(p);
        assert(p[0]=='T'&&p[1]=='(');p+=2;
        unsigned seen=0;
        // Swapping two slots reverses the Wick signature except when
        // the slots themselves are paired, for which the dot is symmetric.
        for(int j=0;j<12;j++){
            int x=indexof(p,'t');
            assert(*p==(j<11?',':')'));++p;
            assert(!(seen&(1u<<x)));
            for(int y=x+1;y<12;y++)if(seen&(1u<<y)){
                w.weight=-w.weight; int k=y*(y-1)/2+x;
                (k<64?w.a:w.b)|=U(1)<<(k%64);
            }
            seen|=1u<<x;
        }
        if(*p=='*'){
            ++p;assert(*p=='d');++p;
            w.power=1;
            if(*p=='^'){++p;w.power=*p++-'0';assert(w.power>=2&&w.power<=4);}
        }
        out.push_back(w);
    }
    return out;
}
#ifdef VRRR
constexpr int npairs=16;
#else
constexpr int npairs=15;
#endif
struct Dot { int len=0; U terms[2*npairs]; };
Dot dots[64][64];
string pairs[npairs];
void init(){
    int k=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++,k++){
        pairs[k]="s"+to_string(i+1)+to_string(j+1);
#ifdef VRRR
        if(j==5)pairs[k]="t"+to_string(i+1);
#endif
        for(unsigned u=1;u<64;u++)for(unsigned v=1;v<64;v++){
            Dot &d=dots[u][v];
            if((u>>i & v>>j & 1))d.terms[d.len++]=U(1)<<(3*k);
            if((u>>j & v>>i & 1))d.terms[d.len++]=U(1)<<(3*k);
        }
    }
#ifdef VRRR
    // The loop square contributes 2*l.l in the common 2*dot convention.
    pairs[k]="u";
    for(unsigned u=32;u<64;u++)for(unsigned v=32;v<64;v++){
        Dot &d=dots[u][v];
        d.terms[d.len++]=U(1)<<(3*k);
        d.terms[d.len++]=U(1)<<(3*k);
    }
#endif
}
constexpr int NH=1<<17;
struct Entry { U key; Coef c; };
Entry table[NH];
vector<int> filled;
inline void add(U b,const Coef &v) {
    unsigned h=(b*11400714819323198485ULL)>>(64-17);
    while(table[h].key && table[h].key!=b)h=(h+1)&(NH-1);
    Entry &e=table[h];
    if(!e.key){e.key=b;filled.push_back(h);}
    for(int i=0;i<5;i++)e.c[i]+=v[i];
}
template<int N> inline void product(const Dot** a,U k,const Coef &v) {
    if constexpr(N==0) add(k,v);
    else{
        const Dot &d=*a[N-1];
        for(int j=0;j<d.len;j++) product<N-1>(a,k+d.terms[j],v);
    }
}
int main(){
    init();
    ifstream wick("wick"),ord("orders"),src("source");
    assert(wick&&ord&&src);
    auto m=matches(wick);
    vector<vector<Order>> patterns;
    for(;;){
        auto s=polynomial(ord);if(s.empty())break;
        patterns.push_back(orders(s));
    }
    string key;int n;int groups=0;
    while(src>>key>>n){
        for(int i=0;i<n;i++){
            Letter v;
            int id,scale;src>>id>>scale;
            for(auto &j:v){src>>j;assert(j>0&&j<64);}
            for(const auto &r:m){
                const Dot* a[6];
                bool zero=false;
                for(int k=0;k<6;k++){
                    const auto *d=&dots[v[r.m[2*k]]][v[r.m[2*k+1]]];
                    if(!d->len){zero=true;break;}
                    a[k]=d;
                }
                if(zero)continue;
                Coef c{};
                for(const auto &w:patterns.at(id)){
                    int sign=__builtin_parityll((w.a&r.a)^(w.b&r.b));
                    c[w.power]+=sign?-w.weight:w.weight;
                }
                if(c==Coef{})continue;
                for(auto &j:c)j*=r.sign*scale;
                product<6>(a,0,c);
            }
        }
        cout<<key<<" ";
        bool first=true;
        for(int h:filled){
            Entry &e=table[h];
            for(int i=0;i<5;i++)if(e.c[i]){
                I c=e.c[i];assert(c%4==0); I divisor=gcd(c,I(64));
                if(!first&&c>0)cout<<'+';
                cout<<c/divisor;
                if(divisor<64)cout<<'/'<<(64/divisor);
                if(i)cout<<"*d^"<<i;
                for(int j=0;j<npairs;j++)if(int n=(e.key>>(j*3))&7){
                    cout<<'*'<<pairs[j];if(n>1)cout<<'^'<<n;
                }
                first=false;
            }
            e={};
        }
        if(first)cout<<'0';
        cout<<"\n";filled.clear();groups++;
    }
    cerr<<"groups "<<groups<<" patterns "<<patterns.size()<<" seconds "<<double(clock())/CLOCKS_PER_SEC<<"\n";
}
