// Share the 12-slot Wick pairings, FORM parser, and sparse degree-six accumulator.
#define main six_body_unused
#include "../six/trace/contract.cpp"
#undef main
#include <map>

using Momentum=array<int,6>;
using Factor=pair<U,int>;
using Product=vector<Factor>;

Product bilinear(const Momentum &u,const Momentum &v) {
    Product p;
    for(int i=0,k=0;i<6;i++)for(int j=i;j<6;j++){
        if(i==j&&i<4)continue;
        int c=u[i]*v[j]+u[j]*v[i]; // 2 u.v in (2 pi.pj,k²,l²)
        if(c)p.emplace_back(U(1)<<(3*k),c);
        k++;
    }
    return p;
}
template<int N> inline void multiply(const Product** a,U k,const Coef &v,I scale) {
    if constexpr(N==0){
        Coef w=v;
        for(auto &e:w)e*=scale;
        add(k,w);
    }else for(auto [key,c]:*a[N-1])multiply<N-1>(a,k+key,v,scale*c);
}
int main(){
    ifstream wick("wick"),ord("orders"),src("source");
    assert(wick&&ord&&src);
    auto m=matches(wick);
    vector<vector<Order>> patterns;
    for(;;){
        auto s=polynomial(ord);if(s.empty())break;
        patterns.push_back(orders(s));
    }
    const string names[]={"s12","s13","s14","t1","w1","s23","s24","t2","w2",
                          "s34","t3","w3","t4","w4","u","z","v"};
    string key;int n;
    while(src>>key>>n){
        for(int i=0;i<n;i++){
            int id,scale;src>>id>>scale;
            Momentum v[12];
            Product dot[12][12];
            for(auto &a:v)for(int &b:a)src>>b;
            assert(src);
            for(int j=0;j<12;j++)for(int k=j+1;k<12;k++)dot[j][k]=bilinear(v[j],v[k]);
            for(const auto &r:m){
                const Product* a[6];
                bool zero=false;
                for(int k=0;k<6;k++){
                    a[k]=&dot[r.m[2*k]][r.m[2*k+1]];
                    if(a[k]->empty()){zero=true;break;}
                }
                if(zero)continue;
                Coef c{};
                for(const auto &w:patterns.at(id)){
                    int sign=__builtin_parityll((w.a&r.a)^(w.b&r.b));
                    c[w.power]+=sign?-w.weight:w.weight;
                }
                if(c==Coef{})continue;
                multiply<6>(a,0,c,r.sign*scale);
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
                for(int j=0;j<17;j++)if(int n=(e.key>>(j*3))&7){
                    cout<<'*'<<names[j];if(n>1)cout<<'^'<<n;
                }
                first=false;
            }
            e={};
        }
        if(first)cout<<'0';
        cout<<"\n";filled.clear();
    }
}
