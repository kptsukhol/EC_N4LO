// Reuse the six-body FORM Wick expansion, its reader and monomial collector.
// The dots here involve two signed, off-shell loop momenta.
#define main six_body_main
#include "../six/trace/contract.cpp"
#undef main

using Mom=array<int,6>;
struct Linear { int n=0; array<pair<U,int>,17> t; };
Linear scalar(const Mom &a,const Mom &b){
    Linear r;
    int index=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++,index++){
        int c=a[i]*b[j]+a[j]*b[i];
        if(c) r.t[r.n++]={U(1)<<(3*index),c};
    }
    for(int i=4;i<6;i++,index++){
        int c=2*a[i]*b[i];
        if(c) r.t[r.n++]={U(1)<<(3*index),c};
    }
    return r;
}
template<int N> inline void expand6(const Linear** a,U k,const Coef &v,I scale){
    if constexpr(N==0){
        Coef q;
        for(int i=0;i<5;i++)q[i]=v[i]*scale;
        add(k,q);
    } else {
        const auto &d=*a[N-1];
        for(int j=0;j<d.n;j++){
            auto [key,c]=d.t[j];
            expand6<N-1>(a,k+key,v,scale*c);
        }
    }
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
    string names[17]={"s12","s13","s14","t1","w1","s23","s24","t2","w2",
                      "s34","t3","w3","t4","w4","m","u","v"};
    string key;int n,groups=0;
    while(src>>key>>n){
        for(int i=0;i<n;i++){
            array<Mom,12> vs;
            int id,twice;src>>id>>twice;
            for(auto &v:vs)for(auto &j:v){src>>j;assert(src&&abs(j)<=2);}
            Linear pairings[12][12];
            for(int j=0;j<12;j++)for(int k=j+1;k<12;k++)pairings[j][k]=scalar(vs[j],vs[k]);
            for(const auto &r:m){
                const Linear* a[6];
                bool zero=false;
                for(int k=0;k<6;k++){
                    const auto *d=&pairings[r.m[2*k]][r.m[2*k+1]];
                    if(!d->n){zero=true;break;}
                    a[k]=d;
                }
                if(zero)continue;
                Coef c{};
                for(const auto &w:patterns.at(id)){
                    int sign=__builtin_parityll((w.a&r.a)^(w.b&r.b));
                    c[w.power]+=sign?-w.weight:w.weight;
                }
                if(c==Coef{})continue;
                // Expand the shortest sums first.
                for(int j=1;j<6;j++)for(int k=j;k>0&&a[k-1]->n<a[k]->n;k--)swap(a[k-1],a[k]);
                expand6<6>(a,0,c,r.sign*twice);
            }
        }
        // Each monomial has six factors in 17 variables, at most C(22,6) keys.
        assert(filled.size()<=74613);
        cout<<key<<" ";
        bool first=true;
        for(int h:filled){
            Entry &e=table[h];
            for(int i=0;i<5;i++)if(e.c[i]){
                I c=e.c[i];assert(c%4==0); I divisor=gcd(c,I(128));
                if(!first&&c>0)cout<<'+';
                cout<<c/divisor;
                if(divisor<128)cout<<'/'<<(128/divisor);
                if(i)cout<<"*d^"<<i;
                for(int j=0;j<17;j++)if(int n=(e.key>>(j*3))&7){
                    cout<<'*'<<names[j];if(n>1)cout<<'^'<<n;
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
