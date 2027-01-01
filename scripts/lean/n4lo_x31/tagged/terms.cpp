// Stream the Zenodo 15079434 Mathematica subset as exact rational monomials.
// Each monomial is prod (x-a)^p_a G[word,x] prod Mzv[z], a = 0,1,-1,2,-2.
#include <array>
#include <cstring>
#include <gmpxx.h>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <source_location>
#include <vector>
using namespace std;
struct Term {
    mpq_class c=1;
    array<int,5> p{};
    string w,z;
};
using Poly=vector<Term>;
static void check(bool ok, source_location loc=source_location::current()) { if(!ok) throw runtime_error("unexpected table grammar at terms.cpp line "+to_string(loc.line())); }
static Poly mul(const Poly& a, const Poly& b) {
    Poly result;
    for(const auto& x:a) for(const auto& y:b) {
        check(x.w.empty() || y.w.empty());
        auto t=x;
        t.c*=y.c;
        for(int i=0;i<5;++i) t.p[i]+=y.p[i];
        t.w+=y.w;
        t.z+=y.z;
        result.emplace_back(move(t));
    }
    return result;
}
struct Parser {
    const char* p;
    bool take(const char* k) {
        while(*p==' ') ++p;
        if(strncmp(p,k,strlen(k))) return false;
        p+=strlen(k);return true;
    }
    string digits() {
        auto a=p;
        while(isdigit(*p)) ++p;
        check(p!=a);return {a,p};
    }
    Poly factor() {
        Poly v(1);
        if(take("x")) v[0].p[0]=1;
        else if(take("Log[2]")) v[0].z="gb";
        else if(take("(-1 + x)")) v[0].p[1]=1;
        else if(take("(1 + x)")) v[0].p[2]=1;
        else if(take("(-2 + x)")) v[0].p[3]=1;
        else if(take("(2 + x)")) v[0].p[4]=1;
        else if(take("(")) {v=sum();check(take(")"));}
        else if(take("G[")) {
            do {
                int sign=take("-")?-1:1;
                int a=sign*stoi(digits());
                if(take("]")){check(a==1);v[0].z="g"+v[0].w;v[0].w.clear();break;}
                check(abs(a)<=2);v[0].w+=char('c'+a);check(take(","));
            } while(!take("x]"));
        } else if(take("Mzv[")) {
            v[0].z="z";
            do {
                bool minus=take("-");
                string d=digits();
                check(d.size()==1);
                v[0].z+=(minus?"m":"")+d;
            } while(take(","));
            check(take("]"));
        } else v[0].c=mpq_class(digits());
        if(take("^")) {
            bool negative=take("(-");int n=stoi(digits());if(negative)check(take(")"));check(n>=1 && n<100 && (!negative || v.size()==1));
            if(negative){check(v[0].w.empty() && v[0].z.empty()); v[0].c=1/v[0].c;for(auto& a:v[0].p) a=-a;}
            Poly base=v;
            while(--n) v=mul(v,base);
        }
        return v;
    }
    Poly sum() {
        Poly result;
        do {
            bool minus=take("-");
            Poly v=factor();
            while(true) {
                if(take("*")) v=mul(v,factor());
                else if(take("/")) {
                    Poly den=factor();
                    check(den.size()==1 && den[0].w.empty() && den[0].z.empty());
                    for(auto& t:v) {
                        t.c/=den[0].c;
                        for(int i=0;i<5;++i) t.p[i]-=den[0].p[i];
                    }
                } else break;
            }
            for(auto& t:v) {
                if(minus) t.c=-t.c;
                result.emplace_back(move(t));
            }
        } while(take("+") || *p=='-');
        return result;
    }
};
int main(int argc,char** argv) {
    check(argc==4 || argc==5);
    vector<int> depths(694,-99);
    if(argc==5) {
        ifstream spec(argv[4]);
        int i,d;
        while(spec>>i>>d) depths.at(i)=d;
        check(spec.eof());
    }
    ios::sync_with_stdio(false);
    int row=0, n=0, loops=stoi(argv[1]), order=stoi(argv[2]);
    bool factored=stoi(argv[3]);
    string line;
    bool zero=false;
    while(getline(cin,line)) {
        if(line.starts_with(" {") || line.starts_with("{{")) {
            row++; n=0;
            if(argc==5 && depths.at(row)==-99) continue;
            for(size_t i=0;(i=line.find("cut[",i))!=string::npos;i+=4)
                if(line[i-1]!='x') ++n;
            cout<<"# "<<row<<" "<<n<<" "<<line.substr(2,line.size()-3)<<'\n';
        } else if(n>=3 && line.starts_with("  {")) {
            zero=line.find("x^")==string::npos;
            cout<<"@ "<<line.substr(3,line.size()-4)<<'\n';
        }
        else if(n>=3) {
            Parser p{line.c_str()};
            check(p.take("SeriesData[ep, 0, {"));
            int lo,hi;
            check(sscanf(line.c_str()+line.rfind('}',line.rfind(']')),"}, %d, %d, 1]",&lo,&hi)==2);
            int end=(argc==5?depths[row]:loops+1-n+order)+factored;
            check(hi>end);
            for(int j=lo;j<=end;j++) {
                for(auto& t:p.sum()) {
                    if(!t.c || (factored && !zero && t.p[0]>0 && t.p[1]>=0)) continue;
                    cout<<j<<" "<<t.c.get_str();
                    for(auto a:t.p) cout<<" "<<a;
                    cout<<" "<<(t.w.empty()?"_":t.w)<<" "<<(t.z.empty()?"_":t.z)<<"\n";
                }
                if(p.take("}")) break;
                check(p.take(","));
            }
        }
    }
    check(row==(loops==4?693:19));
}
