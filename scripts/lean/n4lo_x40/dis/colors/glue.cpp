// Directed JJ cuts -> compact.words input for spin.cpp. All momenta enter YM ports.
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error "This filter requires assertions"
#endif
using namespace std;
using I = int64_t;
using B = uint8_t;
constexpr int P=15, MU=23, NU=24, NEXT_TRACE=25;

I add(I a,I b){ I r; assert(!__builtin_add_overflow(a,b,&r)); return r; }
I mul(I a,I b){ I r; assert(!__builtin_mul_overflow(a,b,&r)); return r; }
int sign(int i){return i<0 ? -1 : 1;}

struct Hash {
    template<size_t N> size_t operator()(const array<B,N>& a) const {
        uint64_t h=0;
        for(size_t i=0;i<N;i+=8){
            uint64_t x=0;
            memcpy(&x,&a[i],min(N-i,size_t(8)));
            h=(h^x)*0x9e3779b97f4a7c15ULL;
            h^=h>>29;
        }
        return h;
    }
};

// At most 10 gamma slots plus scalar factors before adding the quark slashes.
// Entries 10 and 11 count scalar slots and independent closed metric loops.
using Kernel = array<B,12>;
// 4 length/label bytes, <=15 denominator indices, <=14 momentum and
// <=12 gamma-index entries, and one separator per additional trace.
using Word = array<B,56>;
unordered_map<Word,array<I,2>,Hash> output;

void flush_words(){
    for(auto& [word,coeff]:output){
        if(!coeff[0]&&!coeff[1]) continue;
        char line[240], *p=line;
        auto write=[&](int x){ p=to_chars(p,line+sizeof(line),x).ptr; *p++=' '; };
        write(word[0]);
        for(I x:coeff){
            assert(x>=-numeric_limits<int>::max() && x<=numeric_limits<int>::max());
            write(int(x));
        }
        int d=word[1], dot=word[d+2], n=word[d+3+2*dot];
        for(int i=1;i<4+d+2*dot+n;i++)write(word[i]);
        p[-1]='\n';
        cout.write(line,p-line);
    }
    output.clear();
    assert(cout);
}

// Unordered dot products, stored with the smaller momentum first.
void dots(B* x,int n){
    for(int i=0;i<n;i+=2){
        int a=min(x[i],x[i+1]), b=max(x[i],x[i+1]), j=i;
        while(j && (x[j-2]>a || (x[j-2]==a && x[j-1]>b))){
            x[j]=x[j-2]; x[j+1]=x[j-1]; j-=2;
        }
        x[j]=a; x[j+1]=b;
    }
}

struct Linear {
    int n=0, k[3]{}, c[3]{};
    void term(int id,int coeff){
        if(!coeff)return;
        for(int i=0;i<n;i++)if(k[i]==id){c[i]+=coeff;return;}
        assert(n<3); k[n]=id;c[n++]=coeff;
    }
};
struct Vertex {char type; int e[4];};
struct Insert {
    B slash[10]{}, den[15]{}, tail[2]{};
    int size=0, extra=0;
    I weight=1;
};

// Delta contractions join Lorentz slots on the two propagators. Completing
// a metric cycle produces a factor of d. Open paths have exactly two ends.
struct Links {
    int next[15], loops=0;
    int v[6]{}, n=0;
    Linear vec[6];
    Links(){iota(next,next+15,0);}
    int root(int e) const {
        e=abs(e);
        while(next[e]!=e)e=next[e];
        return e;
    }
    void join(int a,int b){
        a=root(a);b=root(b);
        if(a==b)loops++;
        else next[a]=b;
    }
    void attach(int e,const Linear& x){
        assert(n<6);
        v[n]=abs(e);vec[n++]=x;
    }
};

// Spin-one forward moments with an open quark on the current trace.
enum Mode { energy, bjorken, axial, ward };
Mode mode=energy;

struct Graph {
    int order,m,j,L,cut,nv;
    int cycles=1;
    bool split[10]{};
    int id[15]{}, shift[15]{}, edge[10]{};
    Vertex vertex[6]{};
    I weights[27]{};
    unordered_map<Kernel,I,Hash> polynomial;
    vector<Insert> inserts[3];

    void read(){
        cin>>m>>j>>L>>cut>>nv;
        assert(cin && order>=-4 && order<=4 && abs(order)>=(mode==energy?2:1) && 4<=m && m<=10 && j>0 && j<m);
        assert(L>=m && L<=14 && cut>=0 && cut<L && 0<=nv && nv<=6);
        // A negative order prefixes the edge table with the cycle count
        // and lengths. Vertex and edge numbers remain global, including j.
        if(order<0){
            order=-order;
            cin>>cycles;
            assert(cin && cycles>=1 && cycles<=m/2);
            int pos=0;
            for(int t=0;t<cycles;t++){
                int length;cin>>length;
                assert(cin && length>=2 && length<=m-pos);
                if(t)split[pos]=true;
                pos+=length;
            }
            assert(pos==m);
        }
        ++cut; // All edge references below are one-based.
        for(int e=1;e<=L;e++){
            cin>>id[e]>>shift[e];
            assert(cin && -12<=id[e] && id[e]<=12 && -2<=shift[e] && shift[e]<=2);
            assert((id[e]==0)==(e==cut) && (e!=cut || shift[e]==1));
        }
        int degree[15]{},ghost[15]{},nf=0,slots=1;
        for(int i=0;i<m;i++){
            cin>>edge[i];
            if(!i||i==j)assert(!edge[i]);
            else {assert(m<edge[i]&&edge[i]<=L);degree[edge[i]]++;}
        }
        for(int i=0;i<nv;i++){
            auto& a=vertex[i];
            cin>>a.type;
            assert(a.type=='G'||a.type=='F'||a.type=='C');
            bool four=a.type=='F';
            if(four){nf++;slots*=3;}
            for(int k=0;k<3+four;k++){
                int& e=a.e[k];cin>>e;
                assert(cin && -L<=e && e<=L && abs(e)>m);
                degree[abs(e)]++;
                if(a.type=='C'&&k<2){
                    assert((e>0)==(k==0));
                    ghost[abs(e)]++;
                }
            }
        }
        assert(L==3*order+2-nf && m+nv+nf==2*order+2 && slots<=27);
        for(int e=m+1;e<=L;e++)assert(degree[e]==2 && (ghost[e]==0||ghost[e]==2));
        for(int i=0;i<slots;i++){
            int weight;
            cin>>weight;
            assert(cin);
            weights[i]=weight;
        }
        // Ordered color slots multiply Y-Z, Z-X, X-Y, with the last quartic fastest.
        for(int stride=1;stride<slots;stride*=3)
            for(int i=0;i<slots;i++)if(i/stride%3==0){
                I x=weights[i],y=weights[i+stride],z=weights[i+2*stride];
                weights[i]=add(z,-y);weights[i+stride]=add(x,-z);weights[i+2*stride]=add(y,-x);
            }
    }
    void inward(Linear& x,int port,int factor=1)const{
        int e=abs(port), s=sign(port)*factor;
        if(id[e])x.term(abs(id[e])-1,s*sign(id[e]));
        x.term(P,shift[e]*s);
    }

    void vertices(int i,Links links,int slot){
        if(i==nv){
            if(weights[slot])contract(links,weights[slot]);
            return;
        }
        const auto& a=vertex[i];
        const int* e=a.e;
        if(a.type=='C'){
            Linear z;inward(z,e[0]);
            links.attach(e[2],z);
            vertices(i+1,links,slot);
            return;
        }
        for(int k=0;k<3;k++){
            Links next=links;
            if(a.type=='G'){
                Linear z;
                inward(z,e[k]);inward(z,e[(k+1)%3],-1);
                next.join(e[k],e[(k+1)%3]);
                next.attach(e[(k+2)%3],z);
                vertices(i+1,next,slot);
            }else{
                next.join(e[0],e[1+k]);
                next.join(e[1+(k+1)%3],e[1+(k+2)%3]);
                vertices(i+1,next,3*slot+k);
            }
        }
    }
    void contract(const Links& links,I weight){
        int first[15],pos[6]{}, index=16;
        fill(first,first+15,-1);
        Kernel k{};k[0]=MU;k[j]=NU;k[11]=links.loops;
        for(int i=1;i<m;i++)if(i!=j){
            int& r=first[links.root(edge[i])];
            if(r<0)r=i;
            else {k[r]=k[i]=index++;r=-1;}
        }
        for(int i=0;i<links.n;i++){
            int& r=first[links.root(links.v[i])];
            if(r<0){r=m+i;continue;}
            if(r<m)pos[i]=r;
            else{
                pos[r-m]=m+k[10]++;
                pos[i]=m+k[10]++;
            }
            r=-1;
        }
        assert(m+k[10]<=10 && index+links.loops<=21);
        for(int r:first)assert(r==-1);
        auto expand=[&](auto& self,int i,I w,int degree)->void{
            if(i==links.n){
                Kernel sorted=k;
                dots(&sorted[m],k[10]);
                I& c=polynomial[sorted]; c=add(c,w);
                return;
            }
            assert(i<6);
            const auto& z=links.vec[i];
            for(int t=0;t<z.n;t++)if(z.c[t]){
                int x=z.k[t],d=degree+(x==P),p=pos[i];
                if(d>2)continue;
                k[p]=x;
                self(self,i+1,mul(w,z.c[t]),d);
            }
        };
        expand(expand,0,weight,0);
    }

    // Expand each shifted denominator independently. Repeated insertions
    // on one line are terms of a geometric series, with no factorial.
    void insertions(){
        Insert base;
        // A cut fermion retains its slash(p) and its trace normalization.
        // All diagram signs and multiplicities are in the input weights.
        for(int t=0;t<cycles;t++)base.weight*=4;
        int c[12]{},square[12]{};
        for(int i=1;i<=L;i++)if(i!=cut){
            int k=abs(id[i])-1,w=-2*shift[i]*sign(id[i]);
            base.den[base.size++]=k;
            c[k]+=w;square[k]+=w*w;
        }
        auto save=[&](Insert a,int degree){
            sort(a.den,a.den+a.size);
            inserts[degree].push_back(a);
        };
        auto expand=[&](auto& self,Insert a,int i,int degree)->void{
            if(i<=m){
                if(id[i]){
                    auto b=a;b.slash[i-1]=abs(id[i])-1;
                    b.weight*=sign(id[i]);self(self,b,i+1,degree);
                }
                if(degree<2&&shift[i]){
                    a.slash[i-1]=P;
                    a.weight*=shift[i];self(self,a,i+1,degree+1);
                }
                return;
            }
            save(a,degree);
            if(degree==2)return;
            for(int k=0;k<12;k++)if(square[k]){
                auto b=a;b.den[b.size++]=b.tail[b.extra++]=k;
                if(c[k]){auto d=b;d.weight*=c[k];save(d,degree+1);}
                if(degree)continue;
                for(int l=k;l<12;l++){
                    int f=k==l?(c[k]*c[k]+square[k])/2:c[k]*c[l];
                    if(!f)continue;
                    auto d=b;d.den[d.size++]=d.tail[d.extra++]=l;
                    d.weight*=f;save(d,2);
                }
            }
        };
        expand(expand,base,1,0);
    }

    void project(const Kernel& k,const Insert& a,I weight)const{
        B trace[32],scalar[14];
        int n=0,nd=k[10],dummy=16;
        for(int i=0;i<m;i++){
            if(split[i])trace[n++]=NEXT_TRACE;
            trace[n++]=k[i];trace[n++]=a.slash[i];
            if(k[i]>=16 && k[i]<21)dummy=max(dummy,k[i]+1);
        }
        if(mode!=energy){
            assert(cut<=m && a.slash[cut-1]==P && nd==k[10]);
            assert(count(trace,trace+n,P)==1 && !count(k.begin(),k.begin()+m+k[10],P));
        }
        // A closed metric loop can multiply any trace, once per loop.
        assert(n+2*k[11]<=int(sizeof(trace)));
        for(int i=0;i<k[11];i++){
            trace[n++]=dummy;trace[n++]=dummy++;
        }
        copy_n(&k[m],nd,scalar);
        for(int i=0;i<a.extra;i++){scalar[nd++]=a.tail[i];scalar[nd++]=P;}
        for(int i=0;i<nd;i+=2)if(scalar[i]==P && scalar[i+1]==P)return;
        static constexpr int labels[][7]={
            {1,0,0,21,22,21,22},{1,0,0,21,22,22,21},{1,0,0,21,21,22,22},
            {-2,-1,0,21,21,0,0},{-1,0,1,21,21,22,22},{0,1,1,21,21,0,0}
        };
        if(mode!=energy){
            // Rows: coefficient, mu, target slash index, gamma(s) at nu.
            // B uses QQ-g. The 3-form is Q/ gamma_mu gamma_al
            // - Q_mu gamma_al + Q_al gamma_mu - g_mu,al Q/.
            static constexpr int rows[][6]={
                {1,0,0,0}, {-1,21,0,21},
                {1,22,21,0,22,21}, {-1,0,21,21}, {1,22,0,22}, {-1,21,21,0}
            };
            for(int t=mode==axial?2:0;t<(mode==axial?6:mode==ward?1:2);t++){
                const int* p=rows[t];
                Word w{};
                w[1]=a.size;
                copy_n(a.den,a.size,w.begin()+2);
                w[2+a.size]=nd/2;
                copy_n(&k[m],nd,w.begin()+3+a.size);
                int l=3+a.size+nd;
                w[l]=n+(t==2?2:0);
                assert(l+1+w[l]<=int(w.size()));
                auto out=w.begin()+l+1;
                for(int i=0;i<n;i++){
                    int x=trace[i];
                    if(x==NU)out=copy_n(p+3,t==2?3:1,out);
                    else *out++=x==MU?p[1]:x==P?p[2]:x;
                }
                auto& coeff=output[w][0];
                coeff=add(coeff,mul(weight,p[0]));
            }
            return;
        }
        for(int t=0;t<(order==4?4:6);t++){
            const int* p=labels[t];
            B spin[32]; int h=5;
            for(int i=0;i<n;i++){
                int x=trace[i];
                spin[i]=x==P?p[h++]:x==MU?p[3]:x==NU?p[4]:x;
            }
            Word w{}; w[0]=p[2];w[1]=a.size;
            copy_n(a.den,a.size,w.begin()+2);
            B* ds=&w[3+a.size];
            int count=0,open=-1;
            for(int i=0;i<nd;i+=2){
                int x=scalar[i],y=scalar[i+1];
                if(x==P)swap(x,y);
                if(y==P)y=p[h++];
                if(y>=16){
                    auto it=find(spin,spin+n,y);
                    if(it!=spin+n){*it=x;continue;}
                    if(open<0){open=x;continue;}
                    y=open;open=-1;
                }
                ds[count++]=x;ds[count++]=y;
            }
            assert(h==7 && open==-1);
            dots(ds,count);
            ds[-1]=count/2;ds[count]=n;
            int nvectors=count_if(spin,spin+n,[](int x){return x<16;});
            assert(nvectors<=12 && nvectors+count<=14 && n-nvectors-(cycles-1)<=12);
            assert(4+a.size+count+n<=int(w.size()));
            copy_n(spin,n,ds+count+1);
            auto& c=output[w];
            c[0]=add(c[0],mul(weight,p[0]));c[1]=add(c[1],mul(weight,p[1]));
        }
    }
    void run(){
        read();
        vertices(0,Links{},0);
        insertions();
        for(const auto& [k,c]:polynomial)if(c){
            int degree=count(k.begin(),k.begin()+m+k[10],P);
            if(mode!=energy && degree)continue;
            for(auto& a:inserts[mode==energy?2-degree:1])project(k,a,mul(c,a.weight));
            if(output.size()>1000000)flush_words();
        }
    }
};

int main(int argc,char** argv){
    if(argc==2){
        string option=argv[1];
        if(option=="B")mode=bjorken;
        else if(option=="V")mode=axial;
        else if(option=="W")mode=ward;
        else return 2;
    }else if(argc!=1)return 2;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    while(cin>>ws && !cin.eof()){
        Graph g;cin>>g.order;g.run();
    }
    assert(cin.eof());
    flush_words();
    cout.flush();
    assert(cout);
}
