#include <bits/stdc++.h>
#include "massless.h"
#include "../reduce/pack5.h"
#ifdef NDEBUG
#error "Preserve assertions for route and solver checks"
#endif
using namespace std;
using namespace cf4;
using namespace cf4::cut;

struct Profile:Three {
    vector<int> order;
    map<int,vector<U>> pref;
    map<int,char> kind;
    int sector(const Index& n) const {
        int value=0;
        for(int i=0;i<9;i++)value|=int(shifts[i]||n[i]>0)<<i;
        return value;
    }
    void read(istream& in,int dim,int number){
        d=dim;
        epsilon=mod(I(4-d)*((P+1)/2));
        int k,r,s;
        in>>k>>r>>s;
        assert(k==number && r>=1 && s>=1);
        for(auto& h:shifts)in>>h;
        for(int j=0;j<r;j++){
            Index n{};
            for(int i=0;i<9;i++){int x;in>>x;n[i]=x;}
            pref[sector(n)].push_back(code(n));
        }
        for(int j=0;j<s;j++) {
            int m;char c;
            in>>m>>c;
            assert(kind.emplace(m,c).second && (!j||m<order.back()));
            order.push_back(m);
        }
        for(auto& e:op) {
            int count;
            in>>e.div>>count;
            assert(in && count>0 && count<128);
            e.terms.resize(count);
            for(auto& t:e.terms)in>>t.i>>t.j>>t.c;
        }
        assert(in);
    }
};


// Persist only the pivot schedule and raw rows, all field arithmetic is replayed.
// A schedule for extra columns can produce large fill at the control point.
// Replay only the exact sorted target list and refactor every raw row.
vector<U> selected(Profile& plan,const vector<Index>& labels,const string& root,int gid,bool point){
    if(root=="-")return plan.learn(labels);
    string path=root+"/"+to_string(gid)+"."+to_string(plan.mask)+".sel";
    {
        ifstream in(path,ios::binary);
        if(in) {
            int n,k;
            in.read((char*)&n,4).read((char*)&k,4);
            assert(in&&k>=0&&n>=0);
            if(n==int(labels.size())) {
                vector<Index> saved(n);
                in.read((char*)saved.data(),20*n);assert(in);
                if(saved==labels){
                    vector<U> raw(k);
                    in.read((char*)raw.data(),sizeof(U)*k);
                    assert(in&&in.peek()==EOF);
                    return raw;
                }
            }
            // Preserve the long-field schedule when a control point needs
            // additional rows of its own.
            if(point)return plan.learn(labels);
        }
    }
    auto raw=plan.learn(labels);
    int n=labels.size(),k=raw.size();
    string tmp=path+"."+to_string(getpid())+".tmp";
    ofstream out(tmp,ios::binary);
    out.write((char*)&n,4).write((char*)&k,4);
    out.write((char*)labels.data(),20*n).write((char*)raw.data(),sizeof(U)*k);
    out.close();assert(out);
    filesystem::rename(tmp,path);
    return raw;
}

int main(int argc,char** argv) {
    assert(argc>=8);
    P=stoi(argv[2]);reciprocal=(U(1)<<64)/P;
    int d=stoi(argv[3]),N=stoi(argv[4]);
    assert(P>2&&P<(1<<30)&&d>0&&d<P&&N>0&&N<1024);
    ifstream cfg(argv[1]);
    int count;cfg>>count;assert(cfg);
    vector<Profile> plans(count);
    for(int i=0;i<count;i++)plans[i].read(cfg,d,i);
    string end;cfg>>end;assert(end=="END");
    // A normal route ends at END. Extended routes carry one byte range
    // per gid so each process loads only the contractions it will execute.
    vector<pair<streampos,int>> shortcut(count);
    string tag;
    if(cfg>>tag){
        int n;cfg>>n;
        assert(tag=="massless1"&&n==count);
        for(int i=0;i<count;i++){
            int gid,k,bytes;
            cfg>>gid>>k>>bytes;
            assert(cfg&&gid==i&&k>=0&&bytes>=0&&cfg.get()=='\n');
            shortcut[i]={cfg.tellg(),k};
            cfg.seekg(bytes,ios::cur);
        }
        assert(cfg&&cfg.peek()==EOF);
        cfg.clear();
    }
    vector<map<int,unordered_map<U,vector<int>,Hash>>> work(count);
    set<int> filter;
    if(char* raw=getenv("LOWER3_GIDS")){
        istringstream s(raw);
        for(int id;s>>id;)filter.insert(id);
    }
    auto add=[&](int gid,const Index& n,const int* c){
        if(gid<0||(!filter.empty()&&!filter.contains(gid)))return;
        assert(all_of(n.begin()+9,n.end(),[](int i){return !i;}));
        auto& plan=plans.at(gid);
        int mask=plan.sector(n);
        if(plan.kind.contains(mask)){
            auto& a=work[gid][mask][code(n)];
            if(a.empty())a.resize(N);
            for(int j=0;j<N;j++){
                int t=a[j]+c[j];
                a[j]=t<P?t:t-P;
            }
        }
    };
    for(int h=7;h<argc;h++){
        filesystem::path path(argv[h]);
        if(path.extension()==".z"){
            int gid=stoi(path.stem().string());
            assert(gid>=0&&gid<count&&path.stem()==to_string(gid));
            unique_ptr<FILE,int(*)(FILE*)> f(fopen(argv[h],"rb"),fclose);
            assert(f);
            pack5::read(f.get(),P,d,N,gid+1,true,[&](const Index& n,const int* c){add(gid,n,c);});
            continue;
        }
        ifstream in(argv[h],ios::binary);assert(in);
        int id;
        Index n;
        vector<int> w(N);
        while(in.read((char*)&id,sizeof(id))){
            in.read((char*)&n,sizeof(n)).read((char*)w.data(),4*N);assert(in);
            assert(all_of(w.begin(),w.end(),[](int c){return 0<=c&&c<P;}));
            add(id,n,w.data());
        }
        assert(in.eof()&&in.gcount()==0);
    }
    ofstream out(argv[5]);assert(out);
    for(int gid=0;gid<count;gid++){
        if(work[gid].empty())continue;
        auto& plan=plans[gid];
        map<int,unique_ptr<Massless>> custom;
        auto [offset,k]=shortcut[gid];
        if(k){
            cfg.seekg(offset);
            for(int j=0;j<k;j++){
                int m;cfg>>m;assert(plan.kind.contains(m));
                assert(custom.emplace(m,make_unique<Massless>(cfg,d,N)).second);
            }
        }
        map<U,vector<int>> answers;
        auto write=[&](const Index& n,const int* c){
            out<<gid;
            for(int j=0;j<9;j++)out<<" "<<int(n[j]);
            for(int j=0;j<N;j++)out<<" "<<c[j];
            out<<endl;
        };
        auto master=[&](const Index& n,const int* c){
            if(custom.empty()){write(n,c);return;}
            U key=code(n);
            const auto& basis=plan.pref.at(plan.sector(n));
            assert(find(basis.begin(),basis.end(),key)!=basis.end());
            auto& v=answers[key];
            if(v.empty())v.resize(N);
            for(int j=0;j<N;j++)v[j]=mod(v[j]+I(c[j]));
        };
        size_t raw=0;
        for(auto& [m,r]:work[gid])raw+=r.size();
        fprintf(stderr,"gid %d raw %zu cpu %.2f\n",gid,raw,double(clock())/CLOCKS_PER_SEC);
        for(int mask:plan.order){
            auto weights=move(work[gid][mask]);
            if(weights.empty())continue;
            vector<Index> input;
            for(auto& [q,c]:weights)
                if(any_of(c.begin(),c.end(),[](int x){return x!=0;}))input.push_back(index(q));
            if(input.empty())continue;
            sort(input.begin(),input.end());
            vector<int> vec;
            vec.reserve(N*input.size());
            for(auto& n:input) {
                auto& v=weights.at(code(n));
                vec.insert(vec.end(),v.begin(),v.end());
            }
            weights.clear();
            plan.mask=mask;
            plan.masters=plan.pref[mask];
            fprintf(stderr," gid %d mask %d %c\n",gid,mask,plan.kind.at(mask));
            if(custom.contains(mask)){
                auto kernel=move(custom.at(mask));
                auto pinch=[&](const Index& n,const int* c){
                    int child=plan.sector(n);
                    assert((child&mask)==child&&child!=mask);
                    add(gid,n,c);
                };
                if(kernel->run(input,vec,pinch,master)){
                    fprintf(stderr," massless %d %zu cpu %.2f\n",mask,input.size(),double(clock())/CLOCKS_PER_SEC);
                    continue;
                }
            }
            auto rows=selected(plan,input,argv[6],gid,N==1);
            Pencil pencil(plan,input,rows);
            pencil.eval(plan,vec,N,[&](const Index& n,const int *c){
                auto target=plan.sector(n);
                assert((target&mask)==target);
                if(target!=mask)add(gid,n,c);
                else master(n,c);
            },getenv("LOWER3_CHECK_ALL")!=nullptr);
        }
        for(auto& [u,c]:answers)
            if(any_of(c.begin(),c.end(),[](int t){return t!=0;}))write(index(u),c.data());
        fprintf(stderr,"finished %d %.2f\n",gid,double(clock())/CLOCKS_PER_SEC);
    }
    out.close();assert(out);
}
