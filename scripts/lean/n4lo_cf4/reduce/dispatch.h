#pragma once
#include "pencil.h"

namespace cf4 {
using namespace std;
namespace fs=std::filesystem;
constexpr int degree_count=cut::nslots==14?13:10;
struct Direct {Index n;array<int,degree_count> a;};
struct Bucket {
    vector<Direct> source;
    vector<Index> pinches;
    vector<int> w;
    void add(const Index& n,const int* c,int N){
        pinches.push_back(n);
        w.insert(w.end(),c,c+N);
    }
    template<class Stream>
    void merge(vector<Index>& index,vector<int>& a,int N,Stream stream){
        cut::Columns dict;
        for(auto& r:source)dict.insert(cut::code(r.n));
        for(auto& n:pinches)dict.insert(cut::code(n));
        stream([&](const Index& n,const int*){dict.insert(cut::code(n));});
        sort(dict.vars.begin(),dict.vars.end());
        dict.reindex();
        index.reserve(dict.vars.size());
        for(auto u:dict.vars)index.push_back(cut::index(u));
        a.resize(N*index.size());
        auto sum=[&](const Index& n,const int* v,int len) {
            int* dst=a.data()+size_t(dict.at(cut::code(n)))*N;
            for(int i=0;i<len;i++){
                int x=dst[i]+v[i];
                dst[i]=x>=cut::P?x-cut::P:x;
            }
        };
        for(auto& x:source)sum(x.n,x.a.data(),min(degree_count,N));
        for(size_t j=0;j<pinches.size();j++)sum(pinches[j],w.data()+N*j,N);
        stream([&](const Index& n,const int* v){sum(n,v,N);});
        *this=Bucket();
    }
    void merge(vector<Index>& index,vector<int>& a,int N){
        merge(index,a,N,[](auto){});
    }
};

template<class Emit>
void solve(const string& prefix,const cut::Cut& q,const vector<Index>& ns,const vector<int>& w,int N,Emit emit) {
    if(ns.empty())return;
    vector<cut::U> raw;
    string file=prefix+"."+to_string(q.mask)+".chosen";
    bool learn=!fs::exists(file);
    if(!learn){
        ifstream f(file,ios::binary);
        size_t bytes=fs::file_size(file);
        assert(bytes%16==0&&bytes);
        raw.resize(bytes/16);
        f.read((char*)raw.data(),bytes);assert(f);
    }else{
        vector<Weight> inputs;
        for(size_t i=0;i<ns.size();i++)inputs.push_back({ns[i],w[N*i]});
#ifdef CAPTURE_CUT
        if(q.mask==CAPTURE_CUT) {
            ofstream out(prefix+"."+to_string(q.mask)+".weights",ios::binary);
            out.write((char*)inputs.data(),inputs.size()*sizeof(Weight));out.close();assert(out);
            exit(0);
        }
#endif
        q.solve<true>(inputs,[](const Index&,int){},-1,&raw);
    }
    cut::Pencil mat(q,ns,raw);
    mat.eval(q,w,N,emit,getenv("CF4_CHECK_ALL"));
    if(learn){
        ofstream out(file+".partial",ios::binary);
        out.write((char*)raw.data(),raw.size()*16);
        out.close();assert(out);
        fs::rename(file+".partial",file);
    }
}

}
