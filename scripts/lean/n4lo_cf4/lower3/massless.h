#pragma once
#include "cut3.h"
#include "../reduce/bubble_series.h"
#include "../reduce/triangle_series.h"

namespace cf4::cut {

// Project both the source and the original scalar representatives through
// the same contractions. The stripped G factors cancel in this ratio.
class Massless {
    using Series=vector<int>;
    using Table=map<Index,Series>;
    struct Batch {
        vector<Index> indices;
        Series weights;
        void append(const Index& n,const int* c,int N){
            indices.push_back(n);
            weights.insert(weights.end(),c,c+N);
        }
    };
    int N;
    char kind;
    unique_ptr<TriangleSeries> triangle;
    vector<unique_ptr<BubbleSeries>> kernels;
    Two plan{};
    map<int,unordered_map<U,Series,Hash>,greater<int>> work;
    map<int,vector<Index>> preferred;
    map<Index,Index> origin;
    Index reference{};

    static Index read(istream& in,int count){
        Index n{};
        for(int i=0;i<count;i++){
            int v;in>>v;assert(in&&v>=-14&&v<=14);
            n[i]=v;
        }
        return n;
    }
    int sector(const Index& n)const{
        int mask=0;
        for(int j=0;j<5;j++)mask|=int(plan.shifts[j]||n[j]>0)<<j;
        return mask;
    }
    Series divide(const Series& input,const Series& reference)const{
        assert(int(input.size())==N&&int(reference.size())==N&&reference[0]);
        Series a(N);
        int scale=inv(reference[0]);
        for(int k=0;k<N;k++){
            int x=input[k];
            for(int j=1;j<=k;j++)x=mod(x-I(a[k-j])*reference[j]);
            a[k]=mod(I(x)*scale);
        }
        return a;
    }
    Batch collapse(int step,const vector<Index>& labels,const Series& weights){
        Batch next;
        kernels.at(step)->reduce(labels,weights,[&](const Index& n,const int* c){next.append(n,c,N);});
        return next;
    }
    Batch chain(const vector<Index>& labels,const Series& weights){
        Batch x=collapse(0,labels,weights);
        for(int i=1;i<int(kernels.size())&&!x.indices.empty();i++)
            x=collapse(i,x.indices,x.weights);
        return x;
    }
    Series factor(const Index& label,const Index& lower){
        Series one(N);
        one[0]=1;
        auto image=chain({label},one);
        assert(image.indices.size()==1&&image.indices[0]==lower);
        if(!image.weights[0])throw runtime_error("singular projected master");
        return image.weights;
    }
    void add(const Index& n,const int* c){
        auto it=work.find(sector(n));
        if(it==work.end())return; // scaleless in the two-loop chart
        if(any_of(n.begin(),n.end(),[](int x){return abs(x)>14;}))
            throw overflow_error("projected index range");
        auto& a=it->second[code(n)];
        if(a.empty())a.resize(N);
        for(int j=0;j<N;j++)a[j]=mod(a[j]+I(c[j]));
    }
    void two(const vector<Index>& labels,const Series& weights,Table& answer){
        kernels.front()->reduce(labels,weights,[&](const Index& n,const int* c){add(n,c);});
        for(auto& [m,inputs]:work){
            Batch b;
            for(auto& [u,v]:inputs)if(any_of(v.begin(),v.end(),[](int t){return t!=0;}))
                b.indices.push_back(index(u));
            if(b.indices.empty())continue;
            sort(b.indices.begin(),b.indices.end());
            for(auto& n:b.indices){
                const auto& v=inputs.at(code(n));
                b.weights.insert(b.weights.end(),v.begin(),v.end());
            }
            inputs.clear();
            plan.mask=m;
            plan.masters.clear();
            for(auto n:preferred[m])plan.masters.push_back(code(n));
            auto raw=plan.learn(b.indices);
            Pencil pencil(plan,b.indices,raw);
            pencil.eval(plan,b.weights,N,[&](const Index& n,const int* c){
                int child=sector(n);
                assert((m&child)==child);
                if(child!=m){add(n,c);return;}
                const Index& label=origin.at(n);
                auto coeff=divide(Series(c,c+N),factor(label,n));
                assert(answer.emplace(label,move(coeff)).second);
            },getenv("LOWER3_CHECK_ALL")!=nullptr);
        }
    }
public:
    Massless(istream& in,int d,int orders):N(orders){
        in>>kind;
        if(kind=='T'){
            triangle=make_unique<TriangleSeries>(in,P,d,N);
            return;
        }
        assert(kind=='B'||kind=='D');
        for(int i=0;i<(kind=='B'?3:1);i++)
            kernels.push_back(make_unique<BubbleSeries>(in,P,d,N));
        if(kind=='B'){
            reference=read(in,9);
            return;
        }
        plan.d=d;
        plan.epsilon=mod(I(4-d)*((P+1)/2));
        for(int& s:plan.shifts)in>>s;
        int k;in>>k;assert(in&&k>0&&k<=32);
        for(int i=0;i<k;i++){
            int m;in>>m;assert(m>0&&m<32&&work.try_emplace(m).second);
        }
        in>>k;assert(in&&k>0);
        for(int i=0;i<k;i++){
            auto n=read(in,5);
            assert(work.count(sector(n)));
            preferred[sector(n)].push_back(n);
            auto parent=read(in,9);
            assert(origin.emplace(n,parent).second);
        }
        for(auto& e:plan.op){
            int count;in>>e.div>>count;assert(in&&count>0&&count<128);
            e.terms.resize(count);
            for(auto& t:e.terms)in>>t.i>>t.j>>t.c;
        }
        assert(in);
    }

    // No partial results are published on an unsupported power or unresolved
    // two-loop cut. The caller can then run the original three-loop solver.
    template<class Add,class Master>
    bool run(const vector<Index>& labels,const Series& weights,Add pinch,Master master){
        if(kind=='T'){
            triangle->reduce(labels,weights,pinch);
            return true;
        }
        Table answer;
        try{
            if(kind=='B'){
                auto x=chain(labels,weights);
                if(!x.indices.empty()){
                    assert(x.indices.size()==1&&x.indices[0]==Index{});
                    answer[reference]=divide(x.weights,factor(reference,Index{}));
                }
            }else two(labels,weights,answer);
        }catch(const runtime_error& e){
            fprintf(stderr,"massless fallback %s\n",e.what());
            return false;
        }
        for(auto& [label,values]:answer)master(label,values.data());
        return true;
    }
};
} // namespace cf4::cut
