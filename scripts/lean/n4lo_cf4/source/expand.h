#pragma once
#include "common.h"
#include <algorithm>
#include <stdexcept>

namespace cf4_expand {
// One nibble per D_i. A product has at most ten factors, so additions never carry.
using Key = unsigned __int128;
inline Key unit(int i) { return i==20 ? 0 : Key(1) << (4*i); }
struct Factor { Key step; int c, limit; };
struct Term { Key key; Poly poly; };
struct Input : Term { std::array<uint8_t,10> dots; int n; };

// Compact index separate from the polynomials, reused across Horner branches.
struct Table {
    std::vector<uint32_t> index;
    std::vector<Term> terms;

    uint32_t& slot(Key k) {
        uint64_t h = (uint64_t(k) ^ (uint64_t(k>>64)*0x9e3779b97f4a7c15ULL))*0xd6e8feb86659fd93ULL;
        uint32_t i = h >> __builtin_clzll(index.size()-1);
        while (index[i] && terms[index[i]-1].key != k)
            i = (i+1)&(index.size()-1);
        return index[i];
    }
    void add(Key k, const Poly& v, int c, int low, int high) {
        if (2*index.size() <= 3*terms.size()) {
            index.assign(std::max<size_t>(32, 2*index.size()), 0);
            for (size_t i=0; i<terms.size(); i++) slot(terms[i].key)=i+1;
        }
        auto& s = slot(k);
        if (!s) {
            terms.push_back({k,{}});
            s=terms.size();
        }
        Poly& w=terms[s-1].poly;
        for (int j=low;j<high;++j) {
            int64_t m;
            if (__builtin_mul_overflow(v[j],c,&m) || __builtin_add_overflow(w[j],m,&w[j]))
                throw std::overflow_error("scalar polynomial");
        }
    }
    void clear() {
        // Reverse insertion order preserves open-addressed probes until deletion.
        if (terms.size()*32 < index.size()) {
            for (auto it=terms.rbegin();it!=terms.rend();++it) slot(it->key)=0;
        } else std::fill(index.begin(),index.end(),0);
        terms.clear();
    }
};

struct Sum {
    std::array<std::vector<Factor>,121> forms;
    Table work[11];
    int low=10, high=0;

    // Recurse on the coefficient of one shared dot product. Expand that dot
    // only after collecting its children, including all exact cancellations.
    void collect(Input* begin, Input* end, int depth) {
        Table& dst=work[depth];
        while (begin<end) {
            unsigned counts[121]={};
            for (auto it=begin; it<end; it++) {
                if (!it->n) {
                    dst.add(it->key,it->poly,1,low,high);
                    std::swap(*begin++,*it);
                } else for (int j=0;j<it->n;++j) counts[it->dots[j]]++;
            }
            if (begin==end) break;
            int pivot=0;
            for (int j=1;j<=120;++j)
                if (counts[j]*forms[j].size()>counts[pivot]*forms[pivot].size()) pivot=j;
            auto mid=begin;
            for(auto it=begin; it<end; ++it) {
                for(int j=0;j<it->n;++j) if(it->dots[j]==pivot) {
                    it->dots[j]=it->dots[--it->n];
                    std::swap(*mid++,*it);
                    break;
                }
            }
            collect(begin,mid,depth+1);
            Table& src=work[depth+1];
            for(auto& term:src.terms) if(term.poly!=Poly{}) {
                for(auto f:forms[pivot]) {
                    if(f.limit && (term.key & (f.step*15)) >= f.step*(f.limit-1)) continue;
                    dst.add(term.key+f.step,term.poly,f.c,low,high);
                }
            }
            src.clear();
            begin=mid;
        }
    }
};
}

// Every non-padding factor is 2 times its dot product. Padding contributes 2,
// so all output polynomials have the same overall scale 2^10.
template<class Emit>
void expand(const std::vector<Product>& products, const Forms& forms,
            const std::array<int,14>& den, bool top, Emit emit) {
    using namespace cf4_expand;
    int minimum=*std::min_element(den.begin(),den.end());
    if (minimum<0) throw std::invalid_argument("negative denominator");
    if (top && !minimum) return;
    Sum sum;
    for (int id=0;id<=120;++id) for(int j=0;j<=20;++j) {
        int c=id ? forms[id][j] : 2*(j==20);
        int limit=top && j<14 && den[j]<=10 ? den[j] : 0;
        if (c && limit!=1) sum.forms[id].push_back({unit(j),c,limit});
    }
    std::vector<Input> inputs;
    inputs.reserve(products.size());
    for(auto& p:products) {
        Input in{{0,p.poly},{},0};
        bool keep=true;
        for(auto id:p.dots) {
            if(id>=sum.forms.size()) throw std::invalid_argument("dot ID");
            auto& row=sum.forms[id];
            if(row.empty()) {keep=false;break;}
            if(row.size()>1) {in.dots[in.n++]=id;continue;}
            auto f=row.front();
            in.key+=f.step;
            if(f.limit && (in.key & (f.step*15)) >= f.step*f.limit) {keep=false;break;}
            for(auto& c:in.poly)
                if(__builtin_mul_overflow(c,f.c,&c)) throw std::overflow_error("dot product");
        }
        if (!keep || in.poly==Poly{}) continue;
        for(int j=0;j<10;++j) if(in.poly[j]) {
            sum.low=std::min(sum.low,j);sum.high=std::max(sum.high,j+1);
        }
        inputs.push_back(in);
    }
    if(inputs.empty()) return;
    sum.collect(inputs.data(),inputs.data()+inputs.size(),0);
    for(const auto& term:sum.work[0].terms) if(term.poly!=Poly{}) {
        std::array<int,20> powers{};
        for(int i=0;i<20;++i) powers[i]=(i<14 ? den[i] : 0)-int((term.key>>(4*i))&15);
        emit(powers,term.poly);
    }
}
