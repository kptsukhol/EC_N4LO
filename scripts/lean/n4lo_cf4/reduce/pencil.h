#pragma once
#include "quotient.h"

namespace cf4::cut {
// Raw rows retained by reverse dependency traversal. Each row of 2*IBP has integer
// coefficients a + d*b. Recheck the span after trimming the pivot system.
struct Pencil {
    struct Term {int j;int16_t a,b;};
    struct RowEnd {int inner,outer;};
    vector<Term> inner,outer;
    vector<RowEnd> end;
    vector<int> targets,schedule;
    vector<U> tails;
    int cols;
    template<class CutType>
    Pencil(const CutType& cut,const vector<Index>& input,const vector<U>& raw) {
        Columns id,out;
        NM=cut.masters.size();
        for(U u:cut.masters)id.insert(u);
        for(auto& n:input)id.insert(code(n));
        auto equation=[&](U r,auto put){
            U u=r&((U(1)<<tag_bit)-1);
            const auto& e=cut.op.at(int(r>>tag_bit));
            put(u,0,e.div*2,false);
            for(auto [i,j,c]:e.terms) {
                int a=power(u,i)*2+4*cut.slope(i);
                int b=-cut.slope(i);
                if(a||b)put(u+unit(i)-unit(j),a*c,b*c,j!=i&&cut.fixed(j)&&power(u,j)==1);
            }
        };
        for(U r:raw)if((r>>tag_bit)!=255)equation(r,[&](U u,int,int,bool lower){
            (lower?out:id).insert(u);
        });
        cols=id.vars.size();
        assert(size_t(cols)==id.vars.size());
        for(int j=NM;j<cols;j++) {
            auto [h,s]=cut.grade(id.vars[j]);
            id.vars[j]|=U(64*(h+s)+h)<<tag_bit;
        }
        sort(id.vars.begin()+NM,id.vars.end());
        for(int j=NM;j<cols;j++)id.vars[j]&=(U(1)<<tag_bit)-1;
        id.reindex();
        for(auto& n:input)targets.push_back(id.at(code(n)));
        end.push_back({0,0});
        for(U r:raw) {
            if((r>>tag_bit)==255) {
                schedule.push_back(-1-id.at(r&((U(1)<<tag_bit)-1)));
                continue;
            }
            schedule.push_back(end.size());
            equation(r,[&](U u,int a,int b,bool lower){
                assert(int16_t(a)==a&&int16_t(b)==b);
                auto& rec=lower?outer:inner;
                rec.push_back({(lower?out:id).at(u),int16_t(a),int16_t(b)});
            });
            assert(max(inner.size(),outer.size())<INT_MAX);
            end.push_back({int(inner.size()),int(outer.size())});
        }
        tails=move(out.vars);
    }
    template<class Emit,class CutType>
    void eval(const CutType& cut,const vector<int>& input,int N,Emit emit,bool check_all=false) const {
        NM=cut.masters.size();
        assert(N>0 && input.size()==targets.size()*N);
        Solver s(cols);
        for(int t:schedule){
            if(t<0){s.shorten(-1-t);continue;}
            for(int k=end[t-1].inner;k<end[t].inner;k++){
                auto [j,a,b]=inner[k];
                s.row.put(j,a+I(cut.d)*b);
            }
            s.push(t-1);
            if(t%50000==0)fprintf(stderr,"factor %d/%zu links %zu cpu %.2f\n",t,end.size()-1,s.links.size(),double(clock())/CLOCKS_PER_SEC);
        }
        fprintf(stderr,"minor %zu x %d rank %d links %zu tails %zu cpu %.2f\n",end.size()-1,cols,s.rank,s.links.size(),tails.size(),double(clock())/CLOCKS_PER_SEC);
        vector<int> result((NM+tails.size())*N);
        vector<int> rhs(cols),grad(s.nodes.size()),check;
        vector<I> lower(tails.size());
        for(int t=0;t<N;t++){
            for(size_t k=0;k<targets.size();k++) {
                int j=targets[k];
                rhs[j]=mod(rhs[j]+I(input[k*N+t]));
            }
            if(t==0||check_all)check=rhs;
            for(int j=cols-1;j>=NM;j--)if(rhs[j]){
                if(!s.status[j])throw runtime_error("unresolved Taylor column");
                I c=rhs[j];rhs[j]=0;
                for(auto [k,v]:s.piv[j])rhs[k]=mod(rhs[k]+c*v);
                grad[s.version[j]]=c;
            }
            for(int j=0;j<NM;j++){result[j*N+t]=rhs[j];rhs[j]=0;}
            int pos=s.links.size();
            for(int j=int(s.nodes.size())-1;j>=0;j--){
                auto [first,origin,mul]=s.nodes[j];
                if(grad[j]){
                    I c=mod(I(grad[j])*mul);grad[j]=0;
                    if(origin<0){
                        int row=-origin-1;
                        for(int h=end[row].inner;h<end[row+1].inner;h++) {
                            auto [k,a,b]=inner[h];
                            if(b)rhs[k]=mod(rhs[k]-c*b);
                            if(t==0||check_all)check[k]=mod(check[k]-c*mod(a+I(cut.d)*b));
                        }
                        for(int h=end[row].outer;h<end[row+1].outer;h++) {
                            auto [k,a,b]=outer[h];
                            lower[k]-=mod(c*mod(a+I(cut.d)*b));
                            if(b&&t+1<N){
                                auto& z=result[size_t(NM+k)*N+t+1];
                                z=mod(z-c*b);
                            }
                        }
                        c=-c;
                    }else grad[origin]=mod(grad[origin]+c);
                    for(int k=first;k<pos;k++){
                        auto [l,b]=s.links[k];
                        grad[l]=mod(grad[l]+c*b);
                    }
                }
                pos=first;
            }
            if(t==0||check_all)
                for(int j=0;j<cols;j++)assert(check[j]==(j<NM?result[j*N+t]:0));
            for(size_t i=0;i<lower.size();i++){
                int& z=result[(i+NM)*N+t];z=mod(z+lower[i]);lower[i]=0;
            }
            if(t==0||t+1==N)fprintf(stderr,"Taylor %d cpu %.2f\n",t,double(clock())/CLOCKS_PER_SEC);
        }
        for(size_t i=0;i<tails.size()+NM;i++) {
            const int* c=result.data()+N*i;
            if(any_of(c,c+N,[](int v){return v!=0;}))
                emit(index(i<size_t(NM)?cut.masters[i]:tails[i-NM]),c);
        }
    }
};
}
