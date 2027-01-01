#pragma once
// Compile the same-grade part of each lift once. Only d-derivatives in that
// grade feed the next solve. All other terms are replayed on whole jets.
struct JetLift {
 struct Term {U x;int field;Row prime;int id=0;};
 struct Division {Row tail,raw;};
 struct Projected {int id;Row constant,prime,check;};
 int h,s;
 vector<int> active,lookup,work,carry;
 vector<Division> div;
 map<int,Projected> chosen;
 vector<Term> raw;
 unordered_map<U,int,Hash> index;
 Series weights;
 JetLift(int h,int s):h(h),s(s),lookup(size2(h,s),-1),work(lookup.size()),carry(lookup.size()){
    auto& block=layer[h][s];
    for(int i=0;i<int(block.pos.size());i++)if(block.pos[i])active.push_back(i);
 }
 bool same(U y)const{return !(y&topbits)&&height(y)==h&&ranknum(y)==s;}
 static int reciprocal(int a){return int((uint64_t(a)<<32)/P);}
 static void subtract(int* dst,const int* src,int c,int n){
    unsigned m=reciprocal(c);
    for(int j=0;j<n;j++){
       unsigned a=src[j],t=a*unsigned(c)-unsigned(uint64_t(a)*m>>32)*P;
       int z=dst[j]-int(t>=unsigned(P)?t-P:t);
       dst[j]=z<0?z+P:z;
    }
 }
 int primitive_id(U x,int f){
    U key=(x<<5)+f;
    auto [it,added]=index.try_emplace(key,raw.size());
    if(added){
       raw.push_back({x,f,{}});
       derivative(x,f,1,[&](U y,I a){
          if(same(y))raw.back().prime.emplace_back(position(y),mod(a));
       });
    }
    return it->second;
 }
 int compile(int k){
    U x=point(h,s,k);assert(valid(x));
    for(auto&g:rules)if(containsFactor(x,g.m)){
       int id=div.size();
       div.emplace_back();
       auto& row=div.back();
       U base=x-g.m;
       int t=scale(x,true);
       for(auto [u,c]:g.tail)if(valid(base+u)){
          int j=position(base+u);assert(j<k);
          row.tail.emplace_back(j,mod(I(t)*mod(I(c)*scale(base+u))));
       }
       for(auto [u,f,c]:g.raw)if(valid(base+u)){
          int j=primitive_id(base+u,f);
          row.raw.emplace_back(j,mod(I(t)*mod(I(c)*scale(base+u))));
       }
       return id;
    }
    return -2;
 }
 void divide(bool last){
    for(int k=int(work.size())-1;k>=0;k--)if(int a=work[k]){
       int& id=lookup[k];
       if(id==-1)id=compile(k);
       if(id==-2){assert(!last);continue;}
       work[k]=0;
       for(auto [j,b]:div[id].tail)work[j]=mod(work[j]-I(a)*b);
       for(auto [j,b]:div[id].raw){
          int& w=weights.at(raw[j].id)[current];
          w=mod(w+I(a)*b);
       }
    }
 }
 static void moves(vector<int>& dest,const Row& terms,int c){
    for(auto[j,b]:terms)dest[j]=mod(dest[j]-I(c)*b);
 }
 void solve(Solver& sys,const vector<U>& dst,const vector<U>* v,Normal& normal){
    assert(orders>=2&&!checkpoint.is_open());
    current=0;
    // Save projected rows for the transpose check and exact unprojected
    // actions for the residual. No d-dependent symbolic substitution.
    for(size_t j=0;j<sys.nodes.size();j++){
       int id=-sys.nodes[j].origin-1;
       if(id<0)continue;
       auto& row=chosen[id];
       int q=id%ops.size();U x=v[ops[q].k][id/ops.size()];
       equation(x,q,[&](U y,int c){
          if(!same(y))return;
          row.constant.emplace_back(position(y),c);
          int b=mod(I(c)*scale(y,true));
          for(auto[k,l]:normal.get(y))row.check.emplace_back(k,mod(I(b)*l));
       });
       map<U,int> slopes;
       for(auto [u,f,c]:ops[q].raw)derivative(x+u,f,c,[&](U y,I b){
          int& a=slopes[y];a=mod(a+b);
       });
       for(auto [y,a]:slopes)if(a){
          assert((y&topbits)||(height(y)<=h&&ranknum(y)<=s));
          if(same(y))row.prime.emplace_back(position(y),a);
       }
    }
    Row target;
    for(U x:dst)target.emplace_back(position(x),scale(x,true));
    auto& block=layer[h][s];
    for(current=0;current<orders;current++){
       work.swap(carry);
       for(int k:active)work[k]=mod(I(work[k])+block.get(k));
       divide(false);
       Row w;
       for(int j=0;j<int(target.size());j++){
          auto[k,c]=target[j];
          if(work[k])w.emplace_back(j,mod(I(work[k])*c));
       }
       sys.reverse(w,nullptr,[&](int id,int t,auto& check){
          auto& row=chosen.at(id);
          weights.at(row.id)[current]=t;
          moves(work,row.constant,t);
          moves(carry,row.prime,t);
          moves(check,row.check,t);
       });
       divide(true);
       for(auto& r:raw)if(int t=weights.at(r.id)[current])moves(carry,r.prime,t);
    }
    // Verify *every* consumed coefficient by subtracting the full IBPs
    // from the original (unmodified) weights, including their slopes.
    current=0;
    auto emit=[&](U y,const int* src,int c,bool slope){
       subtract(&coef(y)+int(slope),src,c,orders-int(slope));
    };
    for(auto& r:raw){
       int* z=weights.at(r.id);
       primitive(r.x,r.field,[&](U y,int c){emit(y,z,c,false);});
       derivative(r.x,r.field,1,[&](U y,I c){emit(y,z,mod(c),true);});
    }
    for(auto&[id,row]:chosen)if(row.id){
       int* z=weights.at(row.id);
       int q=id%ops.size();U x=v[ops[q].k][id/ops.size()];
       equation(x,q,[&](U y,int c){emit(y,z,c,false);});
       map<U,int> slopes;
       for(auto [u,f,c]:ops[q].raw)derivative(x+u,f,c,[&](U y,I b){
          int& a=slopes[y];a=mod(a+b);
       });
       for(auto [y,c]:slopes)if(c)emit(y,z,c,true);
    }
    for(int id:block.pos)if(id){
       int* z=block.values.at(id);
       assert(all_of(z,z+orders,[](int a){return a==0;}));
    }
    cerr<<"jet replay "<<raw.size()<<" seeds "<<div.size()<<" moves "<<spill.size()<<" pinches cpu "<<cpu()<<" rss "<<rss()<<endl;
 }
};
