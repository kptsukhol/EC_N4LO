// Buchberger elimination with exact ordinary-IBP lifts.
// Structure adapted from reduce/symbol.cpp. All generators are checked
// against the signed linear fields before they are used.
namespace lead {
U lcm_mono(U a,U b){
 U pick=(((b-a)&topbits)>>4)*31;
 return (a&pick)|(b&~pick);
}
using Poly=map<U,int,greater<U>>;
struct Pair{Poly poly,raw;};
void add(Poly&v,U off,I c,const Poly&w){
 for(auto[x,z]:w){
  int&t=v[x+off];t=mod(t+c*z);
  if(!t)v.erase(x+off);
 }
}
void add(Pair&v,U off,I c,const Pair&w){add(v.poly,off,c,w.poly);add(v.raw,off,c,w.raw);}
struct Ideal{
 vector<Pair> basis;
 using Key=tuple<int,int,int,U>;
 priority_queue<Key,vector<Key>,greater<Key>> todo;

 U top(int j)const{return basis[j].poly.begin()->first;}
 void reduce(Pair&v,int skip=-1){
  for(auto it=v.poly.begin();it!=v.poly.end();){
   auto [x,c]=*it;++it;
   for(int i=0;i<int(basis.size());i++)if(i!=skip&&containsFactor(x,top(i))){
    add(v,x-top(i),-c,basis[i]);it=v.poly.upper_bound(x);break;
   }
  }
 }
 void insert(Pair&&v){
  reduce(v);
  if(v.poly.empty())return;
  int a=inv(v.poly.begin()->second);
  for(auto w:{&v.poly,&v.raw})for(auto&[x,c]:*w)c=mod(I(c)*a);
  U x=v.poly.begin()->first;
  int d=degree(x);
  for(int i=0;i<int(basis.size());i++){
   U y=top(i),m=lcm_mono(x,y);
   if(degree(m)<d+degree(y))todo.emplace(degree(m),basis.size(),i,m);
  }
  basis.push_back(move(v));
 }
 void close(){
  while(!todo.empty()){
   auto [d,i,j,m]=todo.top();todo.pop();
   bool skip=false;
   for(int k=0;k<int(basis.size());k++)if(k!=i&&k!=j&&containsFactor(m,top(k))){
    if((k<j||lcm_mono(top(k),top(i))!=m)&&(k<i||lcm_mono(top(k),top(j))!=m)){skip=true;break;}
   }
   if(skip)continue;
   Pair v;
   add(v,m-top(i),1,basis[i]);
   add(v,m-top(j),-1,basis[j]);insert(move(v));
  }
 }
 void build(const char*file){
  for(int i=0;i<30;i++){
   Pair v;v.raw[U(i)<<100]=1;
   for(auto[j,k,c]:fields[i].terms)if(j<A&&k>=A&&k<N)v.poly[unit(j)+unit(k)]=mod(c);
   insert(move(v));
  }
  close();
  vector<Pair> out;
  for(int i=0;i<int(basis.size());i++){
   Pair v=basis[i];reduce(v,i);
   if(v.poly.empty()||v.poly.begin()->first!=top(i))continue;
   out.push_back(move(v));
  }
  stable_sort(out.begin(),out.end(),[](auto&a,auto&b){
   return pair{a.poly.size(),a.raw.size()}<pair{b.poly.size(),b.raw.size()};
  });
  ofstream f(file);f<<out.size()<<"\n";
  for(auto&v:out){
   f<<v.poly.size()<<" "<<v.raw.size()<<"\n";
   for(auto w:{&v.poly,&v.raw})for(auto[x,c]:*w)
    f<<int(x>>100)<<" "<<uint64_t(x&((U(1)<<55)-1))<<" "<<uint64_t(x>>55&((U(1)<<45)-1))<<" "<<c<<"\n";
  }
  f.close();assert(f);
  cerr<<"reduced "<<out.size()<<" cpu "<<cpu()<<endl;
 }
};
}
