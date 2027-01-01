// Sparse elimination with reverse propagation into the discarded-sector part
// of each row. A node is x_i = reduced row + linear combination of raw IBPs.
using Row=vector<pair<int,int>>;
struct Buffer {
 vector<I> a;
 vector<unsigned long long> bits,mid;
 int hi=-1;
 Buffer(int n):a(n),bits((n+63)/64),mid((n+4095)/4096){}
 void put(int j,I c){
  if(!c)return;
  I &z=a[j];if(z>(1LL<<60)||z<-(1LL<<60))z=mod(z);z+=c;
  auto &b=bits[j>>6];if(!b){mid[j>>12]|=1ULL<<((j>>6)&63);hi=max(hi,j>>12);}
  b|=1ULL<<(j&63);
 }
 int pop(){
  while(hi>=0&&!mid[hi])hi--;
  if(hi<0)return -1;
  int m=63-__builtin_clzll(mid[hi]),h=(hi<<6)+m;
  int k=63-__builtin_clzll(bits[h]);
  bits[h]^=1ULL<<k;
  if(!bits[h])mid[hi]^=1ULL<<m;
  return (h<<6)+k;
 }
 bool drain(Row &dst,int mul){
  bool closed=true;
  dst.clear();
  for(int k;(k=pop())>=0;){
   int c=mod(I(mod(a[k]))*mul);a[k]=0;
   if(c){dst.emplace_back(k,c);if(k>=NM)closed=false;}
  }
  return closed;
 }
};
// A doubling reallocation of the full trace would exceed the local
// memory budget on the dense six-ISP supports. Append in fixed chunks.
template<class T> struct Sequence {
 static constexpr int shift=18,mask=(1<<shift)-1;
 vector<unique_ptr<T[]>> blocks;
 size_t n=0;
 size_t size()const{return n;}
 T& operator[](size_t j){return blocks[j>>shift][j&mask];}
 void push_back(T v){
  if(!(n&mask))blocks.emplace_back(new T[1<<shift]);
  (*this)[n++]=v;
 }
};
struct Solver {
 struct Node{int first,origin,mul;};
 Sequence<Node> nodes;
 Sequence<pair<int,int>> links;
 vector<int> version;
 vector<char> status;
 vector<Row> piv;
 Buffer row,tmp;
 Row used;
 int rank=0;
 Solver(int n):version(n,-1),status(n),piv(n),row(n),tmp(n){}
 void save(int j,int origin,int factor,const Row &refs){
  assert(nodes.size()<2147483647U&&links.size()+refs.size()<=2147483647U);
  version[j]=nodes.size();
  nodes.push_back({int(links.size()),origin,factor});
  for(auto r:refs)links.push_back(r);
 }
 bool reduce(int j,Buffer &buf,int c,Row& refs){
  if(!status[j]){buf.put(j,c);return false;}
  refs.emplace_back(version[j],c);
  for(auto [k,v]:piv[j])buf.put(k,I(c)*v);
  return true;
 }
 Row extra;
 void shorten(int j){
  if(status[j]!=1)return;
#ifdef CF4_FULL_SHORTEN
  extra.clear();
  for(auto [k,c]:piv[j])reduce(k,tmp,c,extra);
  piv[j].clear();
  bool closed=true;
  for(int k;(k=tmp.pop())>=0;){
   int c=mod(tmp.a[k]);tmp.a[k]=0;if(!c)continue;
   if(status[k])reduce(k,tmp,c,extra);
   else{
    piv[j].emplace_back(k,c);
    if(k>=NM)closed=false;
   }
  }
  if(!extra.empty())save(j,version[j],1,extra);
  if(closed){
#else
  extra.clear();
  for(auto [k,c]:piv[j])reduce(k,tmp,c,extra);
  if(!extra.empty())save(j,version[j],1,extra);
  if(tmp.drain(piv[j],1)){
#endif
   status[j]=2;
   if(piv[j].capacity()>3)piv[j].shrink_to_fit();
  }
 }
 void push(int origin){
  used.clear();
  for(int j;(j=row.pop())>=0;){
   int v=mod(row.a[j]);row.a[j]=0;if(!v)continue;
   shorten(j);
   if(status[j])reduce(j,row,v,used);
   else {
    assert(j>=NM);
    int q=inv(v);
    status[j]=row.drain(piv[j],P-q)?2:1;
    save(j,-origin-1,q,used);
    rank++;return;
   }
  }
 }
 void compact(int end){for(int j=NM;j<end;j++)shorten(j);}
 template<class Emit>
 void reverse(const Row &weights,int *masters,Emit emit){
  vector<int> grad(nodes.size()),check(piv.size());
  for(auto [j,c]:weights){
   check[j]=mod(I(check[j])+c);
   if(j<NM)masters[j]=mod(I(masters[j])+c);
   else {
    assert(status[j]==2);
    for(auto [k,v]:piv[j])masters[k]=mod(masters[k]+I(c)*v);
    int &g=grad[version[j]];g=mod(I(g)+c);
   }
  }
  int end=links.size();
  for(int j=int(nodes.size())-1;j>=0;j--){
   auto [start,origin,mul]=nodes[j];
   if(grad[j]){
    I c=mod(I(grad[j])*mul);
    if(origin<0){emit(-origin-1,c,check);c=-c;}
    else grad[origin]=mod(grad[origin]+c);
    for(int k=start;k<end;k++){
     auto [a,b]=links[k];
     grad[a]=mod(grad[a]+c*b);
    }
   }
   end=start;
  }
  for(int j=0;j<int(check.size());j++)assert(check[j]==(j<NM?masters[j]:0));
 }
};
