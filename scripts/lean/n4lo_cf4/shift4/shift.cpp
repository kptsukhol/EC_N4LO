// Reuses the unshifted solver's ordinary-symbol ideal and sparse
// transpose elimination. Keep assertions enabled for physical replay.
#ifdef NDEBUG
#error "shift4 requires assertions"
#endif
#include <bits/stdc++.h>
#include <sys/resource.h>
using namespace std;
using U=unsigned __int128;
using I=long long;
struct Unsupported:runtime_error{using runtime_error::runtime_error;};
int P,NM=0,d,eps;
vector<U> preferred;
int mod(I v){int r=v%P;return r<0?r+P:r;}
int inv(int n){assert(n);int r=1;for(int e=P-2;e;e>>=1,n=mod(I(n)*n))if(e&1)r=mod(I(r)*n);return r;}
#include "../nonplanar/trace.h"
constexpr int N=15;
int A,X,Y;
U maskA;
constexpr U topbits=((U(1)<<100)-1)/31*16;
constexpr U unit(int i){return i==N?0:U(1)<<(i*5);}
int power(U x,int i){return x>>(5*i)&31;}
int degree(U x){int n=0;for(;x;x>>=5)n+=int(x&31);return n;}
bool containsFactor(U x,U y){return !((x-y)&topbits);}
double cpu(){return double(clock())/CLOCKS_PER_SEC;}
double rss(){rusage r;getrusage(RUSAGE_SELF,&r);return r.ru_maxrss/1024.;}
struct Field{int div;vector<array<int,3>>terms;};
Field fields[30];
#include "../nonplanar/factor_gb.h"

int order[N];
struct Raw{U mon;int field,c;};
struct Op{int k,mode;vector<Raw> raw;};
vector<Op>ops;
void chart(const char*file){
 ifstream f(file);f>>A;
 if(!f||A<2||A>12)throw Unsupported("line count");
 X=A-1;Y=A;maskA=unit(A)-1;
 for(int& i:order){f>>i;assert(f&&i>=0&&i<=14);}
 if(order[X]==14)Y=N;
 int p,m;f>>p>>m;
 if(!f||p!=P||m<0)throw runtime_error("cfg mismatch");
 for(int r=0;r<m;r++){
    array<int,15> row{};for(int i=0;i<14;i++)f>>row[i];
    U x=0;
    for(int i=0;i<N;i++){
      int n=row[order[i]];
      int a=i<X?n-1:i==X?max(n,0):i==Y?max(-n,0):-n;
      if(a<0||a>1)throw Unsupported("master shape");
      x+=unit(i)*a;
    }
    if((x&~maskA)||degree(x)>1)throw Unsupported("master outside low block");
    preferred.push_back(x);
 }
 if(m&&preferred[0]!=0)throw Unsupported("missing corner");
 for(int j=0;j<20;j++){
    auto& op=fields[j];
    int n;f>>op.div>>n;
    op.terms.resize(n);
    for(auto& t:op.terms)for(int& x:t)f>>x;
    ops.push_back({-1,-1,{{0,j,1}}});
 }
 f>>m;
 while(m--){
    int k,n,mode;f>>k>>n>>mode;
    Op op{k,mode,{}};
    while(n--){
        int j,c,t;f>>j>>c>>t;
        U u=0;while(t--){int i;f>>i;u+=unit(i);}
        op.raw.push_back({u,j,c});
    }
    ops.push_back(move(op));
 }
 assert(f);
}
struct Rule{U m;vector<pair<U,int>> tail;vector<Raw> raw;};
vector<Rule> rules;
bool valid(U x){return !power(x,X)||!power(x,Y);}
void prepare(const char*file){
 lead::Ideal ideal;
 lead::Pair relation;
 relation.poly[unit(X)+unit(Y)]=1;
 if(Y<N)ideal.insert(move(relation));
 ideal.build(file);
 ifstream f(file);int n;f>>n;
 while(n--){
    int t,r;f>>t>>r; Rule g{};
    map<U,int> check;
    for(int j=0;j<t+r;j++){
        int q,c;unsigned long long a,b;f>>q>>a>>b>>c;
        U x=a+(U(b)<<55);
        if(!valid(x))continue;
        if(j<t){
            if(!g.m){assert(c==1);g.m=x;}
            else{assert(x<g.m);g.tail.emplace_back(x,c);}
            check[x]=c;
        }else{
            g.raw.push_back({x,q,c});
            for(auto[i,h,v]:fields[q].terms)if(i<A&&h>=A&&h<N){
                U y=x+unit(i)+unit(h);if(!valid(y))continue;
                auto&z=check[y];z=mod(z-I(c)*v);
            }
        }
    }
    for(auto[x,c]:check)assert(!c);
    if(g.m) rules.push_back(move(g));
 }
 assert(f);
}
void make(vector<U>&v,int n,int i,int end,U x=0){
 if(!n){v.push_back(x);return;}
 for(;i<end;i++)make(v,n-1,i,end,x+unit(i));
}
vector<U> dots[16],nums[16];
void standard(int h,int s,vector<U>&dst){
 for(U b:nums[s]){
    vector<U> avoid;
    if(power(b,Y))avoid.push_back(unit(X));
    for(auto&g:rules)if(containsFactor(b,g.m&~maskA))avoid.push_back(g.m&maskA);
    for(U a:dots[h])if(none_of(avoid.begin(),avoid.end(),[&](U x){return containsFactor(a,x);}))dst.push_back(a+b);
 }
}
struct Hash{size_t operator()(U x)const{return uint64_t(x)+(uint64_t(x>>64)*17744942398123265131ULL);}};
int fact[16],rise[16],ifact[16],irise[16];
int scale(U u,bool inverse=false){
 int z=(inverse?irise:rise)[power(u,X)];
 for(U a=u&(unit(X)-1);a;a>>=5)if((a&31)>1)z=mod(I(z)*(inverse?ifact:fact)[a&31]);
 return z;
}
int mode(U x){return power(x,X)?1:power(x,Y)?2:0;}
int nu(U x,int i){return i==X?eps+power(x,X)-power(x,Y):i<A?1+power(x,i):-power(x,i);}
int height(U x){return degree(x&maskA);}
int ranknum(U x){return degree(x&~maskA);}
U step(int i){return i<A?unit(i):-unit(i);}
U cross(U y){return valid(y)?y:y-unit(X)-unit(Y);}
template<class Emit>
void primitive(U x,int f,Emit emit){
 assert(valid(x)&&!(x&topbits));
 auto& op=fields[f];
 if(op.div)emit(x,mod(I(d)*op.div));
 for(auto [i,j,v]:op.terms)if(int z=nu(x,i)){
  U y=x+step(i);
  if(j<X&&!power(y,j))y+=16*unit(j);
  else y-=step(j);
  emit(cross(y),mod(I(v)*z));
 }
}
template<class Emit>
void equation(U x,int q,Emit emit){
 auto& op=ops[q];
 assert(op.k<0||op.mode==mode(x));
 if(q<20){primitive(x,q,emit);return;}
 vector<pair<U,int>> v;
 for(auto [u,f,c]:op.raw)primitive(x+u,f,[&](U y,int z){
    v.emplace_back(y,mod(I(c)*z));
 });
 sort(v.begin(),v.end());
 for(int i=0,j;i<int(v.size());i=j){
   I z=v[i].second;
   for(j=i+1;j<int(v.size())&&v[j].first==v[i].first;j++)z+=v[j].second;
   if(int c=mod(z)){
    U y=v[i].first;
    assert(y&topbits||(height(y)<=height(x)&&ranknum(y)<=ranknum(x)+op.k));
    emit(y,c);
   }
 }
}
struct Normal{
 unordered_map<U,Row,Hash> memo;
 Buffer tmp;
 size_t cells=0;
 Normal(const vector<U>&dst):tmp(dst.size()){
  memo.reserve(dst.size()*12);
  for(int i=0;i<int(dst.size());i++)memo[dst[i]].emplace_back(i,1);
 }
 const Row& get(U y){
  auto [it,added]=memo.try_emplace(y);
  auto&v=it->second;if(!added)return v;
  for(auto&g:rules)if(containsFactor(y,g.m)){
   vector<pair<const Row*,int>> children;
   children.reserve(g.tail.size());
   for(auto[x,c]:g.tail)if(valid(y-g.m+x)){
    auto&a=get(y-g.m+x);
    if(!a.empty())children.emplace_back(&a,c);
   }
   for(auto [a,c]:children)for(auto[j,b]:*a)tmp.put(j,I(c)*b);
   tmp.drain(v,P-1);cells+=v.size();return v;
  }
  abort();
 }
};
int H=0,S=1;
struct Loc { int k,i; };
unordered_map<U,Loc,Hash> aa,bb;
// A 32-bit reference per possible index. Allocate Taylor series in pages
// only for occupied slots. Keep one scalar coefficient for each lift.
int orders,current;
struct Series{
 static constexpr int shift=10;
 vector<unique_ptr<int[]>> pages;
 int cnt=0;
 int* at(int &j){
   if(j==0){
      if(!(cnt&1023))pages.emplace_back(new int[1024*orders]());
      if(cnt>=INT_MAX-1)throw Unsupported("coefficient slot overflow");
      j=++cnt;
   }
   return pages[(j-1)>>shift].get()+((j-1)&1023)*orders;
 }
};
struct Block{
 vector<int> pos;
 Series values;
 int &at(int j,int k){return values.at(pos[j])[k];}
 int get(int j){return pos.empty()||!pos[j]?0:at(j,current);}
};
Block layer[16][16];
Series tails;
unordered_map<U,int,Hash> spill;
struct Weight{array<int8_t,20> n;int c;};
static_assert(sizeof(Weight)==24);
U pack(const Weight& w){
 U x=0;
 for(int i=0;i<N;i++){
   int n=w.n[order[i]];
   int a=i<X?n-1:i==X?max(n,0):i==Y?max(-n,0):-n;
   if(a<0)throw runtime_error("input outside sector");
   if(a>=15)throw Unsupported("power above 14");
   x+=a*unit(i);
 }
 return x;
}
Weight unpack(U x,int c){
 Weight w{};w.c=c;
 for(int i=0;i<N;i++)if(i!=Y){
   int a=power(x,i);
   w.n[order[i]]=i<X?(a==16?0:a+1):i==X?a-power(x,Y):-a;
 }
 return w;
}
size_t size2(int h,int s){
 size_t n=dots[h].size()*nums[s].size();
 if(n>=INT_MAX)throw Unsupported("layer index overflow");
 return n;
}
U point(int h,int s,int i){return dots[h][i%dots[h].size()]+nums[s][i/dots[h].size()];}
int position(U x){
 auto [h,i]=aa.at(x&maskA);return bb.at(x&~maskA).i*dots[h].size()+i;
}
int &coef(U x,int offset=0){
 if(x&topbits)return tails.at(spill[x])[current+offset];
 auto [h,i]=aa.at(x&maskA);auto [s,j]=bb.at(x&~maskA);
 auto&v=layer[h][s];if(v.pos.empty())v.pos.resize(size2(h,s));
 return v.at(j*dots[h].size()+i,current+offset);
}
int value(U x){
 return layer[height(x)][ranknum(x)].get(position(x));
}
void sub(U x,I t,int offset=0){
 int&z=coef(x,offset);z=mod(z-t);
}
// Only build the two axis tables up to the actual input grades. Keep
// index arithmetic signed-32-bit safe even on a wide rectangular layer.
struct Singular:runtime_error{using runtime_error::runtime_error;};
void ensure(int h,int s){
 static int hdone=-1,sdone=-1;
 if(h>14||s>14)throw Unsupported("grade above 14");
 while(hdone<h){
   int i=++hdone;
   make(dots[i],i,0,A-int(Y==N));
   sort(dots[i].begin(),dots[i].end());
   for(int j=0;j<int(dots[i].size());j++)aa[dots[i][j]]={i,j};
   fact[i]=i?mod(I(fact[i-1])*i):1;
   rise[i]=i&&Y<N?mod(I(rise[i-1])*(eps+i-1)):1;
   if(!fact[i]||!rise[i])throw Singular("singular normalization at order "+to_string(i));
   ifact[i]=inv(fact[i]);irise[i]=inv(rise[i]);
 }
 while(sdone<s){
   int i=++sdone;
   make(nums[i],i,A,N);
   sort(nums[i].begin(),nums[i].end());
   for(int j=0;j<int(nums[i].size());j++)bb[nums[i][j]]={i,j};
 }
}
void input(const char*file){
 ensure(2,2);
 ifstream f(file,ios::binary);
 Weight w;
 int rows=0;
 vector<int> a(orders);
 current=0;
 while(f.read((char*)w.n.data(),20)){
   f.read((char*)a.data(),4*orders);assert(f);
   U x=pack(w);
   assert(w.n==unpack(x,0).n);
   int h=height(x),s=ranknum(x);
   H=max(H,h);S=max(S,s);
   ensure(H,S);size2(h,s);
   if(any_of(a.begin(),a.end(),[](int v){return v!=0;})){
     int* z=&coef(x);
     for(int j=0;j<orders;j++){
       assert(a[j]>=0&&a[j]<P);
       int t=z[j]+a[j];
       z[j]=t>=P?t-P:t;
     }
   }
   rows++;
 }
 assert(f.eof()&&!f.gcount());
 size_t count=0;
 for(auto&r:layer)for(auto&v:r)for(int i=0;i<int(v.pos.size());i++)count+=v.get(i)!=0;
 cerr<<"input "<<rows<<" nonzero "<<count<<" H "<<H<<" S "<<S<<" rss "<<rss()<<endl;
}
void output(const char*file){
 ofstream f(file,ios::binary);
 size_t n=0;
 auto write=[&](U x,int* c){
  if(all_of(c,c+orders,[](int z){return !z;}))return;
  auto w=unpack(x,0);
  f.write((char*)w.n.data(),20);f.write((char*)c,orders*4);
  ++n;
 };
 current=0;
 for(U x:preferred){
    int* c=&coef(x);
    write(x,c);
    cerr<<"master "<<c[0]<<" ";
 }
 for(auto&[x,i]:spill)write(x,tails.at(i));
 f.close();assert(f);
 cerr<<"emitted "<<n<<" cpu "<<cpu()<<" rss "<<rss()<<endl;
}
ofstream checkpoint;
// Subtract the coefficient of x^(r+1) due to an order-r multiple
// of an ordinary IBP. Divergence depends on d0+x and the shifted
// propagator power on epsilon0-x/2. All other coefficients are fixed.
template<class Emit>
void derivative(U x,int f,int t,Emit emit){
 if(checkpoint.is_open()&&t){
   Weight w=unpack(x,f);
   checkpoint.write((char*)&w,24);
   checkpoint.write((char*)&current,4);
   checkpoint.write((char*)&t,4);
 }
 if(current+1==orders)return;
 auto&op=fields[f];
 if(op.div)emit(x,I(t)*op.div);
 int v=mod(-I(t)*((P+1)/2));
 for(auto[i,j,c]:op.terms)if(i==X){
   U y=x+unit(X);
   if(j<X&&!power(y,j))y+=16*unit(j);
   else y-=step(j);
   emit(cross(y),I(v)*c);
 }
}
void slope(U x,int q,int t,int h,int s){
 map<U,int> higher;
 for(auto[u,f,c]:ops[q].raw){
   derivative(x+u,f,mod(I(t)*c),[&](U y,I a){
     if(y&topbits||(height(y)<=h&&ranknum(y)<=s))sub(y,a,1);
     else {int&b=higher[y];b=mod(b+a);}
   });
 }
 for(auto[y,c]:higher)assert(!c);
}
// Divide both the original weighted input and the solution residual.
// Store lifted ordinary multipliers, then replay every selected ordinary
// identity including the nominal leading terms to verify the physical row.
struct Lift{
 int h,s;
 vector<array<int,20>> seeds;
 vector<int> original;
 size_t div=0,prim=0;
 Lift(int h,int s):h(h),s(s),seeds(h?size2(h-1,s-1):0),original(size2(h,s)){
    for(int i=0;i<int(original.size());i++)original[i]=layer[h][s].get(i);
 }
 void divide(bool final){
   auto& v=layer[h][s];
   for(int k=int(v.pos.size())-1;k>=0;k--)if(int z=v.get(k)){
    U x=point(h,s,k);assert(valid(x));
    for(auto&g:rules)if(containsFactor(x,g.m)){
      I t=mod(I(z)*scale(x,true));
      v.at(k,current)=0;div++;
      U base=x-g.m;
      for(auto[u,c]:g.tail)if(valid(base+u)){
         U y=base+u;
         sub(y,t*mod(I(c)*scale(y)));
      }
      for(auto[u,j,c]:g.raw)if(valid(base+u)){
         U a=base+u;
         auto&z=seeds[position(a)][j];
         z=mod(z+t*mod(I(c)*scale(a)));
      }
      break;
    }
    if(final)assert(v.get(k)==0);
   }
 }
 void subtract(U x,I t){
   sub(x,t);
   if(!(x&topbits)&&height(x)==h&&ranknum(x)==s){
     auto&z=original[position(x)];z=mod(z-t);
   }
 }
 void replay(){
   auto&v=layer[h][s];
   for(int i=0;i<int(original.size());i++)if(original[i])v.at(i,current)=original[i];
   for(int i=0;i<int(seeds.size());i++){
     U x=point(h-1,s-1,i);
     for(int f=0;f<20;f++)if(I z=seeds[i][f]){
       primitive(x,f,[&](U y,int c){sub(y,z*c);});
       derivative(x,f,z,[&](U y,I a){sub(y,a,1);});
       ++prim;
     }
   }
   for(int i=0;i<int(v.pos.size());i++)assert(!v.get(i));
   if(!current)cerr<<"replay div "<<div<<" primitive "<<prim<<" spill "<<spill.size()<<" cpu "<<cpu()<<" rss "<<rss()<<endl;
 }
};
#ifdef CF4_JET
#include "fast.h"
#endif
bool high(int h,int s){
 vector<U> dst,v[3];
 standard(h,s,dst);
 for(int i=0;i<=2;i++)if(i<=s)standard(h,s-i,v[i]);
 NM=0;
 Solver sys(dst.size());
 auto normal=make_unique<Normal>(dst);
 for(int q=20;q<int(ops.size());q++){
  auto&op=ops[q];
  auto&seeds=v[op.k];
  if(op.k==2&&q>20&&ops[q-1].k<2)cerr<<"k1 missing "<<int(dst.size())-sys.rank<<" cpu "<<cpu()<<endl;
  for(int i=0;i<int(seeds.size());i++){
   U x=seeds[i];if(mode(x)!=op.mode)continue;
   equation(x,q,[&](U y,int c){
    if(y&topbits||height(y)!=h||ranknum(y)!=s)return;
    c=mod(I(c)*scale(y,true));
    for(auto[j,a]:normal->get(y))sys.row.put(j,I(c)*a);
   });
   if(i*ops.size()+q>=INT_MAX)throw Unsupported("high seed index overflow");
   sys.push(i*ops.size()+q);
   if(sys.rank==int(dst.size()))break;
  }
  if(sys.rank==int(dst.size()))break;
 }
 cerr<<"h"<<h<<" s"<<s<<" basis "<<dst.size()<<" missing "<<int(dst.size())-sys.rank<<" links "<<sys.links.size()<<" memo "<<normal->memo.size()<<" nnz "<<normal->cells<<" cpu "<<cpu()<<" rss "<<rss()<<endl;
 if(sys.rank!=int(dst.size()))return false;
 sys.compact(dst.size());
#ifdef CF4_JET
 if(orders>=8&&!checkpoint.is_open()){
    JetLift(h,s).solve(sys,dst,v,*normal);
    layer[h][s]=Block{};
    return true;
 }
#endif
 for(current=0;current<orders;current++){
 Lift lift(h,s);
 lift.divide(false);
 Row w;
 for(int j=0;j<int(dst.size());j++)if(int c=value(dst[j]))w.emplace_back(j,mod(I(c)*scale(dst[j],true)));
 sys.reverse(w,nullptr,[&](int id,I t,auto&check){
   int q=id%ops.size();U x=v[ops[q].k][id/ops.size()];
   slope(x,q,t,h,s);
   equation(x,q,[&](U y,int c){
     lift.subtract(y,t*c);
     if(y&topbits||height(y)!=h||ranknum(y)!=s)return;
     I b=mod(t*mod(I(c)*scale(y,true)));
     for(auto[j,a]:normal->get(y))check[j]=mod(check[j]-b*a);
   });
 });
 lift.divide(true);
 lift.replay();
 }
 layer[h][s]=Block{};
 return true;
}
// The lowest numerator ranks mix through the constant p^2 slot. Couple
// the h=0,1 layers as well to match the preferred corner/dotted masters,
// or to reduce the corner itself for sectors with no master.
bool low(int hi,int limit=1,int lo=-1){
 if(lo<0)lo=hi;
 vector<U> dst,seeds;
 unordered_map<U,int,Hash> idx;
 for(int h=max(0,lo-1);h<=hi;h++)for(int k=0;k<=limit;k++){
   for(U b:nums[k])for(U a:dots[h])if(valid(a+b)){
     seeds.push_back(a+b);
     if(h>=lo){idx[a+b]=dst.size();dst.push_back(a+b);}
   }
 }
 NM=0;Solver sys(dst.size());
 vector<char> keep(dst.size());
 int required=dst.size();
 for(U x:preferred)if(height(x)>=lo&&height(x)<=hi){keep[idx.at(x)]=1;--required;}
 for(int k=0;k<=limit;k++)for(int q=0;q<int(ops.size())&&sys.rank<required;q++){
   auto&op=ops[q];if(op.k>k)break;
   for(int i=0;i<int(seeds.size());i++){
      U x=seeds[i];
      if(q>=20){
        if(op.mode!=mode(x)||height(x)<lo||ranknum(x)+op.k!=k)continue;
      }else if(height(x)==hi||ranknum(x)+1!=k)continue;
      equation(x,q,[&](U y,int c){
       if(y&topbits||height(y)<lo)return;
       int j=idx.at(y);if(!keep[j])sys.row.put(j,c);
      });
      if(i*ops.size()+q>=INT_MAX)throw Unsupported("low seed index overflow");
      sys.push(i*ops.size()+q);
      if(sys.rank==required)break;
   }
 }
 cerr<<"low h"<<lo<<".."<<hi<<" s"<<limit<<" basis "<<dst.size()<<" missing "<<required-sys.rank<<" links "<<sys.links.size()<<" cpu "<<cpu()<<" rss "<<rss()<<endl;
 if(sys.rank!=required)return false;
 sys.compact(dst.size());
 for(current=0;current<orders;current++){
   Row w;
   for(int j=0;j<int(dst.size());j++)if(!keep[j])if(int c=value(dst[j]))w.emplace_back(j,c);
   sys.reverse(w,nullptr,[&](int id,I t,auto&check){
     int q=id%ops.size();U x=seeds[id/ops.size()];
     slope(x,q,t,hi,limit);
     equation(x,q,[&](U y,int c){
       sub(y,t*c);
       if(y&topbits||height(y)<lo)return;
       int j=idx.at(y);if(!keep[j])check[j]=mod(check[j]-t*c);
     });
   });
   for(int j=0;j<int(dst.size());j++)if(!keep[j])assert(!value(dst[j]));
 }
 for(int h=lo;h<=hi;h++)for(int k=0;k<=limit;k++)if(k||required==int(dst.size()))layer[h][k]=Block{};
 return true;
}
int main(int argc,char** argv)try{
 if(argc!=7&&argc!=8)throw runtime_error("shift p d cfg ideal in out [N]");
 orders=argc==8?stoi(argv[7]):1;assert(orders>=1&&orders<=128);
 if(auto file=getenv("CF4_TRACE")){checkpoint.open(file,ios::binary);assert(checkpoint);}
 P=stoi(argv[1]);d=stoi(argv[2]);
 assert(P>2&&P<(1<<30)&&d>0&&d<P);
 eps=mod(I(4-d)*inv(2));
 chart(argv[3]);prepare(argv[4]);
 input(argv[5]);
 for(int h=H;h>=0;h--){
   for(int s=S;s>1;s--)if(!layer[h][s].pos.empty()&&!high(h,s))throw Unsupported("high rank");
   if(h>=2&&!low(h)&&!low(h,2))throw Unsupported("low rank");
 }
 if(!low(1,1,0)&&!low(1,2,0)&&!low(2,2,0))throw Unsupported("terminal rank");
 if(checkpoint.is_open()){checkpoint.close();assert(checkpoint);}
 output(argv[6]);
 return 0;
}catch(Singular&e){
 cerr<<e.what()<<endl;return 43;
}catch(Unsupported&e){
 cerr<<"unsupported "<<e.what()<<endl;return 42;
}
