#include <bits/stdc++.h>
#ifndef CF4_PACK5
#define CF4_PACK5
#endif
#include "triangle_series.h"
#include "pack5.h"
#include "dispatch.h"
#include "map.h"
#ifdef CF4_SCALAR_ZSTD
#include "scalar5.h"
#endif
#ifndef CF4_TRIANGLE_MIB
#define CF4_TRIANGLE_MIB 512
#endif
static_assert(CF4_TRIANGLE_MIB>0);
using namespace std;
using namespace cf4;
namespace fs=std::filesystem;

#include "flow.h"
static int sector(const Index& n,int delta) {
    int mask=delta<0?0:1<<delta;
    for(int i=0;i<14;i++) mask|=(n[i]>0)<<i;
    assert(mask<2048);
    return mask;
}
#include "shift.h"

// Packed five-to-four-loop streams. Two unused exponent slots in the
// first row of each partition store minus the prefix and denominator sizes.
template<class Emit>
static size_t unpack(const vector<const char*>& paths,int N,int delta,int m,bool expand,Emit consume){
    size_t count=0;
    for(auto path:paths){
        File f(fopen(path,"rb"));assert(f);
        FastBubbleSeries::Prefix prefix;
        // A new header may change the recurrence before a tile fills.
        constexpr int lanes=16;
        Index n,indices[lanes];
        int used=0,compact[128*lanes],full[128*lanes];
        auto flush=[&](){
            if(!used)return;
            prefix.restore_block(full,compact,used,N,cut::P);
            for(int i=0;i<used;++i)consume(indices[i],full+i*N);
            used=0;
        };
        while(size_t len=fread(n.data(),1,20,f.get())){
            assert(len==20);
            if(n[19]<0){
                flush();
                prefix.width=-n[19];
                int k=-n[18];
                n[18]=n[19]=0;
                assert(prefix.width<=N&&k>=0&&k<=N&&(k==0)==(prefix.width==N));
                prefix.denominator.resize(k);
                if(k){
                    assert(fread(prefix.denominator.data(),4,k,f.get())==unsigned(k));
                    assert(prefix.denominator.front()==1);
                    for(int v:prefix.denominator)assert(unsigned(v)<unsigned(cut::P));
                }
            }
            assert(prefix.width&&all_of(n.begin()+14,n.end(),[](int v){return !v;}));
            assert(sector(n,delta)==m);
            int* c=compact+used*prefix.width;
            assert(fread(c,4,prefix.width,f.get())==unsigned(prefix.width));
            if(expand)for(int i=0;i<prefix.width;i++)assert(unsigned(c[i])<unsigned(cut::P));
            if(expand&&prefix.width<N){
                indices[used++]=n;
                if(used==lanes)flush();
            }else consume(n,c);
            count++;
        }
        flush();
        assert(prefix.width&&feof(f.get())&&!ferror(f.get()));
    }
    return count;
}

int main(int argc,char** argv){
    if(argc==2&&string(argv[1])=="--scalar-zstd"){
#ifdef CF4_SCALAR_ZSTD
        cout<<"CF4_SCALAR_ZSTD 1\n";
#endif
        return 0;
    }
    assert(argc>=6);
    bool train=getenv("CF4_TRAIN");
    string path=argv[1];
    int p=stoi(argv[2]),d=stoi(argv[3]),N=stoi(argv[4]);
    assert(2<p&&p<(1<<30)&&0<d&&d<p&&N>0&&N<=128);
    cut::P=p;cut::reciprocal=(cut::U(1)<<64)/p;
    ifstream spec(path+".route");
    int delta,sectors;
    spec>>delta>>sectors;
    assert(spec&&-1<=delta&&delta<11&&0<sectors&&sectors<2048);
    vector<int> order(sectors);
    vector<bool> active(2048);
    int prev=2048;
    for(int& mask:order){
        spec>>mask;
        assert(mask>0&&mask<prev&&(delta<0||mask>>delta&1));
        prev=mask;active[mask]=true;
    }
    fs::path dst(argv[5]);
    assert(fs::create_directory(dst));
    // Native m4 children first stop at every residual sector. Later passes
    // solve one line count at a time, in the chosen representative chart.
    int level=getenv("CF4_LEVEL")?stoi(getenv("CF4_LEVEL")):0;
    ifstream maps;
    int left=0;
    map<pair<int,int>,File> pending;
    map<pair<int,int>,size_t> transferred;
    using Support=FastBubbleSeries::ChildSupport;
    vector<Support> lower;
    map<int,Support> targets;
    map<tuple<int,int,int>,unique_ptr<pack5::Writer>> blocks;
    map<int,unique_ptr<pack5::Writer>> transfers;
    fs::path routes;
    if(getenv("CF4_PRUNE")){
        assert(level&&getenv("CF4_CHILD5")&&string(getenv("CF4_PRUNE"))=="1");
        routes=getenv("CF4_CHILD5");
        ifstream in(routes/"lower.route");
        int charts;in>>charts;assert(in&&charts>0);
        lower.reserve(charts);
        string line;
        for(int i=0;i<charts;i++){
            lower.emplace_back(in,i);
            getline(in,line);
            for(int j=0;j<12;j++)getline(in,line); // route3.py IBP operators
        }
        in>>line;assert(in&&line=="END");
    }
    auto side=dst.parent_path()/"side";
    if(level){
        assert(argc>6&&level>=5&&level<=12&&!train);
        maps.open(path+".map4");
        maps>>left;assert(maps&&left>=0);
        assert(fs::create_directory(side));
    }
    vector<Bucket> work(2048);
    vector<Queue> queued(2048);
    vector<vector<const char*>> packed(2048);
    size_t available=Queue::budget(N);
    auto receive=[&](int m,const Index& n,const int* c){
        // Scalar controls also receive hundreds of millions of repeated rows.
        if(level)queued[m].put(work[m],available,n,c,N);
        else work[m].add(n,c,N);
    };
    size_t kept=0,raw=0;
    if(argc>6){
        for(int i=6;i<argc;i++){
            string ext=fs::path(argv[i]).extension();
            if(ext!=".zst"&&(ext.rfind(".f",0)==0||ext.rfind(".z",0)==0)){
                int m=stoi(ext.substr(2));
                assert(level&&N>1&&m>0&&m<2048&&active[m]&&__builtin_popcount(m)<=level);
                assert(ext==(level==12?".f":".z")+to_string(m));
                packed[m].push_back(argv[i]);
                continue;
            }
            auto accept=[&](const Index& n,const int* c){
                assert(all_of(n.begin()+14,n.end(),[](int x){return !x;}));
                int m=sector(n,delta);
                ++raw;
                if(active[m]){
                    if(level)assert(__builtin_popcount(m)<=level);
                    receive(m,n,c);kept++;
                }
            };
            if(ext==".zst"){
#ifdef CF4_SCALAR_ZSTD
                assert(N==1&&(!level||level==12));
                scalar5::read(argv[i],p,accept);
#else
                throw runtime_error("compressed scalar input requires CF4_SCALAR_ZSTD");
#endif
            }else inputs(i,i+1,argv,N,accept);
        }
    }
#ifdef CF4_SCALAR_ZSTD
    else if(delta==-1){
        // Unshifted four-loop source. Keep the ten polynomial coefficients
        // per row until its sector is reached, even for a long Taylor field.
        assert(!level);
        read_collected(path,[&](const auto& powers,const Poly& poly){
            Direct x{};
            static_assert(degree_count>=std::tuple_size_v<Poly>);
            copy(powers.begin(),powers.end(),x.n.begin());
            assert(all_of(x.n.begin()+14,x.n.end(),[](int i){return !i;}));
            int mask=sector(x.n,delta);
            assert(active[mask]);
            for(size_t i=0;i<poly.size();++i)x.a[i]=cut::mod(poly[i]);
            for(int t=0;t<min(N,9);t++)for(int i=8;i>=t;i--)
                x.a[i]=cut::mod(x.a[i]+1LL*d*x.a[i+1]);
            work[mask].source.push_back(x);
            ++raw;
            ++kept;
        });
    }
#endif
    else{
        assert(delta>=0&&delta<11);
        FILE* f=fopen((path+".txt").c_str(),"r");assert(f);
        char buf[2048];
        while(fgets(buf,sizeof(buf),f)){
            char* s=buf;
            Index n{};
            for(int i=0;i<14;i++)n[i]=strtol(s,&s,10);
            int mask=sector(n,delta);
            ++raw;
            if(!active[mask])continue;
            Direct x{n,{}};
            for(auto& a:x.a)a=cut::mod(strtoll(s,&s,10));
            assert(*s==' '&&s[1]=='\n');
            for(int t=0;t<min(N,12);t++)for(int i=11;i>=t;i--)
                x.a[i]=cut::mod(x.a[i]+1LL*d*x.a[i+1]);
            work[mask].source.push_back(x);
            kept++;
        }
        assert(feof(f));fclose(f);
    }
    fprintf(stderr,"input %zu/%zu cpu %.2f\n",kept,raw,cpu());
    size_t counts[256]{},tail=0,master=0;
    ofstream direct(dst/"master",ios::binary);
    for(int mask:order) {
        vector<Index> ns;
        vector<int> w;
        auto& files=packed[mask];
        size_t reserved=work[mask].pinches.capacity();
        if(files.empty())queued[mask].merge(work[mask],ns,w,N);
        else{
            auto& tmp=queued[mask].tmp;
            size_t count=0;
            work[mask].merge(ns,w,N,[&](auto consume){
                // The first pass needs only the indices.
                size_t rows=0;
                if(level==12)rows=unpack(files,N,delta,mask,!ns.empty(),consume);
                else for(auto file:files){
                    File f(fopen(file,"rb"));assert(f);
                    pack5::read(f.get(),p,d,N,mask,!ns.empty(),[&](const Index& n,const int* c){
                        assert(all_of(n.begin()+14,n.end(),[](int v){return !v;}));
                        assert(sector(n,delta)==mask);
                        consume(n,c);rows++;
                    });
                }
                assert(!count||count==rows);count=rows;
                if(tmp){
                    assert(fseeko(tmp.get(),0,SEEK_SET)==0);
                    read(tmp.get(),N,consume);
                }
            });
            tmp.reset();
            raw+=count;kept+=count;
        }
        if(level)available+=reserved;
        char type;spec>>type;assert(spec);
        size_t pinches=0;
        auto write=[&](ofstream& out,int gid,const Index& n,const int* c){
            out.write((char*)&gid,4);
            out.write((char*)n.data(),20);
            out.write((char*)c,4*N);
        };
        auto emit=[&](const Index& n,const int* c){
            int target=sector(n,delta);
            assert((target&mask)==target);
            if(target==mask) {assert(type=='Q');write(direct,-mask,n,c);master++;return;}
            if(active[target]){receive(target,n,c);pinches++;}
        };
        if(type=='T')TriangleSeries(spec,p,d,N,size_t(CF4_TRIANGLE_MIB)<<20).reduce(ns,w,emit);
        else if(type=='B'||type=='C'){
            FastBubbleSeries bubble(spec,p,d,N);
            if(type=='C'){
                int x=bubble.carpet_slot();
                // Exchange the angular frame. Insert (old p^2)^(-beta)
                // before the ISPs. The beta slope is held in the route.
                for(auto& n:ns) {
                    int b=10-accumulate(n.begin(),n.begin()+14,0);
                    assert(-127<=b&&b<=127);
                    move_backward(n.begin()+x,n.begin()+14,n.begin()+15);
                    n[x]=b;
                }
            }
            int gid;spec>>gid;assert(spec&&gid>=0);
            if(train)continue;
            const Support* child=lower.empty()?nullptr:&lower.at(gid);
            auto path=dst/to_string(gid);
            bool pack=child&&N>=32;
            ofstream out;
            if(!pack)out.open(path,ios::binary|ios::app);
            bubble.reduce(ns,w,[&](const Index& n,const int* c){
                assert(!child||child->active.at(child->fixed|::mask(n)));
                if(pack){
                    auto& f=transfers[gid];
                    if(!f)f=make_unique<pack5::Writer>(path.string()+".z",p,d,N,gid+1);
                    f->add(n,c);
                }else write(out,gid,n,c);
                tail++;
            },child);
            if(!pack){out.close();assert(out);}
        }else{
            assert(type=='Q');
            cut::Cut q(spec,p,d);assert(q.delta==delta&&q.mask==mask);
            auto quotient=[&](){
                if(!shifted(dst,q,ns,w,N,emit))solve(path,q,ns,w,N,emit);
            };
            if(!level)quotient();
            else {
                int m,gid,other;
                maps>>m>>gid>>other;
                int lines=__builtin_popcount(mask);
                assert(maps&&left-->0&&m==mask&&gid>=0&&__builtin_popcount(other)==lines);
                MapSeries transform(maps,p,N);
                if(!ns.empty()){
                    if(lines==level){
                        assert(to_string(gid)==fs::path(path).filename()&&mask==other);
                        quotient();
                    }else if(!lower.empty()&&N>=32){
                        assert(lines<level);
                        if(!targets.count(gid)){
                            ifstream in(routes/(to_string(gid)+".route"));
                            targets.try_emplace(gid,in);
                        }
                        const auto& target=targets.at(gid);
                        assert(target.active.at(other));
                        transform.reduce(ns,w,[&](const Index& n,const int* c){
                            int m=target.fixed|::mask(n);
                            assert((m&other)==m);
                            if(!target.active[m])return;
                            auto& f=blocks[{lines,gid,m}];
                            if(!f){
                                string name=to_string(lines)+"."+to_string(gid)+".z"+to_string(m);
                                f=make_unique<pack5::Writer>(side/name,p,d,N,m);
                            }
                            f->add(n,c);
                        });
                    }else{
                        assert(lines<level);
                        auto key=make_pair(lines,gid);
                        auto& f=pending[key];
                        if(!f){
                            auto name=to_string(lines)+"."+to_string(gid);
                            f.reset(fopen((side/name).c_str(),"wb"));assert(f);
                        }
                        transform.reduce(ns,w,[&](const Index& n,const int* c){
                            ::write(f.get(),n,c,N);transferred[key]++;
                        });
                    }
                }
            }
        }
        counts[int(type)]+=ns.size();
        if(type=='C')counts['B']+=ns.size();
        if(type!='B')fprintf(stderr,"%c %d %zu -> %zu cpu %.2f\n",type,mask,ns.size(),pinches,cpu());
    }
    direct.close();assert(direct);
    string end;spec>>end;assert(end=="END");
    if(train)return 0; // No downstream result until all bubbles are evaluated.
    if(level){
        assert(left==0&&!(maps>>end));
        for(auto& [gid,f]:transfers)f->finish();
        ofstream manifest(side/"done");
        for(auto& [key,f]:blocks){
            auto [lines,gid,m]=key;
            auto name=to_string(lines)+"."+to_string(gid)+".z"+to_string(m);
            size_t rows=f->finish();
            manifest<<name<<" "<<rows<<" "<<fs::file_size(side/name)<<"\n";
        }
        for(auto& [key,f]:pending){
            assert(fclose(f.release())==0);
            auto name=to_string(key.first)+"."+to_string(key.second);
            assert(fs::file_size(side/name)==transferred[key]*(20+4*N));
            manifest<<name<<" "<<transferred[key]<<"\n";
        }
        manifest.close();assert(manifest);
        path+="/"+to_string(level);
    }
    fprintf(stderr,"B %zu -> %zu T %zu Q %zu masters %zu cpu %.2f\n",counts['B'],tail,counts['T'],counts['Q'],master,cpu());
    ofstream stamp(dst/"done");
    stamp<<path<<" "<<p<<" "<<d<<" "<<N<<" "<<raw<<" "<<kept<<" "<<master<<" "<<tail<<"\n";
    stamp.close();assert(stamp);
}
