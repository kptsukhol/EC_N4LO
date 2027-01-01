#pragma once
using File=unique_ptr<FILE,cut::RefStream::Close>;
static double cpu(){return double(clock())/CLOCKS_PER_SEC;}
static int mask(const Index& n){
    int m=0;
    for(int j=0;j<14;j++)m|=int(n[j]>0)<<j;
    for(int j=14;j<20;j++)assert(n[j]<=0);
    return m;
}
static void write(FILE* f,const Index& n,const int* c,int N){
    if(fwrite(n.data(),1,20,f)!=20 || fwrite(c,4,N,f)!=unsigned(N))
        throw runtime_error("write failed");
}
template<class Emit> void read(FILE* f,int N,Emit emit){
    Index n;
    int c[128];
    while(size_t r=fread(n.data(),1,20,f)){
        assert(r==20&&fread(c,4,N,f)==unsigned(N));
        for(int j=0;j<N;j++)assert(unsigned(c[j])<unsigned(cut::P));
        emit(n,c);
    }
    assert(feof(f)&&!ferror(f));
}
struct Queue {
    File tmp;
    static size_t budget(int N){return (32u<<20)/(20+4*N);}
    void put(const Index& n,const int* c,int N){
        if(!tmp){tmp.reset(cut::RefStream::temporary());if(!tmp)throw runtime_error("cannot create temporary");}
        write(tmp.get(),n,c,N);
    }
    // Only for queues consumed by Bucket::merge, which sorts and sums
    // resident and spilled rows together. Charge capacity across all masks.
    void put(Bucket& b,size_t& available,const Index& n,const int* c,int N){
        size_t cap=b.pinches.capacity();
        if(b.pinches.size()==cap){
            if(!available)return put(n,c,N);
            size_t grow=min(available,max(size_t(16),cap));
            b.pinches.reserve(cap+grow);
            b.w.reserve((cap+grow)*N);
            available-=grow;
        }
        for(int j=0;j<N;j++)assert(unsigned(c[j])<unsigned(cut::P));
        b.add(n,c,N);
    }
    template<class Emit> void drain(int N,Emit emit){
        if(!tmp)return;
        assert(fseeko(tmp.get(),0,SEEK_SET)==0);
        read(tmp.get(),N,emit);
        tmp.reset();
    }
    void merge(Bucket& b,vector<Index>& ns,vector<int>& w,int N){
        if(!tmp)return b.merge(ns,w,N);
        auto bytes=ftello(tmp.get());
        assert(bytes>=0&&bytes%(20+4*N)==0);
        if(bytes+b.pinches.size()*(20+4*N)<=(256LL<<20)){
            auto rows=bytes/(20+4*N);
            b.pinches.reserve(b.pinches.size()+rows);
            b.w.reserve(b.w.size()+rows*N);
            drain(N,[&](const Index& n,const int* c){b.add(n,c,N);});
            return b.merge(ns,w,N);
        }
        // Count unique indices before allocating a large coefficient array.
        b.merge(ns,w,N,[&](auto consume){
            assert(fseeko(tmp.get(),0,SEEK_SET)==0);
            read(tmp.get(),N,consume);
            assert(ftello(tmp.get())==bytes);
        });
        tmp.reset();
    }
};
// A signed change of variables can turn a low mask into a higher numbered
// one. Its pinches always have fewer active lines than the original mask.
struct Descending {
    bool operator()(int a,int b)const{
        int x=__builtin_popcount(a),y=__builtin_popcount(b);
        return x!=y?x>y:a>b;
    }
};
template<class Emit> void inputs(int begin,int argc,char** argv,int N,Emit emit){
    for(int i=begin;i<argc;i++){
        File f(fopen(argv[i],"rb"));assert(f);
        read(f.get(),N,emit);
    }
}
