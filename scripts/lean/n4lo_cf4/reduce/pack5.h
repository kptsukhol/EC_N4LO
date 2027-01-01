#pragma once
#include "fast_bubble.h"
#include <cstdio>
#include <filesystem>

namespace cf4::pack5 {
constexpr int block=128;
struct Header {
    char magic[8]={'C','F','4','P','A','C','K','1'};
    int p,d,N,mask;
    std::uint64_t rows=0;
};
static_assert(sizeof(Header)==32&&sizeof(int)==4&&sizeof(Index)==20);

inline void check(bool ok){
    if(!ok)throw std::runtime_error("invalid or incomplete packed transfer");
}
inline void get(FILE* f,void* buf,size_t bytes){
    if(bytes)check(fread(buf,1,bytes,f)==bytes);
}
inline size_t count(FILE* f,int p,int d,int N,int m){
    Header h;
    get(f,&h,sizeof h);
    check(!std::memcmp(h.magic,"CF4PACK1",8)&&h.p==p&&h.d==d&&h.N==N&&h.mask==m&&h.rows);
    return h.rows;
}

#ifdef CF4_PACK5
class Writer {
    std::unique_ptr<FILE,int(*)(FILE*)> file;
    Header h;
    Index indices[block];
    std::vector<int> w;
    void put(const void* buf,size_t bytes){
        if(bytes)check(fwrite(buf,1,bytes,file.get())==bytes);
    }
    void flush(){
        if(w.empty())return;
        std::vector<int> den;
        int rows=w.size()/h.N;
        int width=FastBubbleSeries::prefix(w,0,den,h.N,h.p);
        int info[]={rows,width,int(den.size())};
        put(info,sizeof info);
        put(den.data(),4*den.size());
        put(indices,sizeof(Index)*rows);
        if(width<h.N)for(int r=1;r<rows;r++)
            std::memmove(w.data()+r*width,w.data()+r*h.N,width*4);
        put(w.data(),rows*width*4);
        w.clear();
    }
public:
    Writer(const std::filesystem::path& path,int p,int d,int N,int m):
        file(fopen(path.c_str(),"wb"),&fclose){
        check(file&&N>=32&&N<=128&&m>0&&m<16384);
        h.p=p;h.d=d;h.N=N;h.mask=m;
        w.reserve(block*N);
        put(&h,sizeof h);
    }
    void add(const Index& n,const int* c){
        for(int j=0;j<h.N;j++)check(unsigned(c[j])<unsigned(h.p));
        indices[w.size()/h.N]=n;
        w.insert(w.end(),c,c+h.N);
        h.rows++;
        if(w.size()==block*h.N)flush();
    }
    size_t finish(){
        flush();
        check(h.rows&&fseeko(file.get(),0,SEEK_SET)==0);
        put(&h,sizeof h);
        check(fclose(file.release())==0);
        return h.rows;
    }
};
#endif

// The first merge pass only needs exponent keys. Read the same blocks but
// restore the omitted coefficients only in the second pass.
template<class Emit>
void read(FILE* f,int p,int d,int N,int m,bool expand,Emit emit){
    check(N>=32&&N<=128);
    size_t rows=count(f,p,d,N,m);
    Index indices[block];
    int compact[block*128],dense[block*128];
    FastBubbleSeries::Prefix prefix;
    while(rows){
        int info[3];
        get(f,info,sizeof info);
        auto [n,width,k]=info;
        check(n==int(std::min<size_t>(rows,block))&&width>0&&width<=N);
        check(width==N?k==0:k>0&&k<=width+1);
        auto& den=prefix.denominator;
        den.resize(k);
        get(f,den.data(),k*4);
        if(k){
            check(den.front()==1&&den.back());
            for(int v:den)check(unsigned(v)<unsigned(p));
        }
        get(f,indices,n*sizeof(Index));
        get(f,compact,n*width*4);
        if(expand){
            for(int j=0;j<n*width;j++)check(unsigned(compact[j])<unsigned(p));
            prefix.width=width;
            prefix.restore_block(dense,compact,n,N,p);
        }
        for(int j=0;j<n;j++)emit(indices[j],expand?dense+j*N:nullptr);
        rows-=n;
    }
    check(fgetc(f)==EOF&&feof(f)&&!ferror(f));
}
}
