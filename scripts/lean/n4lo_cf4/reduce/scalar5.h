#pragma once
#include "../source/collect.h"
#include "native.h"

// Each frame expands to ordinary scalar rows. End the frame at every
// mask boundary so another mask can append to the same child later.
namespace scalar5 {
using cf4_collect::checked;
constexpr size_t block=32768;
class Writer {
    std::unique_ptr<ZSTD_CCtx,decltype(&ZSTD_freeCCtx)> ctx{ZSTD_createCCtx(),ZSTD_freeCCtx};
    std::vector<cf4::Weight> rows;
    std::vector<char> bytes;
public:
    Writer():bytes(ZSTD_compressBound(block*sizeof(cf4::Weight))){
        if(!ctx)throw std::bad_alloc();
        checked(ZSTD_CCtx_setParameter(ctx.get(),ZSTD_c_compressionLevel,1));
        checked(ZSTD_CCtx_setParameter(ctx.get(),ZSTD_c_checksumFlag,1));
        rows.reserve(block);
    }
    void flush(FILE* file){
        if(rows.empty())return;
        size_t n=checked(ZSTD_compress2(ctx.get(),bytes.data(),bytes.size(),
                                       rows.data(),rows.size()*sizeof(cf4::Weight)));
        if(fwrite(bytes.data(),1,n,file)!=n)throw std::runtime_error("scalar write failed");
        rows.clear();
    }
    void put(FILE* file,const cf4::Index& n,int c){
        rows.push_back({n,c});
        if(rows.size()==block)flush(file);
    }
};

template<class Emit>
size_t read(const std::filesystem::path& path,int p,Emit emit){
    std::ifstream file(path,std::ios::binary);
    if(!file)throw std::runtime_error("missing scalar file");
    file.exceptions(std::ios::badbit);
    std::unique_ptr<ZSTD_DCtx,decltype(&ZSTD_freeDCtx)> ctx{ZSTD_createDCtx(),ZSTD_freeDCtx};
    if(!ctx)throw std::bad_alloc();
    checked(ZSTD_DCtx_setParameter(ctx.get(),ZSTD_d_windowLogMax,20));
    std::vector<char> bytes(ZSTD_DStreamInSize());
    std::vector<cf4::Weight> rows(block);
    ZSTD_outBuffer output{rows.data(),block*sizeof(cf4::Weight),0};
    size_t count=0,remaining=1;
    while(file.read(bytes.data(),bytes.size())||file.gcount()){
        ZSTD_inBuffer input{bytes.data(),size_t(file.gcount()),0};
        while(input.pos<input.size){
            auto before=input.pos;
            remaining=checked(ZSTD_decompressStream(ctx.get(),&output,&input));
            if(before==input.pos)throw std::runtime_error("oversize scalar frame");
            if(remaining)continue;
            if(!output.pos||output.pos%sizeof(cf4::Weight))
                throw std::runtime_error("invalid scalar frame");
            for(size_t j=0;j<output.pos/sizeof(cf4::Weight);j++){
                const auto& r=rows[j];
                assert(unsigned(r.c)<unsigned(p));
                emit(r.n,&r.c);
                ++count;
            }
            output.pos=0;
        }
    }
    if(remaining)throw std::runtime_error("truncated scalar file");
    return count;
}
}
