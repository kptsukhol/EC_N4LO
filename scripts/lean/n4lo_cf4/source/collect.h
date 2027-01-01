#pragma once
#include "common.h"
#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <queue>
#include <stdexcept>
#include <zstd.h>

#if __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "CF4 scalar files use little endian int64"
#endif

namespace cf4_collect {
namespace fs=std::filesystem;
using Powers=std::array<int,20>;

// Link with -lzstd. One checksummed frame in PREFIX.zst, published by finish().
// After the magic, each record is 20 signed bytes then ten little-endian int64
// coefficients ascending in d, sorted by sector then signed lexicographic powers.
constexpr char magic[]="CF4J1LE";
constexpr size_t width=20+sizeof(Poly), block=4096*width;
static_assert(width==100);
inline size_t checked(size_t result) {
    if (ZSTD_isError(result)) throw std::runtime_error(ZSTD_getErrorName(result));
    return result;
}

struct Key {
    std::array<int8_t,20> n;
    uint16_t sector;
    void classify() {
        sector=0;
        for(int i=0;i<14;i++) sector|=(n[i]>0)<<i;
    }
    bool operator<(const Key& other) const {
        return sector==other.sector ? n<other.n : sector<other.sector;
    }
    uint32_t hash() const {
        uint64_t a,b;
        uint32_t c;
        std::memcpy(&a,n.data(),8);
        std::memcpy(&b,n.data()+8,8);
        std::memcpy(&c,n.data()+16,4);
        a=a*0x9e3779b97f4a7c15ULL+b;
        a=((a^(a>>31))*0xd6e8feb86659fd93ULL+c)*0x94d049bb133111ebULL;
        return a>>32;
    }
};
struct Row {
    Key key;
    Poly poly;
    void add(const Poly& coeff) {
        for(size_t i=0;i<poly.size();i++)
            if(__builtin_add_overflow(poly[i],coeff[i],&poly[i]))
                throw std::overflow_error("CF4 scalar coefficient overflow");
    }
};

class Writer {
    std::ofstream out;
    std::unique_ptr<ZSTD_CCtx,decltype(&ZSTD_freeCCtx)> ctx{ZSTD_createCCtx(),ZSTD_freeCCtx};
    std::vector<char> bytes=std::vector<char>(block+sizeof(magic));
    std::vector<char> buf=std::vector<char>(ZSTD_CStreamOutSize());
    size_t used=sizeof(magic);

    void flush(bool last) {
        ZSTD_inBuffer input{bytes.data(),used,0};
        size_t remaining;
        do {
            ZSTD_outBuffer output{buf.data(),buf.size(),0};
            remaining=checked(ZSTD_compressStream2(ctx.get(),&output,&input,last?ZSTD_e_end:ZSTD_e_continue));
            out.write(buf.data(),output.pos);
        } while(input.pos<input.size || (last && remaining));
        used=0;
    }
public:
    uint64_t count=0;
    explicit Writer(const fs::path& path) {
        if (!ctx) throw std::bad_alloc();
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.open(path,std::ios::binary);
        checked(ZSTD_CCtx_setParameter(ctx.get(),ZSTD_c_compressionLevel,1));
        checked(ZSTD_CCtx_setParameter(ctx.get(),ZSTD_c_checksumFlag,1));
        std::memcpy(bytes.data(),magic,sizeof(magic));
    }
    void put(const Row& row) {
        if(row.poly==Poly{}) return;
        if(used>=block) flush(false);
        std::memcpy(bytes.data()+used,row.key.n.data(),20);
        std::memcpy(bytes.data()+used+20,row.poly.data(),sizeof(Poly));
        used+=width;
        ++count;
    }
    void finish() { flush(true); out.close(); }
};

class Reader {
    std::ifstream in;
    std::unique_ptr<ZSTD_DCtx,decltype(&ZSTD_freeDCtx)> ctx{ZSTD_createDCtx(),ZSTD_freeDCtx};
    std::vector<char> raw=std::vector<char>(block+sizeof(magic));
    std::vector<char> buf=std::vector<char>(ZSTD_DStreamInSize());
    ZSTD_inBuffer input{buf.data(),0,0};
    size_t offset=0, size=0;
    bool first=true, ended=false;

    void fill() {
        offset=first ? sizeof(magic) : 0;
        ZSTD_outBuffer output{raw.data(),block+offset,0};
        while(output.pos<output.size) {
            if(input.pos==input.size) {
                in.read(buf.data(),buf.size());
                input.size=in.gcount();
                input.pos=0;
                if (!input.size) throw std::runtime_error("truncated CF4 frame");
            }
            if (!checked(ZSTD_decompressStream(ctx.get(),&output,&input))) {
                if(input.pos!=input.size || in.peek()!=EOF) throw std::runtime_error("trailing CF4 bytes");
                ended=true;
                break;
            }
        }
        size=output.pos;
        if(size<offset || (size-offset)%width ||
           (first && std::memcmp(raw.data(),magic,offset)))
            throw std::runtime_error("invalid CF4 frame");
        first=false;
    }
public:
    Row row{};
    explicit Reader(const fs::path& path):in(path,std::ios::binary) {
        if (!in) throw std::runtime_error("cannot read "+path.string());
        if (!ctx) throw std::bad_alloc();
        in.exceptions(std::ios::badbit);
        checked(ZSTD_DCtx_setParameter(ctx.get(),ZSTD_d_windowLogMax,20));
    }
    bool next() {
        bool previous=!first;
        if(offset==size && !ended) fill();
        if(offset==size) return false;
        auto old=row.key;
        std::memcpy(row.key.n.data(),raw.data()+offset,20);
        std::memcpy(row.poly.data(),raw.data()+offset+20,sizeof(Poly));
        row.key.classify();
        if((previous && !(old<row.key)) || row.poly==Poly{})
            throw std::runtime_error("duplicate, unsorted or zero CF4 row");
        offset+=width;
        return true;
    }
};
}

// 8M distinct rows at 104 bytes plus 16M uint32 buckets = 896 MiB.
// Release these before the merge, which streams one reader per run (at most
// 120 readers for a billion input rows at the default chunk size).
class Collector {
    using Key=cf4_collect::Key;
    using Row=cf4_collect::Row;
    using Path=std::filesystem::path;
    Path file, temp;
    size_t capacity;
    std::vector<Row> rows;
    std::vector<uint32_t> buckets;
    bool active=true;

    Path part(size_t i) const { return temp/std::to_string(i); }
    uint64_t spill() {
        std::sort(rows.begin(),rows.end(),[](auto& a,auto& b){return a.key<b.key;});
        cf4_collect::Writer out(part(chunks));
        for(auto& r:rows) out.put(r);
        out.finish();
        ++chunks;
        rows.clear();
        std::fill(buckets.begin(),buckets.end(),0);
        return out.count;
    }

    void merge(const Path& path) {
        using Reader=cf4_collect::Reader;
        auto later=[](Reader* a,Reader* b){return b->row.key<a->row.key;};
        std::priority_queue<Reader*,std::vector<Reader*>,decltype(later)> heap(later);
        std::vector<std::unique_ptr<Reader>> sources;
        for(size_t i=0;i<chunks;i++) {
            sources.emplace_back(std::make_unique<Reader>(part(i)));
            if(sources.back()->next()) heap.push(sources.back().get());
        }
        cf4_collect::Writer out(path);
        while(!heap.empty()) {
            Row sum{heap.top()->row.key,{}};
            do {
                auto src=heap.top();
                heap.pop();
                sum.add(src->row.poly);
                if(src->next()) heap.push(src);
            } while(!heap.empty() && heap.top()->row.key.n==sum.key.n);
            out.put(sum);
        }
        out.finish();
        output_rows=out.count;
    }
public:
    uint64_t raw_rows=0, output_rows=0, chunks=0;
    explicit Collector(const Path& prefix, size_t limit=1u<<23):
        file(prefix.string()+".zst"),temp(prefix.string()+".tmp"),capacity(limit) {
        if(!limit || limit>(1u<<28) || (limit&(limit-1))) throw std::invalid_argument("CF4 chunk capacity");
        if(prefix.empty() || std::filesystem::exists(file) || !std::filesystem::create_directory(temp))
            throw std::runtime_error("CF4 prefix already in use: "+prefix.string());
        rows.reserve(capacity);
        buckets.resize(2*capacity);
    }
    Collector(const Collector&)=delete;
    Collector& operator=(const Collector&)=delete;

    void add(const cf4_collect::Powers& n,const Poly& coeff) {
        if(!active) throw std::logic_error("CF4 collector closed");
        active=false; // Any exception poisons the collector before publication.
        Key key;
        for(int i=0;i<20;i++) {
            if(n[i]<INT8_MIN || n[i]>INT8_MAX) throw std::overflow_error("CF4 scalar power");
            key.n[i]=n[i];
        }
        key.classify();
        if(rows.size()==capacity) spill();
        size_t i=key.hash()&(buckets.size()-1);
        while(buckets[i] && rows[buckets[i]-1].key.n!=key.n) i=(i+1)&(buckets.size()-1);
        if(buckets[i]) rows[buckets[i]-1].add(coeff);
        else {
            rows.push_back({key,coeff});
            buckets[i]=rows.size();
        }
        ++raw_rows;
        active=true;
    }

    void finish() {
        if(!active) throw std::logic_error("CF4 collector closed");
        active=false;
        output_rows=spill();
        std::vector<Row>().swap(rows);
        std::vector<uint32_t>().swap(buckets);
        Path final=part(0);
        if(chunks>1) {
            final=temp/"merged";
            merge(final);
        }
        // An atomic hard link refuses an output created by another process.
        std::filesystem::create_hard_link(final,file);
        for(size_t i=0;i<chunks;i++) std::filesystem::remove(part(i));
        if(chunks>1) std::filesystem::remove(final);
        std::filesystem::remove(temp);
    }
};

// The frame checksum is validated by the end of the read. Publish any downstream
// output only after this function returns successfully.
template<class Emit>
void read_collected(const std::filesystem::path& prefix,Emit emit) {
    cf4_collect::Reader input(prefix.string()+".zst");
    while(input.next()) {
        cf4_collect::Powers powers;
        std::copy(input.row.key.n.begin(),input.row.key.n.end(),powers.begin());
        emit(powers,input.row.poly);
    }
}
