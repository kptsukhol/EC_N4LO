#pragma once
// Included inside cf4::cut, after the weighted Solver. During row selection
// only reachability matters. Multipliers are recovered by factoring the
// selected pencil. Keep a small tail in memory, read older edges backwards.
struct RefStream {
    static constexpr size_t page=1<<22;
    struct Close {void operator()(FILE* f)const{fclose(f);}};
    static FILE* temporary(){
        const char* dir=getenv("CF4_TMP");
        if(!dir)return tmpfile();
        int fd=open(dir,O_RDWR|O_TMPFILE|O_CLOEXEC,0600);
        if(fd<0)throw runtime_error("cannot open unnamed file in CF4_TMP");
        FILE* stream=fdopen(fd,"w+b");
        if(!stream)close(fd);
        return stream;
    }
    unique_ptr<FILE,Close> disk;
    vector<int> tail;
    size_t n=0,base=0;
    size_t size()const{return n;}
    void add(const vector<int>& refs){
        for(int id:refs){
            if(tail.size()==page){
                if(!disk)disk.reset(temporary());
                if(!disk||fwrite(tail.data(),sizeof(int),page,disk.get())!=page)
                    throw runtime_error("IBP temporary write");
                base+=page;
                tail.clear();
            }
            tail.push_back(id);++n;
        }
    }
    int at(size_t pos){
        if(pos<base){
            base=pos/page*page;
            tail.resize(page);
            if(fseeko(disk.get(),base*sizeof(int),SEEK_SET)||
               fread(tail.data(),sizeof(int),page,disk.get())!=page)
                throw runtime_error("IBP temporary read");
        }
        assert(pos-base<tail.size());
        return tail[pos-base];
    }
};

struct Selection {
    struct Node {size_t first; int origin,slot;};
    Sequence<Node> nodes;
    RefStream links;
    vector<int> version;
    vector<char> status;
    vector<Row> piv;
    Buffer row,tmp;
    vector<int> used,extra;
    int rank=0;
    Selection(int n):version(n,-1),status(n),piv(n),row(n),tmp(n){}
    void save(int j,int origin,const vector<int>& refs){
        assert(nodes.size()<2147483647U);
        version[j]=nodes.size();
        nodes.push_back({links.size(),origin,j});
        links.add(refs);
    }
    void reduce(int j,Buffer& b,int c,vector<int>& refs){
        if(!status[j]){b.put(j,c);return;}
        refs.push_back(version[j]);
        for(auto [k,v]:piv[j])b.put(k,I(c)*v);
    }
    void shorten(int j){
        if(status[j]!=1)return;
        extra.clear();
        for(auto [k,c]:piv[j])reduce(k,tmp,c,extra);
        if(!extra.empty())save(j,version[j],extra);
        if(tmp.drain(piv[j],1)){
            status[j]=2;
            if(piv[j].capacity()>3)piv[j].shrink_to_fit();
        }
    }
    void push(int origin){
        used.clear();
        for(int j;(j=row.pop())>=0;){
            int v=mod(row.a[j]);row.a[j]=0;
            if(!v)continue;
            shorten(j);
            if(status[j])reduce(j,row,v,used);
            else {
                assert(j>=NM);
                status[j]=row.drain(piv[j],P-inv(v))?2:1;
                save(j,-origin-1,used);rank++;return;
            }
        }
    }
    void compact(int end){for(int j=NM;j<end;j++)shorten(j);}
    void collect(vector<U>& dst,const Row& w,const vector<U>& vars,const vector<U>& seeds){
        vector<char> need(nodes.size());
        for(auto [j,c]:w)if(j>=NM)need[version[j]]=1;
        size_t end=links.size();
        for(int j=int(nodes.size())-1;j>=0;j--){
            auto [first,origin,slot]=nodes[j];
            if(need[j]){
                if(origin>=0){
                    need[origin]=1;
                    dst.push_back(vars[slot]+(U(255)<<tag_bit));
                }else{
                    int k=-origin-1;
                    dst.push_back(seeds[k/nops]+(U(k%nops)<<tag_bit));
                }
                while(end>first)need[links.at(--end)]=1;
            }
            end=first;
        }
        reverse(dst.begin(),dst.end());
    }
};
