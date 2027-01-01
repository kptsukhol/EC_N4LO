#pragma once
#include <sys/wait.h>
#include <unistd.h>

// Each sector has separate dot and numerator powers for the same shifted
// line. Run the dedicated solver in a child so its tables are released at
// the boundary and its workspace is covered by the same address-space cap.
template<class Emit>
bool shifted(const fs::path& dst,const cut::Cut& q,const vector<Index>& ns,
             const vector<int>& w,int N,Emit emit){
    auto exe=getenv("CF4_SHIFT");
    if(!exe||ns.empty())return false;
    auto script=getenv("CF4_PREPARE");assert(script);
    auto temp=dst/"shift";
    assert(fs::create_directory(temp));
    ofstream plan(temp/"plan");
    plan<<q.delta<<" "<<q.mask<<" "<<q.masters.size()<<"\n";
    for(auto u:q.masters){
        for(int i=0;i<14;i++)plan<<cut::power(u,i)<<" ";
        plan<<"\n";
    }
    for(auto& op:q.op){
        plan<<op.div<<" "<<op.terms.size();
        for(auto [i,j,c]:op.terms)plan<<" "<<i<<" "<<j<<" "<<c;
        plan<<"\n";
    }
    plan.close();assert(plan);
    File f(fopen((temp/"in").c_str(),"wb"));assert(f);
    for(size_t i=0;i<ns.size();i++)write(f.get(),ns[i],w.data()+i*N,N);
    assert(fclose(f.release())==0);
    string p=to_string(cut::P),d=to_string(q.d),n=to_string(N);
    auto start=[&](bool prepare){
        pid_t pid=fork();
        if(pid==-1)throw runtime_error("cannot start shifted solver");
        if(!pid){
            if(prepare){
                if(!freopen((temp/"config").c_str(),"w",stdout))_exit(126);
                execlp("python3","python3","-B",script,(temp/"plan").c_str(),p.c_str(),nullptr);
            }else{
                execl(exe,exe,p.c_str(),d.c_str(),(temp/"config").c_str(),(temp/"ideal").c_str(),
                      (temp/"in").c_str(),(temp/"out").c_str(),n.c_str(),nullptr);
            }
            _exit(127);
        }
        int status;
        if(waitpid(pid,&status,0)!=pid||!WIFEXITED(status))throw runtime_error("shifted solver failed");
        return WEXITSTATUS(status);
    };
    int rc=start(true);
    if(!rc)rc=start(false);
    if(rc&&rc!=42)throw runtime_error("shifted reduction error "+to_string(rc));
    if(!rc){
        f.reset(fopen((temp/"out").c_str(),"rb"));assert(f);
        read(f.get(),N,[&](const Index& a,const int* c){
            assert(all_of(a.begin()+14,a.end(),[](int j){return j==0;}));
            if(sector(a,q.delta)==q.mask){
                auto it=find(q.masters.begin(),q.masters.end(),cut::code(a));
                assert(it!=q.masters.end());
            }
            emit(a,c);
        });
        f.reset();
    }
    for(auto name:{"plan","config","in","out","ideal"})fs::remove(temp/name);
    assert(fs::remove(temp));
    return !rc;
}
