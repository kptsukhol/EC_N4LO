#define main spinmain
#include "../spin.cpp"
#undef main
#include <random>
#include <sstream>
// Direct Clifford multiplication in the basis of ordered products of orthogonal generators.
// Keep only scalar parts of the matrix traces. No Wick pair enumeration.
int cd[12][4],signs[16][4];
int D;
I gp(int i,int j){
    I s=0; for(int k=0;k<D;++k)s+=cd[i][k]*cd[j][k]; return s;
}
I expand_direct(const Word& w,int len,const int *g){
    I a[16]={1},b[16],z=1;
    int s=1<<D;
    for (int t=0;t<len;t++){
        int x=w[t];
        if(x==25){
            z*=a[0];
            fill(a,a+s,0);
            a[0]=1;
            continue;
        }
        fill(b,b+s,0);
        if(x>=16){
            int j=g[x-16];
            for(int i=0;i<s;i++)
                b[i^(1<<j)]=signs[i][j]*a[i];
        }else{
            for(int i=0;i<s;i++)if(a[i])
                for(int j=0;j<D;j++)
                    b[i^(1<<j)]+=signs[i][j]*a[i]*cd[x][j];
        }
        copy(b,b+s,a);
    }
    return z*a[0];
}
int main(){
    mt19937 rng(9313137);
    for(int i=0;i<16;++i)for(int j=0;j<4;j++)
        signs[i][j]=1-2*(__builtin_popcount(unsigned(i)>>(1+j))%2);
    int cases=0,nonzero=0;
    for(int trial=0;trial<440;trial++){
        int tr=2+rng()%3;
        int len[4]={2,2,2,2};
        int m=rng()%7;
        int p=rng()%(min(6,9-m)+1);
        while(p+m<tr) ++p;
        for(int i=tr;i<p+m;i++){
            int k=rng()%tr; if(len[k]<12)len[k]+=2; else --i;
        }
        if(trial>=434){
            tr=trial<437?2:3;
            len[0]=tr==2?(trial==434?16:12):12;
            len[1]=tr==2?20-len[0]:4;
            len[2]=4;
            p=5;m=5;
        }
        vector<int> slots;
        for(int i=0;i<2*p;i++)slots.push_back(rng()%12);
        for(int i=0;i<m;i++){slots.push_back(16+i);slots.push_back(16+i);}
        shuffle(slots.begin(),slots.end(),rng);
        Word w{};
        int l=0,q=0;
        for(int i=0;i<tr;i++){
            if(i)w[l++]=25;
            for(int j=0;j<len[i];j++)w[l++]=slots[q++];
        }
        assert(q==int(slots.size()));
        for(int repeat=0;repeat<2;repeat++){
            if(repeat)for(int j=0;j<l;j++)if(w[j]<16)w[j]=rng()%12;
            int off=rng()%(8-p),u[7],v[7];
            int c=int(rng()%17)-8,e=int(rng()%11)-5;
            ostringstream text; text<<off;
            for(int k=0;k<off;k++){
                u[k]=rng()%12;v[k]=rng()%12;
                text<<' '<<u[k]<<' '<<v[k];
            }
            text<<' '<<l;
            for(int i=0;i<l;i++)text<<' '<<int(w[i]);
            Table tab; Trace trace;
            istringstream inp(text.str());auto *prev=cin.rdbuf(inp.rdbuf());
            trace.read(tab,c,e);
            cin.rdbuf(prev);
            for(D=2;D<=4;D++){
                for(auto& vec:cd)for(int& t:vec)t=int(rng()%5)-2;
                I value=0;
                for(auto& [k,poly]:tab){
                    I term=0;
                    for(int i=7;i>=0;i--)term=term*D+poly[i];
                    for(U x=k;x;x>>=8){int slot=(x&255)-1;term*=gp(slot/12,slot%12);}
                    value+=term;
                }
                I check=0;
                int all=1;
                for(int j=0;j<m;j++)all*=D;
                for(int j=0;j<all;j++){
                    int g[7]={},k=j;for(int a=0;a<m;a++){
                        g[a]=k%D;
                        k/=D;
                    }
                    check+=expand_direct(w,l,g);
                }
                check*=c+e*D;
                for(int j=0;j<off;j++)check*=gp(u[j],v[j]);
                if(check!=value){
                    cerr<<trial<<" "<<m<<" "<<p<<" "<<D<<" "<<check<<" vs "<<value<<" word "<<text.str()<<"\n";
                    return 1;
                }
                nonzero+=check!=0;
                cases++;
            }
        }
    }
    cout<<cases<<" exact cases OK including "<<nonzero<<" nonzero\n";
}
