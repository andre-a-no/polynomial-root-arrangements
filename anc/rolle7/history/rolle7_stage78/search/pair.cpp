#include <unordered_map>
#include <vector>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cassert>
#include <algorithm>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
using U=uint64_t;
struct Row{int16_t lo[2],hi[2];};
static uint16_t rays[4110][2];
static Row (*raw)[28][64];static int N;
struct End {U mask[28][2][2]{};};
using Joint=std::array<std::array<Row,64>,28>;
static std::unordered_map<uint32_t,End> memo;static std::unordered_map<uint64_t,U> coverage;
extern "C" void init(const char* meta,const char* file,int n){
 N=n;auto f=fopen(meta,"rb");assert(f&&fread(rays,sizeof(rays),1,f)==1);fclose(f);
 int fd=open(file,O_RDONLY);struct stat st{};assert(fd>=0&&!fstat(fd,&st)&&st.st_size==4110LL*28*64*sizeof(Row));
 raw=(Row(*)[28][64])mmap(nullptr,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(raw!=MAP_FAILED);close(fd);
}
static void join(int a,int c,Joint&j){
 for(auto& col:j)for(auto& r:col)r={{0,0},{(int16_t)(N-1),(int16_t)(N-1)}};
 int pos=(a&255)|((c&255)<<8),neg=(a>>8)|(c&65280);
 for(int z=0;z<4110;++z)if(!(rays[z][0]&~pos)&&!(rays[z][1]&~neg)){
 for(int v=0;v<28;++v)for(int m=0;m<64;++m)for(int s=0;s<2;++s){
 auto&t=j[v][m];auto&q=raw[z][v][m];t.lo[s]=std::max(t.lo[s],q.lo[s]);t.hi[s]=std::min(t.hi[s],q.hi[s]);}}
}
static const End& table(int a,int c){
 uint32_t key=a|(uint32_t(c)<<16);auto it=memo.find(key);if(it!=memo.end())return it->second;
 auto& e=memo[key];Joint j;join(a,c,j);
 for(int v=0;v<28;++v)for(int m=0;m<64;++m)for(int s=0;s<2;++s){
 auto t=j[v][m];if(t.lo[s]>t.hi[s])continue;
 if(t.hi[s]>N/2)e.mask[v][s][0]|=U(1)<<m;
 if(t.lo[s]<N/2)e.mask[v][s][1]|=U(1)<<m;}
 return e;
}
static U eval(int a,int mid,int c,int*out){
 int signs[8];for(int i=0;i<8;++i)signs[i]=((mid>>i)&1)-((mid>>(i+8))&1);
 const auto&e=table(a,c);Joint j;if(out)join(a,c,j);
 U seen=0;int q=0;for(int d=0;d<8;++d)for(int k=d+1;k<8;++k,++q)
 for(int s=0;s<2;++s)if(signs[d]*(1-2*s)>=0)
 for(int b=0;b<2;++b)if(signs[k]*(1-2*b)>=0){
 U mask=e.mask[q][s][b]&~seen;seen|=mask;
 while(out&&mask){int m=__builtin_ctzll(mask);mask&=mask-1;
 int low=j[q][m].lo[s],hi=j[q][m].hi[s];
 if(b==0)low=std::max(low,N/2+1);else hi=std::min(hi,N/2-1);
 // The middle admissible weight stays away from a boundary of the interval.
 int choice=(low+hi)/2;out[4*m]=d;out[4*m+1]=k;out[4*m+2]=1-2*s;out[4*m+3]=choice;
 }}return seen;
}
extern "C" void word(const int*s,int*l,int*h){
 for(int i=0;i<26;++i)for(int j=i+1;j<27;++j)for(int k=j+1;k<28;++k){
 int q=(i*28+j)*28+k;uint64_t z=s[i]|(uint64_t(s[j])<<16)|(uint64_t(s[k])<<32);
 auto it=coverage.find(z);auto mask=it!=coverage.end()?it->second:(coverage[z]=eval(s[i],s[j],s[k],nullptr));
 int a=0,b=64;while(a<64&&(mask&(U(1)<<a)))++a;while(b&&mask&(U(1)<<(b-1)))--b;l[q]=a*16;h[q]=b*16;
 }}
extern "C" void proof(int a,int b,int c,int*p){eval(a,b,c,p);}
