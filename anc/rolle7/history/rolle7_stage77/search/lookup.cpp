#include <cstdio>
#include <cstdint>
#include <cstring>
#include <array>
#include <bitset>
#include <unordered_map>
#include <cassert>
using U=std::bitset<CELLS>;
using Table=std::array<std::array<U,4>,64>;
static uint16_t rays[4110][2];static Table raw[4110];static std::unordered_map<uint32_t,Table> memo;
static std::unordered_map<uint64_t,std::array<int,2>> limits;
extern "C" void init(const char* a,const char* b){
    auto f=fopen(a,"rb");assert(f&&fread(rays,sizeof rays,1,f)==1);fclose(f);
    f=fopen(b,"rb");assert(f&&fread(raw,sizeof raw,1,f)==1);fclose(f);
}
static const Table& table(int left,int right){
 uint32_t key=uint32_t(left)|(uint32_t(right)<<16);auto it=memo.find(key);if(it!=memo.end())return it->second;
 auto& t=memo[key];for(auto& x:t)x={~U(0),0,~U(0),0};
 int pos=(left&255)|((right&255)<<8),neg=(left>>8)|(right&65280);
 for(int j=0;j<4110;++j)if(!(rays[j][0]&~pos)&&!(rays[j][1]&~neg)){
   for(int f=0;f<64;++f){t[f][0]&=raw[j][f][0];t[f][1]|=raw[j][f][1];t[f][2]&=raw[j][f][2];t[f][3]|=raw[j][f][3];}}
 return t;
}
static U coverage(int left,int mid,int right,unsigned char* proof){
 auto& t=table(left,right);int sg[8];for(int d=0;d<8;++d)sg[d]=((mid>>d)&1)-((mid>>(d+8))&1);
 U mask=0;int index=0;
 auto add=[&](int x,int y){int f=index++;if(x*y<0)return;int v=x+y;
 U good=v>0?t[f][2]:v<0?t[f][0]:((t[f][0]&t[f][1])|(t[f][2]&t[f][3]));
 if(proof)for(int c=0;c<CELLS;++c)if(good[c]&&!mask[c])proof[c]=f;mask|=good;};
 for(int a=0;a<8;++a)add(sg[a],0);
 for(int a=0;a<8;++a)for(int b=a+1;b<8;++b)for(int e:{-1,1})add(sg[a],sg[b]*e);
 return mask;
}
extern "C" void word(const int*s,int* low,int* high){
 for(int i=0;i<26;++i)for(int j=i+1;j<27;++j)for(int k=j+1;k<28;++k){
 int idx=(i*28+j)*28+k;uint64_t z=s[i]|(uint64_t(s[j])<<16)|(uint64_t(s[k])<<32);
 auto it=limits.find(z);if(it==limits.end()){
 U mask=coverage(s[i],s[j],s[k],nullptr);int a=0,b=CELLS;while(a<CELLS&&mask[a])++a;while(b>0&&mask[b-1])--b;
 it=limits.emplace(z,std::array<int,2>{a,b}).first;}low[idx]=it->second[0];high[idx]=it->second[1];
 }}
extern "C" void proof(int a,int b,int c,unsigned char*z){coverage(a,b,c,z);}
