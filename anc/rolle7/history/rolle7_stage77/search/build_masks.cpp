#include <cstdio>
#include <cstdint>
#include <cassert>
#include <array>
#include <algorithm>
using W=__int128_t;
int C[8][8]{};
using Net=std::array<W,8>;
void subdiv(Net t,int dep,Net*out){
 if(!dep){*out=t;return;}
 Net l{},r{};
 for(int i=0;i<8;++i){l[i]=t[0]*(1<<(7-i));r[7-i]=t[7-i]*(1<<(7-i));
 for(int j=0;j<7-i;++j)t[j]+=t[j+1];}
 subdiv(l,dep-1,out);subdiv(r,dep-1,out+(1<<(dep-1)));
}
int main(int argc,char**argv){
 for(int i=0;i<8;++i){C[i][0]=C[i][i]=1;for(int j=1;j<i;++j)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 FILE*f=fopen(argv[1],"rb"),*o=fopen(argv[2],"wb");assert(f&&o);
 int p[8];while(fread(p,sizeof(p),1,f)==1){
 Net x[8][CELLS];for(int d=0;d<8;++d){Net t{};
 for(int h=0;h<8;++h)for(int j=0;j<=std::min(h,7-d);++j)t[h]+=W(p[j+d])*C[j+d][d]*C[h][j]*(105/C[7][j]);
 subdiv(t,DEPTH,x[d]);}
 auto push=[&](int a,int b,int e){uint64_t bits[4][CELLS/64]{};
 for(int m=0;m<CELLS;++m){W lo=0,hi=0,s=0,t=0;
 for(int h=0;h<8;++h){W v=x[a][m][h]*C[7][b]+e*x[b][m][h]*C[7][a];if(!h){lo=hi=s=v;}else{lo=std::min(lo,v);hi=std::max(hi,v);}t=v;}
 uint64_t bit=uint64_t(1)<<(m%64);if(lo>=0)bits[0][m/64]|=bit;if(s>0&&t>0)bits[1][m/64]|=bit;
 if(hi<=0)bits[2][m/64]|=bit;if(s<0&&t<0)bits[3][m/64]|=bit;}
 fwrite(bits,sizeof(bits),1,o);};
 for(int a=0;a<8;++a)push(a,a,0);
 for(int a=0;a<8;++a)for(int b=a+1;b<8;++b)for(int e:{-1,1})push(a,b,e);
 }
 fclose(f);fclose(o);}
