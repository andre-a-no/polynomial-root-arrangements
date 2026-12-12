#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <array>
#include <cassert>
using W=__int128_t;
#ifndef DEPTH
#define DEPTH 6
#endif
constexpr int CELLS=1<<DEPTH;
int C[8][8]{};
using Net=std::array<W,8>;
void split(Net t,int dep,Net*out){
 if(!dep){*out=t;return;}
 Net l{},r{};
 for(int i=0;i<8;++i){l[i]=t[0]*(1<<(7-i));r[7-i]=t[7-i]*(1<<(7-i));
 for(int j=0;j<7-i;++j)t[j]+=t[j+1];}
 split(l,dep-1,out);split(r,dep-1,out+(1<<(dep-1)));
}
struct Row{int16_t lo[2],hi[2];};
int main(int argc,char**argv){
 for(int i=0;i<8;++i){C[i][0]=C[i][i]=1;for(int j=1;j<i;++j)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 FILE*w=fopen(argv[1],"r"),*f=fopen(argv[2],"rb"),*o=fopen(argv[3],"wb");assert(w&&f&&o);
 std::vector<int> n,d;std::vector<double> vals;int a,b;
 while(fscanf(w,"%d %d",&a,&b)==2){n.push_back(a);d.push_back(b);vals.push_back(double(a)/b);}
 int N=n.size();assert(N<32000);int p[8];while(fread(p,sizeof(p),1,f)==1){
 Net x[8][CELLS];for(int j=0;j<8;++j){Net t{};
 for(int h=0;h<8;++h)for(int k=0;k<=std::min(h,7-j);++k)t[h]+=W(p[k+j])*C[k+j][j]*C[h][k]*(105/C[7][k]);
 split(t,DEPTH,x[j]);}
 for(int a=0;a<8;++a)for(int b=a+1;b<8;++b){
 Row rows[CELLS];for(int m=0;m<CELLS;++m){int l[2]={0,0},u[2]={N-1,N-1};
 for(int h=0;h<8;++h){
 W A=x[a][m][h],B=x[b][m][h];
 if(!B){if(A>0)u[0]=-1;if(A<0)u[1]=-1;continue;}
 W num=B>0?-A:A,den=B>0?B:-B;
 int j=std::lower_bound(vals.begin(),vals.end(),double(num)/double(den))-vals.begin();
 while(j>0&&W(n[j-1])*den>=num*d[j-1])--j;
 while(j<N&&W(n[j])*den<num*d[j])++j;
 int ceil=j,fl=j<N&&W(n[j])*den==num*d[j]?j:j-1;
 if(B>0){u[0]=std::min(u[0],fl);u[1]=std::min(u[1],N-1-ceil);}
 else{l[0]=std::max(l[0],ceil);l[1]=std::max(l[1],N-1-fl);}
 }
 rows[m]={{(int16_t)l[0],(int16_t)l[1]},{(int16_t)u[0],(int16_t)u[1]}};
 }fwrite(rows,sizeof(rows),1,o);}
 }fclose(o);}
