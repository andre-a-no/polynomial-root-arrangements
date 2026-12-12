#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>
// 1 positive, -1 negative, 0 exact zero, 2 undetermined.
int main(int argc,char** argv){
    assert(argc==4);std::ifstream in(argv[1]);std::ofstream out(argv[2],std::ios::binary);
    std::string w;in>>w;int mode=std::stoi(argv[3]);
    int signs[8][28]={},roots[8][29]={};
    for(int d=0;d<=7;d++)for(int i=0;i<28;i++){
        roots[d][i+1]=roots[d][i]+(w[i]-'0'==d);
        signs[d][i]=w[i]-'0'==d?0:std::count(w.begin()+i,w.end(),char('0'+d))%2?-1:1;
    }
    for(int d=0;d<=4;d++){
        int n=7-d;
        for(int a=0;a<27;a++)for(int c=a+1;c<28;c++)for(int b=a+1;b<=c;b++){
            if(!mode && b!=c)continue;
            // Each triple provides all two- or three-support multisets by recurrence.
            int dp[8][8][8];
            for(int deg=0;deg<n;deg++)for(int i=0;i<=deg+1;i++)for(int j=0;j<=deg+1-i;j++){
                int k=deg+1-i-j,id[3]={a,b,c},ct[3]={i,j,k};
                if(b==c&&j)continue;
                int low=i?a:j?b:c,high=k?c:j?b:a;
                int s=2,z=d+deg;
                if(low==high)s=signs[z][low];
                else if(roots[z][high]-roots[z][low+1]==0)s=signs[z][low]?signs[z][low]:-((roots[z][28]-roots[z][low+1])%2?1:-1);
                // When low is a root, its right-hand sign is determined by the roots strictly to its right.
                if(low!=high&&roots[z][high]-roots[z][low+1]==0)s=(roots[z][28]-roots[z][low+1])%2?-1:1;
                if(low<high&&s==2){
                    for(int u=0;u<2&&s==2;u++)for(int v=u+1;v<3&&s==2;v++)if(ct[u]&&ct[v]&&id[u]<id[v]){
                        ct[u]--;int l=dp[ct[0]][ct[1]][ct[2]];ct[u]++;
                        ct[v]--;int r=dp[ct[0]][ct[1]][ct[2]];ct[v]++;
                        if(l!=2&&r!=2&&l*r<=0)s=(l>r)-(l<r);
                    }
                }
                dp[i][j][k]=s;
                if(i==0||k==0||(b!=c&&j==0)||s==2||deg<n-2)continue;
                int8_t rec[9]={(int8_t)d,(int8_t)deg,(int8_t)a,(int8_t)b,(int8_t)c,(int8_t)i,(int8_t)j,(int8_t)k,(int8_t)s};
                out.write((char*)rec,9);
            }
        }
    }
}
