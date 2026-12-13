#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Real=long double;using Table=array<array<Real,7>,7>;
bool roots(Table&x,int n){
    for(int k=1;k<n;k++)for(int j=0;j<n-k;j++){
        Real l=x[k-1][j],h=x[k-1][j+1],y=(l+h)/2;if(h-l<1e-16L)return false;
        for(int iter=0;iter<55;iter++){
            Real f=0,df=0;for(int s=0;s<n+1-k;s++){Real a=1/(y-x[k-1][s]);f+=a;df+=a*a;}
            if(f>0)l=y;else h=y;Real t=y+f/df;if(t==y || h-l<1e-19L)break;y=(t>l&&t<h)?t:(l+h)/2;
        }
        x[k][j]=y;
    }
    return true;
}
bool isword(const array<Real,7>&points,const string&w){
    Table x{};Real width=points[6]-points[0];
    for(int j=0;j<7;j++)x[0][j]=(points[j]-points[0])/width;if(!roots(x,7))return false;
    array<int,7> rank{};Real last=-1;for(char c:w){int d=c-'0';Real z=x[d][rank[d]++];if(z<=last+3.e-17L)return false;last=z;}return true;
}
int main(int argc,char**argv){
    ifstream f(argv[1]);ofstream o(argv[2]);string w;long long inputs=0,tried=0,intervals=0,samples=0,hits=0;
    while(f>>w){
        array<Real,7> input;for(auto&r:input)f>>r;inputs++;
        int at[7],pre[28][7]={},rank[7]={};
        for(int i=0;i<28;i++){copy(rank,rank+7,pre[i]);int d=w[i]-'0';if(!d)at[rank[0]]=i;rank[d]++;}
        bool done=false;
        for(int r=0;r<7&&!done;r++){
            tried++;Table q{};for(int j=0;j<6;j++)q[0][j]=input[j+(j>=r)];Real range=q[0][5]-q[0][0];if(range<1e-16L)continue;
            Real shift=q[0][0];for(int j=0;j<6;j++)q[0][j]=(q[0][j]-shift)/range;
            if(!roots(q,6))continue;Real inf=1e40L,lo=-inf,hi=inf;
            for(int d=0;d<6;d++){
                int k=pre[at[r]][d+1];if(k)lo=max(lo,q[d][k-1]);if(k<6-d)hi=min(hi,q[d][k]);
            }
            if(!(lo<hi))continue;
            for(int j=0;j<6&&lo<hi;j++){
                int pos=at[j+(j>=r)];Real x=q[0][j];array<Real,7> c{};c[0]=1;
                for(int l=0;l<6;l++)for(int a=l+1;a>=0;a--)c[a]=(a<=l?(x-q[0][l])*c[a]:0)+(a?c[a-1]:0);
                for(int d=1;d<=6;d++){
                    int sg=(7-d-pre[pos][d])%2?-1:1;
                    if(c[d]==0){if(sg*c[d-1]<=0)lo=hi;continue;}
                    Real edge=x+c[d-1]/c[d];if(sg*c[d]>0)hi=min(hi,edge);else lo=max(lo,edge);
                }
            }
            if(!(lo<hi))continue;intervals++;
            for(Real t:{.5L,.25L,.75L,.1L,.9L,.02L,.98L,.002L,.998L,.00001L,.99999L}){
                Real u=hi==inf?lo+t/(1-t):lo==-inf?hi-(1-t)/t:lo+t*(hi-lo);
                array<Real,7> z{};for(int j=0;j<7;j++)z[j]=j==r?u:q[0][j-(j>r)];
                samples++;if(!isword(z,w))continue;
                o<<w;for(Real a:z)o<<" "<<llround((a-z[0])/(z[6]-z[0])*(1LL<<56));o<<endl;done=true;hits++;break;
            }
        }
    }
    cout<<inputs<<" "<<tried<<" "<<intervals<<" "<<samples<<" "<<hits<<endl;
}
