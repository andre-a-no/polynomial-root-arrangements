#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using T=long double;using P8=std::array<T,8>;
struct Iv{T l=0,h=0;};
Iv add(Iv a,Iv b){return {a.l+b.l,a.h+b.h};}
Iv mul(Iv a,Iv b){std::array<T,4> v{a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};auto q=std::minmax_element(v.begin(),v.end());return {*q.first,*q.second};}
Iv divi(Iv a,int k){return {a.l/k,a.h/k};}
struct Params{std::array<T,3> l{0,0,0},h{1,1,1};};
struct Form{int a,b,i,j;bool operator<(const Form& o)const{return std::array<int,4>{a,b,i,j}<std::array<int,4>{o.a,o.b,o.i,o.j};}};
struct Pattern{std::array<int,8> pos;std::vector<Form> down,up;std::vector<std::array<int,4>> signs;std::vector<std::array<int,4>> counts;};
template<class Num>
std::array<Num,8> site(const std::array<int,8>& pos,Num u,Num v,Num w){
    Num D=4-2*u+u*u;
    std::array<Num,8> x{Num(-2*D+3*u*u),Num(D-6*u),Num(D+6*u-3*u*u),Num(-D),D,0,0,0};
    for(int k=6;k<=7;k++){
        int left=-1,right=-1;
        for(int i=0;i<k;i++){if(pos[i]<pos[k]&&(left<0||pos[left]<pos[i]))left=i;if(pos[i]>pos[k]&&(right<0||pos[right]>pos[i]))right=i;}
        Num a=left<0?Num(-(k-3)*D):x[left],b=right<0?Num((k-3)*D):x[right],t=k==6?v:w;
        x[k]=a+(b-a)*t;
    }
    return x;
}
struct IntervalChart{
    std::array<std::array<Iv,8>,8> gap;
    std::array<std::array<std::array<std::array<Iv,7>,8>,8>,4> memo;
    bool seen[4][8][8]{};
    IntervalChart(const Pattern& s,const Params& p){
        for(auto& row:gap)for(auto& x:row)x={1e30L,-1e30L};
        for(int v=0;v<2;v++)for(int w=0;w<2;w++){
            P8 a=site(s.pos,p.l[0],v?p.h[1]:p.l[1],w?p.h[2]:p.l[2]),b=site(s.pos,p.h[0],v?p.h[1]:p.l[1],w?p.h[2]:p.l[2]);
            P8 c=site(s.pos,(p.l[0]+p.h[0])/2,v?p.h[1]:p.l[1],w?p.h[2]:p.l[2]);
            for(int i=0;i<8;i++)for(int j=0;j<8;j++){
                T A=a[j]-a[i],B=b[j]-b[i],C=2*(c[j]-c[i])-(A+B)/2;
                gap[i][j].l=std::min({gap[i][j].l,A,B,C});gap[i][j].h=std::max({gap[i][j].h,A,B,C});
            }
        }
        // Known order allows sharp signed intervals on partially infeasible cells.
        for(int i=0;i<8;i++)for(int j=0;j<8;j++){
            if(s.pos[i]<s.pos[j])gap[i][j].l=std::max<T>(gap[i][j].l,0);
            if(s.pos[i]>s.pos[j])gap[i][j].h=std::min<T>(gap[i][j].h,0);
        }
    }
    using Row=std::array<Iv,7>;
    const Row& get(int degree,int a,int b){
        int k=degree-3;auto& out=memo[k][a][b];
        if(seen[k][a][b])return out;seen[k][a][b]=true;
        if(degree==3){
            constexpr int cnt[]={1,3,3,1};
            for(int mask=0;mask<8;mask++){
                Iv z{1,1};for(int i=0;i<3;i++)z=mul(z,gap[i][(mask>>i)&1?b:a]);
                int j=__builtin_popcount(mask);out[j]=add(out[j],z);
            }
            for(int j=0;j<4;j++)out[j]=divi(out[j],cnt[j]);return out;
        }
        int root=degree==4?6:degree==5?7:origin;
        if(root!=a){auto& prev=get(degree-1,root,a);Iv sum{};for(int j=0;j<degree;j++)sum=add(sum,prev[j]);out[0]=mul(gap[root][a],sum);}
        auto& prev=get(degree-1,a,b);for(int j=0;j<degree;j++)out[j+1]=add(out[j],mul(gap[a][b],prev[j]));
        return out;
    }
    int origin=5;
    Iv avg(Form s){
        auto& row=get(6,s.a,s.b);Iv r{};for(int i=s.i;i<s.j;i++)r=add(r,row[i]);return divi(r,s.j-s.i);
    }
    void reset(int id){if(id!=origin){origin=id;for(int j=0;j<8;j++)for(int k=0;k<8;k++){seen[3][j][k]=false;memo[3][j][k]={};}}}
};
std::string enc(Form f){return std::to_string(f.a)+" "+std::to_string(f.b)+" "+std::to_string(f.i)+" "+std::to_string(f.j);}
struct Search{
    const Pattern& p;int calls=0,budget;std::vector<std::string> log;
    bool solve(Params box,int depth){
        if(++calls>budget)return false;auto holder=std::make_unique<IntervalChart>(p,box);auto& chart=*holder;
        constexpr T eps=2e-13L;
        for(int a=0;a<8;a++)for(int b=0;b<8;b++)if(chart.gap[a][b].l>chart.gap[a][b].h+eps){
            log.push_back("O "+std::to_string(a)+" "+std::to_string(b));return true;}
        for(auto r:p.signs){
            auto [degree,a,b,tag]=r;int i=std::abs(tag)-1;auto z=chart.get(degree,a,b)[i];
            if(tag>0?z.h< -eps:z.l>eps){log.push_back("V "+std::to_string(degree)+" "+std::to_string(a)+" "+std::to_string(b)+" "+std::to_string(tag));return true;}
        }
        // Order of T and S controls on each of the selected intervals.
        for(auto [degree,a,b,expected]:p.counts){
            const auto& r=chart.get(degree,a,b);int best[3]={-100,0,-100};
            for(int i=0;i<=degree;i++){
                int next[3]={-100,-100,-100};bool z=r[i].l<=eps&&r[i].h>=-eps;
                for(int last=0;last<3;last++){
                    if(z)next[last]=std::max(next[last],best[last]);
                    if(r[i].l<eps)next[0]=std::max(next[0],best[last]+(last==2));
                    if(r[i].h>-eps)next[2]=std::max(next[2],best[last]+(last==0));
                }std::copy_n(next,3,best);
            }
            if(*std::max_element(best,best+3)<expected){log.push_back("R "+std::to_string(degree)+" "+std::to_string(a)+" "+std::to_string(b));return true;}
        }
        Params pt=box;for(int i=0;i<3;i++)pt.h[i]=pt.l[i]=(box.l[i]+box.h[i])/2;auto ptHolder=std::make_unique<IntervalChart>(p,pt);auto& center=*ptHolder;
        using Ranked=std::pair<T,int>;std::vector<Ranked> lo,hi;
        for(int i=0;i<(int)p.down.size();i++){auto a=center.avg(p.down[i]);lo.push_back({-a.l,i});}
        for(int i=0;i<(int)p.up.size();i++){auto a=center.avg(p.up[i]);hi.push_back({a.h,i});}
        auto trim=[](auto& v){int n=std::min<int>(7,v.size());std::partial_sort(v.begin(),v.begin()+n,v.end());v.resize(n);};trim(lo);trim(hi);
        for(auto [z,i]:lo){auto f=p.down[i];chart.reset(f.a);auto a=chart.avg(f);
            for(auto [y,j]:hi){auto g=p.up[j];auto b=chart.avg(g);
                if(a.l>b.h+eps){log.push_back("H "+enc(f)+" "+enc(g));return true;}}
        }
        if(depth>=72)return false;
        int axis=depth%3;T m=(box.l[axis]+box.h[axis])/2;Params l=box,h=box;l.h[axis]=m;h.l[axis]=m;
        log.push_back("S "+std::to_string(axis));return solve(l,depth+1)&&solve(h,depth+1);
    }
};
int main(int argc,char** argv){
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);std::string w;
    while(in>>w){Pattern p;for(int& x:p.pos)in>>x;
        int n;for(auto* arr:{&p.down,&p.up}){in>>n;while(n--){Form z;in>>z.a>>z.b>>z.i>>z.j;arr->push_back(z);}}
        for(auto* arr:{&p.signs,&p.counts}){in>>n;while(n--){std::array<int,4> z;for(int& v:z)in>>v;arr->push_back(z);}}
        assert(in);Search solver{p,0,std::stoi(argv[3]),{}};if(solver.solve({},0)){out<<w<<" "<<solver.log.size()<<"\n";for(auto& s:solver.log)out<<s<<"\n";out.flush();}
    }
}
