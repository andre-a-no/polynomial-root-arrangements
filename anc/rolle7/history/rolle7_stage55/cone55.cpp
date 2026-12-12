#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using Vec=std::vector<double>;using E=std::array<int,7>;
struct Space{
    int dim,d;std::vector<E> idx;std::map<E,int> slot;std::vector<int> weight;
    struct Term{int j;double w;};std::array<std::array<std::vector<std::vector<Term>>,7>,7> rules;
    void enumerate(E e,int p,int k){
        if(p==dim-1){e[p]=k;slot[e]=idx.size();idx.push_back(e);return;}
        for(int i=k;i>=0;i--){e[p]=i;enumerate(e,p+1,k-i);}
    }
    static int choose(int n,int k){int v=1;for(int a=0;a<k;a++)v=v*(n-a)/(a+1);return v;}
    Space(int n,int k):dim(n),d(k){
        enumerate({},0,k);
        for(auto e:idx){int left=d,wt=1;for(int i=0;i<dim;i++){wt*=choose(left,e[i]);left-=e[i];}weight.push_back(wt);}
        for(int a=0;a<dim;a++)for(int b=0;b<dim;b++)if(a!=b){
            auto& out=rules[a][b];for(auto e:idx){int m=e[a];std::vector<Term> r;
                for(int i=0;i<=m;i++){auto f=e;f[a]-=i;f[b]+=i;r.push_back({slot.at(f),std::ldexp(double(choose(m,i)),-m)});}out.push_back(r);}
        }
    }
    Vec half(const Vec& p,int a,int b)const{
        auto& rr=rules[a][b];Vec q(rr.size());for(size_t i=0;i<q.size();i++)for(auto t:rr[i])q[i]+=p[t.j]*t.w;return q;
    }
};
struct Poly{int id,deg;Vec x;};using Shape=std::array<std::array<double,7>,7>;
struct Solver{
    const std::vector<Space>& spaces;int dim,visits=0,budget;std::vector<std::string> log;
    Solver(const std::vector<Space>& t,int n,int b):spaces(t),dim(n),budget(b){}
    Vec elevate(Vec v,int d,int n)const{
        for(int k=d;k<n;k++){Vec a;for(auto e:spaces[k+1].idx){double z=0;for(int i=0;i<dim;i++)if(e[i]){auto f=e;f[i]--;z+=e[i]*v[spaces[k].slot.at(f)];}a.push_back(z/(k+1));}v.swap(a);}return v;
    }
    bool run(std::vector<Poly> rows,Shape box,int depth){
        if(++visits>budget)return false;
        std::vector<Poly> active;std::vector<std::pair<double,int>> scores;bool point=true;
        for(auto& row:rows){
            auto m=std::minmax_element(row.x.begin(),row.x.end());
            if(*m.second<=0 && *m.first<0){log.push_back("L "+std::to_string(row.id));return true;}
            if(*m.first>=0)continue;
            double val=std::inner_product(row.x.begin(),row.x.end(),spaces[row.deg].weight.begin(),0.)/std::pow(dim,row.deg);
            if(val<=1e-14)point=false;
            scores.push_back({val/std::max(-*m.first,*m.second),(int)active.size()});active.push_back(std::move(row));
        }
        if(point||depth>=72||active.empty())return false;
        if(depth%4==0){
            int n=std::min<int>(7,scores.size());std::partial_sort(scores.begin(),scores.begin()+n,scores.end());
            int deg=0;for(int i=0;i<n;i++)deg=std::max(deg,active[scores[i].second].deg);
            std::vector<Vec> norms;for(int i=0;i<n;i++){
                auto& p=active[scores[i].second];auto x=elevate(p.x,p.deg,deg);double m=0;
                for(auto a:x)m=std::max(m,std::abs(a));for(double& a:x)a/=m;norms.push_back(std::move(x));}
            for(int i=0;i<n;i++)for(int j=0;j<i;j++){
                double l=0,h=1;bool bad=false;
                for(size_t k=0;k<norms[i].size();k++){
                    double a=norms[i][k],b=norms[j][k],d=a-b;
                    if(d==0){if(b>0){bad=true;break;}continue;}
                    double z=-b/d;if(d>0)h=std::min(h,z);else l=std::max(l,z);
                    if(l>h){bad=true;break;}
                }
                int t=std::clamp(int(100000*(l+h)/2),1,99999);
                if(!bad&&l<t/100000.&&t/100000.<h){log.push_back("M "+std::to_string(active[scores[i].second].id)+" "+std::to_string(active[scores[j].second].id)+" "+std::to_string(deg)+" "+std::to_string(t));return true;}
            }
        }
        int a=0,b=1;double best=0;
        for(int i=0;i<dim;i++)for(int j=i+1;j<dim;j++){
            double v=0;for(int k=0;k<dim;k++)v+=std::pow(box[i][k]-box[j][k],2);
            if(v>best){best=v;a=i;b=j;}
        }
        log.push_back("B "+std::to_string(a)+" "+std::to_string(b));
        for(int side=0;side<2;side++){
            if(side)std::swap(a,b);auto next=box;for(int k=0;k<dim;k++)next[a][k]=(box[a][k]+box[b][k])/2;
            std::vector<Poly> sub;for(auto& r:active)sub.push_back({r.id,r.deg,spaces[r.deg].half(r.x,a,b)});
            if(!run(std::move(sub),next,depth+1))return false;
        }return true;
    }
};
int main(int argc,char** argv){
    std::ifstream sys(argv[1]),in(argv[2]);std::ofstream out(argv[3]);int dim,n;sys>>dim>>n;std::vector<Space> spaces;
    for(int k=0;k<=7;k++)spaces.emplace_back(dim,k);
    std::vector<Poly> polys(n+1);for(int i=1;i<=n;i++){auto& p=polys[i];sys>>p.deg;p.id=i;p.x.resize(spaces[p.deg].idx.size());
        for(double& x:p.x)sys>>x;}assert(sys);
    std::string w;while(in>>w){int count;in>>count;std::vector<Poly> rows;
        while(count--){int id;in>>id;auto p=polys.at(std::abs(id));if(id<0)for(double& x:p.x)x=-x;p.id=id;rows.push_back(std::move(p));}
        in>>count;for(int j=0;j<count;j++){Vec p(dim);for(auto& x:p)in>>x;rows.push_back({n+1+j,1,p});}
        assert(in);Shape start{};for(int k=0;k<dim;k++)start[k][k]=1;
        Solver solver(spaces,dim,std::stoi(argv[4]));if(solver.run(std::move(rows),start,0)){
            out<<w<<" "<<solver.log.size()<<"\n";for(auto& s:solver.log)out<<s<<"\n";out.flush();}
    }
}
