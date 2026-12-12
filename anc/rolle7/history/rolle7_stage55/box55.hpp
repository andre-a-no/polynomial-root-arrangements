struct Transform55{
    using Row=std::vector<Vec>;const std::vector<Space>& t;Shape vertices;int n;
    Transform55(const std::vector<Space>& t,Shape box,int n):t(t),vertices(box),n(n){}
    void walk(const Vec& p,int remaining,int first,E& mark,Vec& out,int degree)const{
        if(!remaining){out[t[degree].slot.at(mark)]=p[0];return;}
        for(int j=first;j<n;j++){
            Vec q(t[remaining-1].idx.size());
            for(size_t k=0;k<q.size();k++){auto ix=t[remaining-1].idx[k];double val=0;
                for(int l=0;l<n;l++){ix[l]++;val+=vertices[j][l]*p[t[remaining].slot.at(ix)];ix[l]--;}q[k]=val;}
            mark[j]++;walk(q,remaining-1,j,mark,out,degree);mark[j]--;
        }
    }
    Vec operator()(const Vec& p,int d)const{Vec out(p.size());E e{};walk(p,d,0,e,out,d);return out;}
};
