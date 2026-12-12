#include "precise79.cpp"
namespace axis81 {
using I=int64_t;
constexpr I U=I(1)<<24, inf=I(1)<<50;
struct Dim {int key,mode; bool flip; I l,h;};
inline I invL(I x){return x>=inf?0:U*U/x;}
inline I invH(I x){return x==0?inf:(U*U+x-1)/x;}
inline int key(int i,int j,int k){return (i*28+j)*28+k;}
// Bound the ratio of distances from y to x and to b. In the reciprocal
// chart x and b switch roles. The three maps are t, 1/t and t/(1-t).
Dim get(int y,int b,int x,bool reciprocal,const int*l,const int*h){
    if(x==y)return {-1,0,false,0,0};
    if(x==b)return {-1,0,false,U,U};
    if(reciprocal)std::swap(b,x);
    int q,mode;bool flip;
    if((x<y)!=(b<y)){q=key(std::min(x,b),y,std::max(x,b));mode=2;flip=x>y;}
    else{
        q=key(std::min({x,y,b}),x+y+b-std::min({x,y,b})-std::max({x,y,b}),std::max({x,y,b}));
        mode=std::abs(x-y)<std::abs(b-y)?0:1;flip=(y>b);
    }
    I a=flip?U-h[q]:l[q],c=flip?U-l[q]:h[q];
    if(mode==0)return {q,mode,flip,a,c};
    if(mode==1)return {q,mode,flip,invL(c),invH(a)};
    return {q,mode,flip,invL(U-a)-U,c==U?inf:invH(U-c)-U};
}
bool put(Dim z,int*l,int*h){
    if(z.l>z.h)return false;
    if(z.key<0)return true;
    I a=z.l,b=z.h;
    if(b<=0||a>=inf)return false;
    if(z.mode==1){a=invL(z.h);b=invH(z.l);}
    if(z.mode==2){a=U-invH(z.l+U);b=U-invL(z.h+U);}
    if(z.flip){I u=U-b;b=U-a;a=u;}
    int q=z.key;
    if(a>h[q]||b<l[q]||a>=U||b<=0)return false;
    l[q]=std::max<I>(l[q],a);h[q]=std::min<I>(h[q],b);
    return true;
}
struct Lin {
    int size=0;int x[14],c[14];
    void add(int j,int v){if(v){x[size]=j;c[size++]=v;}}
    bool apply(Dim*z,bool eq=true) const {
        I high=0,low=0;int pos=0,neg=0;
        for(int i=0;i<size;++i){
            auto &t=z[x[i]];int v=c[i];
            if(t.h==inf){if(v>0)++pos;else ++neg;}
            I b=t.h==inf?0:t.h;
            high+=v*(v>0?b:t.l);low+=v*(v>0?t.l:b);
        }
        if((!pos&&high<0)||(eq&&!neg&&low>0))return false;
        for(int i=0;i<size;++i){
            auto &t=z[x[i]];int v=c[i];I a=t.l,b=t.h;
            // Keep each finite bound at most U^2. The sentinel means infinity.
            auto lower=[&](I x){t.l=std::max(t.l,std::min(U*U,x));};
            auto upper=[&](I x){if(x<=U*U)t.h=std::min(t.h,x);};
            if(v>0){
                if(!pos)lower(b-(high+v-1)/v);
                else if(pos==1&&b==inf&&high<0)lower((-high)/v);
                if(eq&&!neg)upper(a+(-low+v-1)/v);
            }else{
                if(!pos)upper(a+(high-v-1)/(-v));
                if(eq&&!neg)lower(b-(-low-v-1)/(-v));
                else if(eq&&neg==1&&b==inf&&low>0)lower(low/(-v));
            }
            if(t.l>t.h)return false;
        }
        return true;
    }
};
bool axis(const char*w,int*l,int*h){
    int roots[8][7]{},cnt[8]{};
    for(int i=0;i<28;++i){int n=7-(w[i]-'0');roots[n][cnt[n]++]=i;}
    for(int y=0;y<28;++y){
        Lin means[21],jets[8];bool eq[8]{};int nm=0,nj=0;
        auto fill=[&](Lin&f,int n,int v){
            for(int j=0;j<n;++j){int x=roots[n][j];if(x!=y)f.add(x,x<y?v:-v);}
        };
        for(int n=2;n<=7;++n){
            for(int m=1;m<n;++m){
                Lin&f=means[nm++];fill(f,n,m);fill(f,m,-n);
            }
            int own=7-(w[y]-'0');
            Lin&j=jets[nj];
            if(own==n){fill(j,n,2);fill(j,n-1,-1);eq[nj]=true;}
            else if(own==n-1){fill(j,n,1);eq[nj]=true;}
            else{
                int sg=1;
                for(int m:{n,n-1})for(int i=0;i<m;++i)if(roots[m][i]>y)sg=-sg;
                fill(j,n,sg);
            }
            ++nj;
        }
        for(int b=0;b<28;++b)if(b!=y)for(bool inv:{false,true}){
            Dim z[28];
            for(int x=0;x<28;++x)z[x]=get(y,b,x,inv,l,h);
            if(!inv){for(int i=0;i<nm;++i)if(!means[i].apply(z))return false;}
            else{for(int i=0;i<nj;++i)if(!jets[i].apply(z,eq[i]))return false;}
            for(int x=0;x<28;++x)if(!put(z[x],l,h))return false;
        }
    }
    return true;
}
}
extern "C" int axis81check(const char*w,int*l,int*h,int n){
    for(int i=0;i<n;++i)
        if(!precise79(w,l,h,1)||!axis81::axis(w,l,h))return 0;
    return 1;
}
