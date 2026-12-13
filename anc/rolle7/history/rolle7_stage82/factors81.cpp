#include "axis81.cpp"
namespace axis81 {
bool relate(const int*roots,const int*next,int n,int y,int left,int place,int*l,int*h){
    // roots[place] is omitted from the denominator on both sides.
    // left is the number of roots of the derivative to the left of y.
    Dim f[6],v[6];int coeff[6];int r=roots[place];I L=U,H=U;
    for(int i=0;i<n-1;++i){
        int x=roots[i+(i>=place)],a=next[i];
        f[i]=get(y,x,a,false,l,h);
        if(f[i].mode!=0||f[i].h>U)return false;
        if(y==r)continue;
        v[i]=get(y,x,r,false,l,h);
        int sg=(x<y)==(r<y)?1:-1;coeff[i]=sg;
        if(sg>0){L+=v[i].l;H+=v[i].h;}
        else{L-=v[i].h;H-=v[i].l;}
    }
    I low=n*U,high=n*U;
    for(int j=0;j<n-1;++j){
        low=low*f[j].l/U; high=(high*f[j].h+U-1)/U;
    }
    if(H<low||L>high)return false;
    for(int i=0;i<n-1;++i){
        if(y!=r){
            I a=v[i].l,b=v[i].h;
            if(coeff[i]>0){
                if(b<inf)v[i].l=std::max(a,std::min(U*U,b+(low-H)));
                if(a+high-L<=U*U)v[i].h=std::min(b,a+high-L);
            }else{
                if(b<inf)v[i].l=std::max(a,std::min(U*U,b+(L-high)));
                if(a+H-low<=U*U)v[i].h=std::min(b,a+H-low);
            }
            if(!put(v[i],l,h))return false;
        }
        I p=n*U,q=n*U;
        for(int j=0;j<n-1;++j)if(i!=j){
            p=p*f[j].l/U;q=(q*f[j].h+U-1)/U;
        }
        if(L>0){
            if(q==0||L>q)return false;
            f[i].l=std::max(f[i].l,L*U/q);
        }
        if(p>0&&H<p)f[i].h=std::min(f[i].h,(H*U+p-1)/p);
        if(!put(f[i],l,h))return false;
    }
    return true;
}
bool factor(const char*w,int*l,int*h){
    int roots[8][7]{},cnt[8]{};
    for(int i=0;i<28;++i){int n=7-(w[i]-'0');roots[n][cnt[n]++]=i;}
    for(int n=2;n<=7;++n)for(int y=0;y<28;++y){
        int b=0;
        while(b<n-1&&roots[n-1][b]<y)++b;
        if(b<n-1&&roots[n-1][b]==y)continue;
        if(!relate(roots[n],roots[n-1],n,y,b,b,l,h))return false;
    }
    return true;
}
}
extern "C" int factors81(const char*w,int*l,int*h,int n){
    for(int i=0;i<n;++i)
        if(!precise79(w,l,h,1)||!axis81::factor(w,l,h)||!axis81::axis(w,l,h))return 0;
    return 1;
}
