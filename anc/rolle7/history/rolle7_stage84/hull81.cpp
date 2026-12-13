#include "factors81.cpp"
extern "C" int hull81(const char*w,int*l,int*h,int q,int v,int n){
    int u[count79],t[count79];
    std::copy(l,l+count79,u);std::copy(h,h+count79,t);
    h[q]=v;u[q]=v;
    bool a=factors81(w,l,h,n),b=factors81(w,u,t,n);
    if(!a&&!b)return 0;
    for(int k=0;k<count79;++k){
        if(!a||(b&&u[k]<l[k]))l[k]=u[k];
        if(!a||(b&&t[k]>h[k]))h[k]=t[k];
    }
    return factors81(w,l,h,1);
}
