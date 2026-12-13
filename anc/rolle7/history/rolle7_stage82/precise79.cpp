#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <numeric>
#define ROLLE_SCALE 16777216
namespace high {
#include "chains79.cpp"
}
#undef ROLLE_SCALE
#define ROLLE_SCALE 65536
namespace regular {
#include "chains79.cpp"
}
namespace proj {
#include "projective77.cpp"
}
namespace integral {
#include "window76.cpp"
}
namespace weight {
#include "weighted76.cpp"
}
constexpr int count79=28*28*28;
template<int factor>
void reduce79(const int* l, const int* h, int* a, int* b){
    for(int q=0;q<count79;++q){
        a[q]=l[q]/factor;
        b[q]=(h[q]+factor-1)/factor;
    }
}
template<int factor>
bool lift79(int* l,int* h,const int* a,const int* b){
    for(int i=0;i<26;++i)for(int j=i+1;j<27;++j)for(int k=j+1;k<28;++k){
        int q=(28*i+j)*28+k;
        l[q]=std::max(l[q],factor*a[q]);
        h[q]=std::min(h[q],factor*b[q]);
        if(l[q]>h[q]||l[q]>=high::S||h[q]<=0)return false;
    }
    return true;
}
extern "C" int precise79(const char*w,int*l,int*h,int passes){
    int a[count79],b[count79];
    for(int pass=0;pass<passes;++pass){
        if(!high::reciprocal(w,l,h,6,1))return 0;
        reduce79<256>(l,h,a,b);
        if(!regular::reciprocal(w,a,b,1,0)||!proj::projective77(w,a,b,2)||
           !integral::window76(w,a,b,2)||!weight::weighted76(w,a,b,1))return 0;
        if(!lift79<256>(l,h,a,b))return 0;
    }
    return 1;
}
