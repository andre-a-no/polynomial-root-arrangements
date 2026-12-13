#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <vector>
#ifndef ROLLE_SCALE
#define ROLLE_SCALE 8192
#endif
namespace re {
#include "reciprocal63.cpp"
}
namespace pr {
#include "projective77.cpp"
}
namespace win {
#include "window76.cpp"
}
namespace ch {
#include "chart76.cpp"
}
namespace we {
#include "weighted76.cpp"
}
namespace mo {
#include "moments78.cpp"
}
extern "C" int fine78(const char*w,int*l,int*h,int mode){
    for(int pass=0;pass<2;++pass){
        if(!re::reciprocal(w,l,h,6,1)||!pr::projective77(w,l,h,2)||!win::window76(w,l,h,2)
           ||!ch::chart76(w,l,h,1)||!we::weighted76(w,l,h,1))return 0;
        if(mode==2&&!mo::moments78(w,l,h,1))return 0;
    }
    return 1;
}
