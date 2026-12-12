#pragma once
#include <stdint.h>
typedef struct {uint64_t w[3];} Raw192;
#ifdef __cplusplus
extern "C" {
#endif
Raw192 wide_add(Raw192,Raw192);
Raw192 wide_sub(Raw192,Raw192);
Raw192 wide_mul(Raw192,Raw192);
Raw192 wide_div(Raw192,Raw192);
int wide_cmp(Raw192,Raw192);
#ifdef __cplusplus
}
class SmallWide{
    Raw192 a;
    explicit SmallWide(Raw192 b):a(b){}
public:
    SmallWide(long v=0):a{{(uint64_t)v,(uint64_t)(v>>63),(uint64_t)(v>>63)}}{}
    friend SmallWide operator+(SmallWide a,SmallWide b){return SmallWide(wide_add(a.a,b.a));}
    friend SmallWide operator-(SmallWide a,SmallWide b){return SmallWide(wide_sub(a.a,b.a));}
    friend SmallWide operator*(SmallWide a,SmallWide b){return SmallWide(wide_mul(a.a,b.a));}
    friend SmallWide operator/(SmallWide a,SmallWide b){return SmallWide(wide_div(a.a,b.a));}
    SmallWide operator-()const{return SmallWide(0)-*this;}
    SmallWide& operator+=(SmallWide b){a=wide_add(a,b.a);return *this;}
    SmallWide& operator-=(SmallWide b){a=wide_sub(a,b.a);return *this;}
    SmallWide& operator*=(SmallWide b){a=wide_mul(a,b.a);return *this;}
    friend bool operator<(SmallWide a,SmallWide b){return wide_cmp(a.a,b.a)<0;}
    friend bool operator>(SmallWide a,SmallWide b){return wide_cmp(a.a,b.a)>0;}
    friend bool operator<=(SmallWide a,SmallWide b){return wide_cmp(a.a,b.a)<=0;}
    friend bool operator>=(SmallWide a,SmallWide b){return wide_cmp(a.a,b.a)>=0;}
};
#endif
