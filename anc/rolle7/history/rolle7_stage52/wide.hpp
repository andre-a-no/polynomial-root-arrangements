#pragma once
#include <cstdint>
#include <gmpxx.h>
// Materialize each result so min/max never retains an unevaluated expression.
class Wide {
    mpz_class v;
    explicit Wide(mpz_class value):v(std::move(value)){}
public:
    Wide(long value=0):v(value){}
    friend Wide operator+(const Wide&a,const Wide&b){return Wide(mpz_class(a.v+b.v));}
    friend Wide operator-(const Wide&a,const Wide&b){return Wide(mpz_class(a.v-b.v));}
    friend Wide operator*(const Wide&a,const Wide&b){return Wide(mpz_class(a.v*b.v));}
    friend Wide operator/(const Wide&a,const Wide&b){return Wide(mpz_class(a.v/b.v));}
    Wide operator-()const{return Wide(mpz_class(-v));}
    Wide& operator+=(const Wide&b){v+=b.v;return *this;}
    Wide& operator-=(const Wide&b){v-=b.v;return *this;}
    Wide& operator*=(const Wide&b){v*=b.v;return *this;}
    friend bool operator<(const Wide&a,const Wide&b){return a.v<b.v;}
    friend bool operator>(const Wide&a,const Wide&b){return a.v>b.v;}
    friend bool operator<=(const Wide&a,const Wide&b){return a.v<=b.v;}
    friend bool operator>=(const Wide&a,const Wide&b){return a.v>=b.v;}
};
