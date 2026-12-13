#include "int192.h"
#include <string.h>
typedef signed _BitInt(192) S;
_Static_assert(sizeof(S)==24,"unsupported 192-bit integer layout");
static S read_int(Raw192 x){S a;memcpy(&a,&x,sizeof a);return a;}
static Raw192 write_int(S a){Raw192 x;memcpy(&x,&a,sizeof x);return x;}
Raw192 wide_add(Raw192 a,Raw192 b){return write_int(read_int(a)+read_int(b));}
Raw192 wide_sub(Raw192 a,Raw192 b){return write_int(read_int(a)-read_int(b));}
Raw192 wide_mul(Raw192 a,Raw192 b){return write_int(read_int(a)*read_int(b));}
Raw192 wide_div(Raw192 a,Raw192 b){return write_int(read_int(a)/read_int(b));}
int wide_cmp(Raw192 a,Raw192 b){return (read_int(a)>read_int(b))-(read_int(a)<read_int(b));}
