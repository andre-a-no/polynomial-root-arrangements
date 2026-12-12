#define ROLLE62_EXACT
#include "windows62.cpp"
// The caller supplies ratio intervals already certified by endpoint signs.
extern "C" int window76(const char* word,int* lo,int* hi,int rounds){
    std::vector<Window> windows;
    if(!makeWindows(word,windows))return 0;
    for(int pass=0;pass<rounds;++pass)for(const auto&w:windows)
        if(!prune(w,lo,hi))return 0;
    return 1;
}
