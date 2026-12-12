// Check the exact local box forced by each individual rational witness.
#define REPLAY_WITHOUT_MAIN
#include "replay46.cpp"
int main(int argc,char**argv){
    check(argc==2,"control_paths BOXES");std::ifstream in(argv[1]);check(bool(in),"boxes");
    std::string w,t;uint32_t m;int level;long long passed=0;
    while(in>>w>>t>>m>>level){
        Point l,h;for(int &x:l)in>>x;for(int &x:h)in>>x;
        auto rev=w;std::reverse(rev.begin(),rev.end());
        check(std::min(decode(w),decode(rev))==std::make_pair(t,m),"controls orientation");
        Checker checkOne(t,{{w,m}},level);checkOne.visit(l,h,{0},level);
        check(checkOne.reached[0],"verified realization rejected by box tests");passed++;
    }
    std::cout<<passed<<" rational witnesses passed the local box test\n";
}
