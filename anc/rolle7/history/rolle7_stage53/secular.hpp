struct ReciprocalBound {long long lo,hi;};
template<class Range> bool secularDiscovery(Range& lower,Range& upper,All& L,All& H){
    constexpr long long F=1LL<<40,inf=1LL<<55;
    std::array<std::vector<int>,7> layers;
    for(int i=0;i<28;i++)layers[fullWord[i]-'0'].push_back(i);
    for(int sweep=0;sweep<4;sweep++){
        bool changed=false;
        for(int d=0;d<6;d++){
            const auto& roots=layers[d];
            for(int y:layers[d+1]){
                std::vector<ReciprocalBound> recip;long long small[2]{},big[2]{};
                for(int x:roots){
                    int a=std::min(x,y),b=std::max(x,y);int l=L[b]-H[a],h=H[b]-L[a];
                    if(h<=0)return false;
                    ReciprocalBound v{F/h,l<=0?inf:(F+l-1)/l};recip.push_back(v);
                    small[x>y]+=v.lo;big[x>y]+=v.hi;
                }
                for(size_t k=0;k<roots.size();k++){
                    int x=roots[k],side=x>y,a=std::min(x,y),b=std::max(x,y);
                    long long hi=big[1-side]-small[side]+recip[k].lo;
                    long long lo=small[1-side]-(big[side]-recip[k].hi);
                    if(hi<=0||hi<lo)return false;
                    long long gmin=big[1-side]>=inf?0:F/hi;
                    long long gmax=lo>0?(F+lo-1)/lo:1000000;
                    if(gmin>H[b]-L[a]||gmax<L[b]-H[a])return false;
                    int al=std::max<long long>(L[a],L[b]-gmax),au=std::min<long long>(H[a],H[b]-gmin);
                    int bl=std::max<long long>(L[b],L[a]+gmin),bu=std::min<long long>(H[b],H[a]+gmax);
                    if(al>au||bl>bu)return false;
                    changed|=al!=L[a]||au!=H[a]||bl!=L[b]||bu!=H[b];L[a]=al;H[a]=au;L[b]=bl;H[b]=bu;
                }
            }
        }
        if(!changed)break;
    }
    int j=0;for(int i=0;i<28;i++)if(fullWord[i]!='0'){lower[j]=L[i];upper[j++]=H[i];}
    return true;
}
