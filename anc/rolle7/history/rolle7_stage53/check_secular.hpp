template<class Range> bool secularAudit(Range& lower,Range& upper,All& L,All& H){
    const long long F=1099511627776LL;
    for(int sweep=0;sweep<4;sweep++){
        All before=L,after=H;
        for(char d='0';d<'6';d++)for(int y=0;y<28;y++)if(arrangement[y]==d+1){
            std::vector<int> roots;std::vector<std::pair<long long,long long>> terms;
            for(int i=0;i<28;i++)if(arrangement[i]==d){
                roots.push_back(i);int l=std::min(i,y),r=std::max(i,y);
                int maxGap=H[r]-L[l],minGap=L[r]-H[l];if(maxGap<=0)return false;
                terms.push_back({F/maxGap,minGap>0?1+(F-1)/minGap:-1});
            }
            for(size_t k=0;k<roots.size();k++){
                int x=roots[k];long long lowerRec=0,upperRec=0;bool lowerFinite=true,upperFinite=true;
                for(size_t j=0;j<roots.size();j++)if(j!=k){
                    auto [l,h]=terms[j];
                    if((roots[j]<y)!=(x<y)){lowerRec+=l;upperRec+=h;upperFinite&=h>=0;}
                    else{lowerRec-=h;upperRec-=l;lowerFinite&=h>=0;}
                }
                if(upperFinite&&(upperRec<=0||(lowerFinite&&lowerRec>upperRec)))return false;
                long long minD=upperFinite?F/upperRec:0;
                long long maxD=lowerFinite&&lowerRec>0?1+(F-1)/lowerRec:1000000;
                int a=std::min(x,y),b=std::max(x,y);
                if(H[b]-L[a]<minD||L[b]-H[a]>maxD)return false;
                int l0=L[a],r0=H[a];
                L[a]=std::max<long long>(L[a],L[b]-maxD);H[a]=std::min<long long>(H[a],H[b]-minD);
                L[b]=std::max<long long>(L[b],l0+minD);H[b]=std::min<long long>(H[b],r0+maxD);
                if(L[a]>H[a]||L[b]>H[b])return false;
            }
        }
        if(before==L&&after==H)break;
    }
    int n=0;for(int i=0;i<28;i++)if(arrangement[i]!='0'){lower[n]=L[i];upper[n++]=H[i];}
    return true;
}
