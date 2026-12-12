std::ofstream regionOutput;
template<class Relative> void emitCell(const All& L,const All& H,const Relative& diff){
    std::array<int,21> pos{},id{};int n=0,fixed=0;
    for(int i=0;i<28;i++)if(CURRENT_WORD[i]!='0'){
        pos[n]=i;id[n++]=CURRENT_WORD[i]>'1'?fixed++:-1;
    }
    std::array<int32_t,420> ranges;int at=0;
    for(int i=0;i<21;i++)for(int j=i+1;j<21;j++){
        int lo=std::max(0,L[pos[j]]-H[pos[i]]),hi=H[pos[j]]-L[pos[i]];
        if(id[i]>=0&&id[j]>=0)for(int k=0;k<5;k++){
            lo=std::max(lo,diff[k][id[j]].first-diff[k][id[i]].second);
            hi=std::min(hi,diff[k][id[j]].second-diff[k][id[i]].first);
        }
        if(lo>hi||hi<=0)return;
        ranges[at++]=lo;ranges[at++]=hi;
    }
    regionOutput.write(reinterpret_cast<const char*>(ranges.data()),sizeof(ranges));
    if(!regionOutput)throw std::runtime_error("partial cover output");
}
