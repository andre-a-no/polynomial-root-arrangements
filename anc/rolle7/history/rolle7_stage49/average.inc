struct Ratio {int n,d;};
Ratio clipped(int n,int d,bool high){
    if(d<=0)return {high?1:0,1};
    return {std::max(0,std::min(d,n)),d};
}
struct Factor {std::array<Ratio,2> range;int kind;};
std::array<int,2> integralSigns(const std::array<int,M>&l,const std::array<int,M>&u,
                                const std::vector<int>&critical,int a,int b){
    std::array<Factor,6> factors{};
    int internal=0,right=0;unsigned vmin=0,vmax=0,variable=0;
    for(int j=0;j<6;j++){
        int c=critical[j];auto &f=factors[j];
        if(c<=a){
            f.kind=0;
            f.range=c==a?std::array<Ratio,2>{Ratio{1,1},Ratio{1,1}}:std::array<Ratio,2>{
                clipped(l[b]-u[a],l[b]-l[c],false),clipped(u[b]-l[a],u[b]-u[c],true)};
            vmax|=1u<<j;
        }else if(c>=b){
            right++;f.kind=2;
            f.range=c==b?std::array<Ratio,2>{Ratio{1,1},Ratio{1,1}}:std::array<Ratio,2>{
                clipped(l[b]-u[a],u[c]-u[a],false),clipped(u[b]-l[a],l[c]-l[a],true)};
            vmin|=1u<<j;
        }else{
            internal++;f.kind=1;
            f.range={clipped(l[c]-u[a],u[b]-u[a],false),clipped(u[c]-l[a],l[b]-l[a],true)};
            vmin|=1u<<j;
        }
        if((long long)f.range[0].n*f.range[1].d!=(long long)f.range[1].n*f.range[0].d)variable|=1u<<j;
    }
    auto sign=[&](unsigned corner){
        std::array<I,7> basis{};basis[0]=1;
        for(int j=0;j<6;j++){
            const auto&f=factors[j];auto [n,d]=f.range[(corner>>j)&1];
            int x,y;
            if(f.kind==0){x=d-n;y=d;}else if(f.kind==1){x=-n;y=d-n;}else{x=d;y=d-n;}
            for(int k=j+1;k>=0;k--)basis[k]=basis[k]*x+(k?basis[k-1]*y:0);
        }
        constexpr int mult[]={60,10,4,3,4,10,60};I total=0;for(int k=0;k<7;k++)total+=mult[k]*basis[k];
        return ((total>0)-(total<0))*(right%2?-1:1);
    };
    int x=sign(vmin),y=sign(vmax);std::array<int,2> result{std::min(x,y),std::max(x,y)};
    if(internal==1)return result;
    for(unsigned c=variable;;c=(c-1)&variable){
        if(result[0]<0&&result[1]>0)break;
        int s=sign(c);result[0]=std::min(result[0],s);result[1]=std::max(result[1],s);
        if(!c)break;
    }
    return result;
}
