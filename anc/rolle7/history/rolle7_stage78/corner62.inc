// At cube vertices every factor is s, 1-s, -(1-s), or 1.
// Integral s^p(1-s)^q ds = p! q! / (p+q+1)! on the unit interval.
void evaluateCorners(const Window& win,const int* lo,const int* hi,Wide* values){
    constexpr int fact[]={1,1,2,6,24,120,720,5040};
    const int n=win.factors.size(),count=1<<n;

    for(int mask=0;mask<count;++mask){
        int p=0,q=0,sign=win.direction;
        for(int i=0;i<n;++i){
            bool right=(mask>>i)&1;int kind=win.factors[i].type;
            if(kind==0){if(right){++q;sign=-sign;}else ++p;}
            else if(kind==1){if(!right)++p;}else if(right)++q;
        }
        values[mask]=sign*fact[p]*fact[q]*(5040/fact[p+q+1]);
    }
    for(int i=0;i<n;++i){
        int step=1<<i;
        for(int group=0;group<count;group+=2*step)for(int mask=group;mask<group+step;++mask){
            Wide a=values[mask],delta=values[mask+step]-a;
            values[mask]=a*S+delta*lo[i];values[mask+step]=a*S+delta*hi[i];
        }
    }
}

#ifdef ROLLE62_CORNER_CONTROL
extern "C" int checkCornerValue(const int* kinds,const int* pars,int n,int sign,long long* digits){
    Window win;win.direction=sign;
    for(int i=0;i<n;++i)win.factors.push_back({i,kinds[i]});
    Wide values[64];evaluateCorners(win,pars,pars,values);
    constexpr long long base=1000000000;
    Wide t=values[0];digits[0]=t<0?-1:1;if(t<0)t=-t;
    for(int i=1;i<=4;++i){digits[i]=static_cast<long long>(t%base);t/=base;}
    return t==0;
}
#endif
bool prune(const Window& win,int* lower,int* upper){
    const int n=win.factors.size(), count=1<<n;
    int lo[6],hi[6];
    for(int i=0;i<n;++i){
        auto f=win.factors[i];lo[i]=f.key>=0?lower[f.key]:(f.type==1?0:S);
        hi[i]=f.key>=0?upper[f.key]:lo[i];
    }
    Wide values[64];evaluateCorners(win,lo,hi,values);
    Wide max=*std::max_element(values,values+count);
    if(max<0)return false;
    if(*std::min_element(values,values+count)>=0)return true;
    for(int i=0;i<n;++i)if(lo[i]<hi[i]){
        Wide a=values[0],b=values[1<<i];
        for(int mask=0;mask<count;++mask){Wide& t=(mask&(1<<i))?b:a;t=std::max(t,values[mask]);}
        int k=win.factors[i].key,width=hi[i]-lo[i];
        if(a<0)lower[k]=std::max(lower[k],lo[i]+int((-a*width)/(b-a)));
        if(b<0)upper[k]=std::min(upper[k],hi[i]-int((-b*width)/(a-b)));
        if(lower[k]>upper[k])return false;
    }
    return true;
}
