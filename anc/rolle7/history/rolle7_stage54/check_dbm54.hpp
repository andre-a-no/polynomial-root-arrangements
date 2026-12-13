struct Poly54 {
    std::array<std::array<int,5>,5> u{};
    Poly54(){for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)u[a][b]=SCALE54;u[4][0]=-SCALE54;}
    bool paths(){
        for(int k=0;k<5;k++){
            auto previous=u;
            for(int j=0;j<5;j++)for(int i=0;i<5;i++)u[i][j]=std::min(previous[i][j],previous[i][k]+previous[k][j]);
            for(int i=0;i<5;i++)if(u[i][i]<0)return false;
        }
        for(int i=1;i<5;i++)if(u[i-1][i]<=0)return false;
        return true;
    }
    bool reduce(){
        if(!paths())return false;
        for(int pass=0;pass<2;pass++){
            auto prev=u;
            for(int origin=0;origin<5;origin++)for(const auto& row:*activeRows){
                std::array<int,5> a{};for(int k=1;k<=3;k++){a[k]=row[k-1];a[0]-=a[k];}
                long long best=0;
                for(int j=0;j<5;j++)best+=std::max(1LL*a[j]*u[origin][j],-1LL*a[j]*u[j][origin]);
                if(best<row[3])return false;
                for(int j=0;j<5;j++)if(a[j]){
                    long long gap=1LL*std::abs(a[j])*(u[origin][j]+u[j][origin])-(best-row[3]);
                    if(gap>0){int change=int(gap/std::abs(a[j]));if(a[j]>0)u[j][origin]-=change;else u[origin][j]-=change;}
                }
            }
            if(!paths())return false;if(u==prev)break;
        }
        return true;
    }
};
