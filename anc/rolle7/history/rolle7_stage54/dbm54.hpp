struct Poly54 {
    std::array<std::array<int,5>,5> u{};
    Poly54(){for(int i=0;i<5;i++)for(int j=0;j<5;j++)u[i][j]=(i<j?SCALE54:0);u[4][0]=-SCALE54;}
    bool paths(){
        for(int k=0;k<5;k++)for(int i=0;i<5;i++)for(int j=0;j<5;j++)u[i][j]=std::min(u[i][j],u[i][k]+u[k][j]);
        for(int i=0;i<5;i++)if(u[i][i]<0||(i<4&&u[i][i+1]<=0))return false;
        return true;
    }
    bool reduce(){
        if(!paths())return false;
        for(int pass=0;pass<2;pass++){
            auto old=u;
            for(int j=0;j<5;j++)for(const auto& row:*activeRows){
                std::array<int,5> c={-row[0]-row[1]-row[2],row[0],row[1],row[2],0};
                long long slack=-row[3];
                for(int i=0;i<5;i++)slack+=1LL*c[i]*(c[i]>0?u[j][i]:-u[i][j]);
                if(slack<0)return false;
                for(int i=0;i<5;i++)if(c[i]){
                    long long a=std::abs(c[i]),r=(slack+a-1)/a;
                    if(c[i]>0)u[i][j]=std::min<long long>(u[i][j],r-u[j][i]);
                    else u[j][i]=std::min<long long>(u[j][i],r-u[i][j]);
                }
            }
            if(!paths())return false;if(u==old)break;
        }
        return true;
    }
};
