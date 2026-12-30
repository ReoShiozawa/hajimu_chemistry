#pragma once

namespace alignment {
using Quaternion = array<double,4>;
using Symmetric = array<Quaternion,4>;

static Point centroid(const Geometry& g){
    Point c{};
    for(const auto& atom:g)
        for(int k=0;k<3;++k) c[k]+=atom.xyz[k];
    for(double& v:c) v/=g.size();
    return c;
}

// 4×4実対称行列だけを対象にJacobi回転を行う。最大絶対値ではなく
// 最大固有値の固有ベクトルが、二乗誤差を最小にする回転を与える。
static Quaternion largestEigenvector(Symmetric m){
    Symmetric axes{};
    double scale=0;
    for(int i=0;i<4;++i){
        axes[i][i]=1;
        for(double x:m[i]) scale=max(scale,abs(x));
    }
    if(!scale) return axes[0];
    for(int step=0;step<96;++step){
        int p=0,q=1;
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j)
            if(abs(m[i][j])>abs(m[p][q])){p=i;q=j;}
        if(abs(m[p][q])<=scale*1e-15){
            int best=0;
            for(int k=1;k<4;++k) if(m[k][k]>m[best][best]) best=k;
            Quaternion v{};
            for(int k=0;k<4;++k) v[k]=axes[k][best];
            return v;
        }
        double tau=(m[q][q]-m[p][p])/(2*m[p][q]);
        double t=copysign(1.,tau)/(abs(tau)+hypot(1.,tau));
        double c=1/sqrt(1+t*t),s=t*c;
        auto rotate=[&](double& a,double& b){
            double first=c*a-s*b;
            b=s*a+c*b;
            a=first;
        };
        m[p][p]-=t*m[p][q];
        m[q][q]+=t*m[p][q];
        m[p][q]=m[q][p]=0;
        for(int k=0;k<4;++k){
            rotate(axes[k][p],axes[k][q]);
            if(k==p || k==q) continue;
            rotate(m[k][p],m[k][q]);
            m[p][k]=m[k][p]; m[q][k]=m[k][q];
        }
    }
    throw runtime_error("構造の重ね合わせが収束しませんでした");
}

// Horn法。対応する原子の順序を保ち、鏡映・拡大縮小を許さない。
static double align(const Geometry& reference,Geometry& moving){
    sameAtoms(reference,moving);
    Point fixed=centroid(reference),origin=centroid(moving);
    double m[3][3]{};
    for(size_t i=0;i<moving.size();++i){
        auto a=sub(moving[i].xyz,origin),b=sub(reference[i].xyz,fixed);
        for(int j=0;j<3;++j) for(int k=0;k<3;++k) m[j][k]+=a[j]*b[k];
    }
    Symmetric n{};
    n[0][0]=m[0][0]+m[1][1]+m[2][2];
    for(int j=0;j<3;++j){
        int k=(j+1)%3,l=(j+2)%3;
        n[0][j+1]=n[j+1][0]=m[k][l]-m[l][k];
        for(int h=0;h<3;++h)
            n[j+1][h+1]=m[j][h]+m[h][j]-(j==h?n[0][0]:0);
    }
    auto q=largestEigenvector(n);
    Point axis{q[1],q[2],q[3]};
    double sum=0;
    for(size_t i=0;i<moving.size();++i){
        Point r=sub(moving[i].xyz,origin);
        auto v=cross3(axis,r),w=cross3(axis,v);
        for(int k=0;k<3;++k)
            moving[i].xyz[k]=fixed[k]+r[k]+2*(q[0]*v[k]+w[k]);
        auto d=sub(moving[i].xyz,reference[i].xyz);
        sum+=dot3(d,d);
    }
    return sqrt(sum/moving.size());
}

template<bool coordinates> static Value fit(int,Args a){
    auto reference=geometry(a[0]),moving=geometry(a[1]);
    double rmsd=align(reference,moving);
    if constexpr(!coordinates) return hajimu_number(rmsd);
    for(auto& atom:moving) validate(atom);
    return geometryValue(moving);
}

// 全フレームを同じ基準に重ねてから原子ごとの平均位置と分散を逐次更新。
static Value trajectory(int,Args a){
    auto reference=geometry(a[0]);
    int n=len(a[1]);
    check(n>0 && n<=10000 && reference.size()<=size_t(100000/n),
          "軌跡は1〜1万フレーム、合計10万原子までです");
    vector<Point> mean(reference.size());
    vector<double> rmsf(reference.size()),rmsd(n);
    for(int t=0;t<n;++t){
        auto frame=geometry(at(a[1],t));
        rmsd[t]=align(reference,frame);
        for(size_t i=0;i<frame.size();++i){
            Point d=sub(frame[i].xyz,mean[i]);
            for(int k=0;k<3;++k) mean[i][k]+=d[k]/(t+1);
            rmsf[i]+=dot3(d,d)*(double(t)/(t+1));
        }
    }
    for(double& v:rmsf) v=sqrt(v/n);
    auto out=hajimu_array();
    for(auto series:{&rmsd,&rmsf}){
        auto row=hajimu_array();
        for(double v:*series) hajimu_array_push(&row,hajimu_number(v));
        hajimu_array_push(&out,row);
    }
    return out;
}
}
