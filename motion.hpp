#pragma once

static Value wrapXYZ(int,Args a){
    auto g=geometry(a[0]);
    auto sides=cellSides(a[1]);
    for(auto& atom:g){
        for(int k=0;k<3;++k){
            auto& x=atom.xyz[k];
            x=fmod(x,sides[k]);
            if(x<0) x+=sides[k];
            if(x==sides[k] || x==0) x=0;
        }
        validate(atom);
    }
    return geometryValue(g);
}

// 絶対座標ではなく、隣り合う生フレームの差だけを最小像に戻して累積する。
template<bool unwrap> static Value trajectoryMotion(int,Args a){
    int count=len(a[0]);
    check(count>0 && count<=10000,"軌跡は1〜1万フレームです");
    auto first=geometry(at(a[0],0));
    check(first.size()<=size_t(100000/count),"総原子数は10万までです");
    Point sides{};
    vector<Geometry> frames;
    vector<double> msd;
    Geometry previous;
    if constexpr(unwrap){
        sides=cellSides(a[1]);
        previous=first;
        frames.push_back(first);
    }else msd.push_back(0);
    for(int t=1;t<count;++t){
        auto frame=geometry(at(a[0],t));
        sameAtoms(first,frame);
        if constexpr(unwrap){
            auto next=frame;
            for(size_t i=0;i<frame.size();++i){
                Point d=minimumImage(sub(frame[i].xyz,previous[i].xyz),sides);
                for(int k=0;k<3;++k){
                    check(abs(d[k])!=sides[k]/2 || d[k]==0,
                          "半セル分の移動は方向を決定できません");
                    next[i].xyz[k]=frames.back()[i].xyz[k]+d[k];
                }
                validate(next[i]);
            }
            previous=std::move(frame);
            frames.push_back(std::move(next));
        }else{
            double sum=0;
            for(size_t i=0;i<frame.size();++i){
                auto d=sub(frame[i].xyz,first[i].xyz);
                sum+=dot3(d,d);
            }
            msd.push_back(sum/frame.size());
        }
    }
    if constexpr(!unwrap) return numericRow(msd);
    auto out=hajimu_array();
    for(auto& frame:frames) hajimu_array_push(&out,geometryValue(frame));
    return out;
}

static Value transformXYZ(int argc,Args a){
    auto g=geometry(a[0]);
    if(argc==4){
        auto axis=readPoint(a[1]);
        double norm=hypot(axis[0],axis[1],axis[2]);
        check(norm>0 && isfinite(norm),"回転軸には有限でゼロでないベクトルが必要です");
        for(auto& x:axis) x/=norm;
        double theta=remainder(num(a[2]),360.)*acos(-1.)/180.;
        auto origin=readPoint(a[3]);
        for(double v:origin) check(abs(v)<=1e8,"回転中心の各座標は絶対値1億以下です");
        double c=cos(theta),s=sin(theta);
        for(auto& atom:g){
            auto r=sub(atom.xyz,origin),u=cross3(axis,r);
            double axial=dot3(axis,r)*(1-c);
            for(int k=0;k<3;++k) atom.xyz[k]=origin[k]+c*r[k]+s*u[k]+axis[k]*axial;
        }
    }else{
        auto offset=argc==1?massCenter(g).first:readPoint(a[1]);
        for(auto& atom:g) for(int k=0;k<3;++k) atom.xyz[k]+=argc==1?-offset[k]:offset[k];
    }
    for(auto& atom:g) validate(atom);
    return geometryValue(g);
}

template<bool inertia> static Value shapeTensor(int,Args a){
    auto g=geometry(a[0]);
    auto [origin,total]=massCenter(g);
    array<Point,3> matrix{};
    for(auto& atom:g){
        auto r=sub(atom.xyz,origin);
        double m=massOf(atom.symbol);
        for(int j=0;j<3;++j) for(int k=j;k<3;++k){
            double v=r[j]*r[k];
            if constexpr(inertia){
                // 対角要素は全長の二乗との差を取らず、他の2軸の二乗和を使う。
                double x=r[(j+1)%3],y=r[(j+2)%3];
                matrix[j][k]+=m*(j==k?x*x+y*y:-v);
            }else matrix[j][k]+=(m/total)*v;
            matrix[k][j]=matrix[j][k];
        }
    }
    auto result=hajimu_array();
    for(auto& row:matrix) hajimu_array_push(&result,vectorValue(row));
    return result;
}
