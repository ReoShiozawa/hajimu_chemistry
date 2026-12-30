#include "common.hpp"
#include "output.hpp"
#include "formula.hpp"
#include <array>

using Point=array<double,3>;
struct Atom {string symbol; Point xyz;};
using Geometry=vector<Atom>;
static Value vectorValue(const Point& p){
    auto row=hajimu_array();
    for(auto x:p) hajimu_array_push(&row,hajimu_number(x));
    return row;
}
static void validate(const Atom& atom){
    lookup(atom.symbol);
    for(double x:atom.xyz) check(isfinite(x) && abs(x)<=1e8,"座標は絶対値1億以下の有限数が必要です");
}
static Geometry geometry(const Value& rows){
    check(len(rows)>0 && len(rows)<=100000,"原子数は1〜10万です");
    Geometry g;
    for(int i=0;i<len(rows);++i){
        auto& row=at(rows,i);
        check(len(row)==4,"[元素記号,x,y,z] の配列を指定してください");
        Atom atom{str(at(row,0)),{num(at(row,1)),num(at(row,2)),num(at(row,3))}};
        validate(atom);g.push_back(atom);
    }
    return g;
}
static Geometry readFrame(istream& input,int remaining){
    string line,extra;
    int n;
    check(bool(getline(input,line)),"先頭行に原子数が必要です");
    istringstream head(line);
    check((head>>n) && n>0 && n<=remaining && !(head>>extra),"XYZの原子数が不正です");
    check(bool(getline(input,line)),"2行目にコメント行が必要です");
    Geometry g;
    for(int i=0;i<n;++i){
        check(bool(getline(input,line)),"座標が不足しています");
        istringstream row(line);row.imbue(locale::classic());
        Atom atom;
        auto error="XYZの行が不正です: "+to_string(i+3);
        check(bool(row>>atom.symbol) && atom.symbol.size()<=2,error);
        for(double& value:atom.xyz){
            // 数値間の空白が欠けた行を別々の座標として解釈しない。
            check(isspace(row.peek()) && (row>>value),error);
        }
        check(!(row>>extra),error);
        validate(atom);g.push_back(atom);
    }
    return g;
}
static Value geometryValue(const Geometry& g){
    auto result=hajimu_array();
    for(auto& atom:g){
        auto row=hajimu_array();
        hajimu_array_push(&row,textValue(atom.symbol));
        for(auto x:atom.xyz) hajimu_array_push(&row,hajimu_number(x));
        hajimu_array_push(&result,row);
    }
    return result;
}
static void sameAtoms(const Geometry& first,const Geometry& frame){
    check(first.size()==frame.size(),"フレーム間で原子数が異なります");
    for(size_t i=0;i<first.size();++i)
        check(first[i].symbol==frame[i].symbol,"フレーム間で元素の並びが異なります");
}
template<bool many> static Value readXYZ(int,Args a){
    auto path=fs::u8path(str(a[0]));
    check(fs::is_regular_file(path),"通常ファイルが必要です");
    ifstream file(path,ios::binary|ios::ate);
    auto size=file.tellg();
    check(size>0 && size<=16777216,"16MiB以下のXYZファイルが必要です");
    file.seekg(0);
    string bytes(size_t(size),'\0');
    check(file.read(bytes.data(),size) && file.peek()==EOF && !file.bad() &&
          bytes.find('\0')==string::npos,"XYZの読み込みに失敗しました");
    istringstream input(bytes);
    vector<Geometry> frames;
    int remaining=100000;
    do{
        check(many || frames.empty(),"追加データがあります。単一構造を指定してください");
        check(frames.size()<10000,"1万フレームまでです");
        auto g=readFrame(input,remaining);
        if(!frames.empty()) sameAtoms(frames.front(),g);
        remaining-=int(g.size());
        frames.push_back(std::move(g));
        input>>ws;
    }while(!input.eof());
    if(!many) return geometryValue(frames.front());
    auto result=hajimu_array();
    for(auto& frame:frames) hajimu_array_push(&result,geometryValue(frame));
    return result;
}
template<bool many> static Value writeXYZ(int,Args a){
    int n=many?len(a[0]):1;
    check(n>0 && n<=10000,"1〜1万フレームが必要です");
    ostringstream out;out.imbue(locale::classic());
    Geometry first;
    for(int i=0;i<n;++i){
        auto g=geometry(many?at(a[0],i):a[0]);
        check(g.size()<=size_t(100000/n),"総原子数は10万までです");
        if(i) sameAtoms(first,g);
        out<<setprecision(17)<<g.size()<<"\nhajimu_chemistry\n";
        for(auto& atom:g) out<<atom.symbol<<" "<<atom.xyz[0]<<" "<<atom.xyz[1]<<" "<<atom.xyz[2]<<"\n";
        if(!i) first=std::move(g);
    }
    check(out.good(),"XYZ変換失敗");
    return writeFile(str(a[1]),out.str());
}
static Point sub(Point a,const Point& b){
    for(int k=0;k<3;++k) a[k]-=b[k];
    return a;
}
static double dot3(const Point& a,const Point& b){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static Point readPoint(const Value& v){
    check(len(v)==3,"3つの成分を指定してください");
    return {num(at(v,0)),num(at(v,1)),num(at(v,2))};
}
static Point cellSides(const Value& v){
    auto sides=readPoint(v);
    for(double side:sides) check(side>0,"直交セルの辺長は正数です");
    return sides;
}
static Point minimumImage(Point delta,const Point& sides){
    for(int k=0;k<3;++k) delta[k]=remainder(delta[k],sides[k]);
    return delta;
}
template<bool neighbors> static Value pairDistances(int argc,Args a){
    auto g=geometry(a[0]);
    bool periodicCell=argc==(neighbors?3:2);
    Point sides=periodicCell?cellSides(a[argc-1]):Point{};
    size_t n=g.size();
    double radius=neighbors?num(a[1]):0;
    check(!neighbors || radius>0,"距離の上限は正数です");
    check(n<=(neighbors?4096:1000),neighbors?"近接対は4096原子までです":"距離行列は1000原子までです");
    vector<vector<double>> rows;
    if constexpr(!neighbors) rows.assign(n,vector<double>(n));
    for(size_t i=0;i<n;++i) for(size_t j=i+1;j<n;++j){
        auto d=sub(g[i].xyz,g[j].xyz);
        if(periodicCell) d=minimumImage(d,sides);
        double distance=periodicCell?hypot(d[0],d[1],d[2]):sqrt(dot3(d,d));
        if constexpr(neighbors){
            if(distance>radius) continue;
            check(rows.size()<100000,"10万対を超えます。距離の上限を小さくしてください");
            rows.push_back({double(i),double(j),distance});
        }else rows[i][j]=rows[j][i]=distance;
    }
    auto out=hajimu_array();
    for(auto& row:rows) hajimu_array_push(&out,numericRow(row,neighbors?2:0));
    return out;
}
static Value periodic(int,Args a){
    auto g=geometry(a[0]);
    auto delta=sub(g[integer(a[1],0,g.size()-1)].xyz,g[integer(a[2],0,g.size()-1)].xyz);
    delta=minimumImage(delta,cellSides(a[3]));
    return hajimu_number(hypot(delta[0],delta[1],delta[2]));
}
static Point cross3(const Point& a,const Point& b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
#include "alignment.hpp"
static Point unit(Point a){
    double d=sqrt(dot3(a,a));
    check(d>1e-14,"重なった点や一直線の点では角度を定義できません");
    for(double& v:a) v/=d;
    return a;
}
static Value measure(int argc,Args a){
    auto g=geometry(a[0]);
    auto point=[&](int j){return g[integer(a[j],0,g.size()-1)].xyz;};
    auto first=sub(point(1),point(2));
    if(argc==3) return hajimu_number(sqrt(dot3(first,first)));
    auto axis=unit(sub(point(3),point(2)));
    double rad;
    if(argc==4) rad=acos(clamp(dot3(unit(first),axis),-1.,1.));
    else{
        auto last=sub(point(4),point(3));
        auto v=unit(cross3(axis,first)),w=unit(cross3(axis,last));
        rad=atan2(dot3(axis,cross3(v,w)),dot3(v,w));
    }
    return hajimu_number(rad*180/acos(-1.));
}
static Value xyzFormula(int,Args a){
    Counts counts;
    for(auto& atom:geometry(a[0])) ++counts[atom.symbol];
    return textValue(hill(counts));
}
static pair<Point,double> massCenter(const Geometry& g){
    Point origin{};
    double total=0;
    for(auto& atom:g){
        double m=massOf(atom.symbol);
        for(int k=0;k<3;++k) origin[k]+=m*atom.xyz[k];
        total+=m;
    }
    for(auto& v:origin) v/=total;
    return {origin,total};
}
#include "motion.hpp"
template<bool gyration> static Value center(int,Args a){
    auto g=geometry(a[0]);
    auto [origin,total]=massCenter(g);
    if(!gyration) return vectorValue(origin);
    double spread=0;
    for(auto& atom:g){
        auto delta=sub(atom.xyz,origin);
        spread+=massOf(atom.symbol)*dot3(delta,delta);
    }
    return hajimu_number(sqrt(spread/total));
}
// 機械学習向けに同じ特徴量順でまとめて計算。分子の異性体は区別しない。
static Value descriptors(int,Args a){
    int n=len(a[0]),k=len(a[1]);
    check(n>0 && k<=118 && n<=1000000/(k+3),"特徴量は100万セルまでです");
    vector<string> columns;
    for(int j=0;j<k;++j){
        auto s=str(at(a[1],j));
        lookup(s);
        check(find(columns.begin(),columns.end(),s)==columns.end(),"元素列が重複しています");
        columns.push_back(s);
    }
    vector<vector<double>> table;
    for(int i=0;i<n;++i){
        auto counts=atoms(at(a[0],i));
        double total=0;
        for(auto& entry:counts) total+=entry.second;
        vector<double> row{molarMass(counts),total,total-counts["H"]};
        for(auto& s:columns) row.push_back(counts[s]);
        table.push_back(std::move(row));
    }
    auto out=hajimu_array();
    for(auto& row:table){
        auto r=hajimu_array();
        for(double x:row) hajimu_array_push(&r,hajimu_number(x));
        hajimu_array_push(&out,r);
    }
    return out;
}
PLUGIN("hajimu_chemistry",
       API("元素情報","element",symbolInfo,1),API("組成式","hill_formula",formula,1),
       API("実験式","empirical_formula",empirical,1),
       API("物質量収支","reaction_moles",reaction<false>,3),API("質量収支","reaction_grams",reaction<true>,3),
       API("距離行列","distance_matrix",pairDistances<false>,1),API("近接原子対","neighbor_pairs",pairDistances<true>,2),
       API("原子数","composition",composition<false>,1),API("質量百分率","mass_percent",composition<true>,1),
       API("モル質量","molar_mass",molar,1),API("物質量","moles",convertAmount<false>,2),
       API("質量","grams",convertAmount<true>,2),API("反応係数","balance",balance,2),
       API("分子特徴量","descriptors",descriptors,2),
       API("座標読込","read_xyz",readXYZ<false>,1),API("座標保存","write_xyz",writeXYZ<false>,2),
       API("軌跡読込","read_trajectory",readXYZ<true>,1),API("軌跡保存","write_trajectory",writeXYZ<true>,2),
       API("周期距離","periodic_distance",periodic,4),
       API("周期距離行列","periodic_distance_matrix",pairDistances<false>,2),
       API("周期近接原子対","periodic_neighbor_pairs",pairDistances<true>,3),
       API("セル内移動","wrap_xyz",wrapXYZ,2),
       API("軌跡連結","unwrap_trajectory",trajectoryMotion<true>,2),
       API("平均二乗変位","mean_square_displacement",trajectoryMotion<false>,1),
       API("座標平行移動","translate_xyz",transformXYZ,2),
       API("座標回転","rotate_xyz",transformXYZ,4),
       API("重心移動","center_xyz",transformXYZ,1),
       API("慣性テンソル","inertia_tensor",shapeTensor<true>,1),
       API("回転半径テンソル","gyration_tensor",shapeTensor<false>,1),
       API("構造重ね合わせ","align_xyz",alignment::fit<true>,2),
       API("構造偏差","aligned_rmsd",alignment::fit<false>,2),
       API("軌跡揺らぎ","trajectory_fluctuations",alignment::trajectory,2),
       API("分子式","xyz_formula",xyzFormula,1),API("重心","center_of_mass",center<false>,1),
       API("慣性半径","radius_of_gyration",center<true>,1),API("原子間距離","distance",measure,3),
       API("結合角","angle",measure,4),API("二面角","dihedral",measure,5))
