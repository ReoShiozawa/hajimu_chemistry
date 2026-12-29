#pragma once
#include "weights.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <cctype>

using Counts=map<string,int64_t>;
static const Element& lookup(const string& symbol){
    auto it=elements.find(symbol);
    check(it!=elements.end(),"未知の元素: "+symbol);
    return it->second;
}
static double massOf(const string& symbol){
    double m=lookup(symbol).mass;
    check(m>0,"標準原子量の定義がありません: "+symbol);
    return m;
}
static double molarMass(const Counts& atoms){
    double m=0;
    for(auto& [s,n]:atoms) m+=massOf(s)*n;
    return m;
}
struct Formula{
    const string& input;
    size_t pos=0;
    char current()const{return pos<input.size()?input[pos]:0;}
    bool digit()const{return current()>='0' && current()<='9';}
    string where() const {return " (バイト位置 "+to_string(pos+1)+")";}
    int multiplier(){
        if(!digit()) return 1;
        check(current()!='0',"係数は0から始められません"+where());
        int v=0;
        while(digit()){
            v=10*v+input[pos++]-'0';
            check(v<=1000000,"係数は100万までです"+where());
        }
        return v;
    }
    static void merge(Counts& dst,const Counts& src,int times){
        for(auto& [symbol,n]:src){
            auto& count=dst[symbol];
            count+=n*times;
            check(count<=1000000000,"元素ごとの原子数は10億までです");
        }
    }
    bool separator()const{return current()=='.' || input.compare(pos,2,"·")==0;}
    Counts group(int depth){
        check(depth<=24,"括弧の入れ子は24段までです");
        Counts out;
        while(current() && current()!=')' && current()!=']' && !separator()){
            char c=current();
            if(c=='(' || c=='['){
                ++pos;
                auto child=group(depth+1);
                check(current()==(c=='('?')':']'),"括弧が対応していません"+where());
                ++pos;
                merge(out,child,multiplier());
            }else{
                check(c>='A' && c<='Z',"元素記号が必要です"+where());
                string symbol(1,input[pos++]);
                if(current()>='a' && current()<='z') symbol+=input[pos++];
                lookup(symbol);
                merge(out,{{symbol,1}},multiplier());
            }
        }
        check(!out.empty(),"空の式または括弧です"+where());
        return out;
    }
    Counts parse(){
        check(input.size()<=4096,"式が長すぎます");
        auto result=group(0);
        while(separator()){
            pos+=current()=='.'?1:2;
            int k=multiplier();
            merge(result,group(0),k);
        }
        check(pos==input.size(),"余分な記号です"+where());
        return result;
    }
};
static Counts atoms(const Value& v){
    string input=str(v);
    return Formula{input}.parse();
}
static string hill(Counts counts){
    string result;
    auto add=[&](const string& s,int64_t n){
        result+=s;
        if(n>1) result+=to_string(n);
    };
    if(counts.count("C")){
        add("C",counts.at("C"));counts.erase("C");
        if(counts.count("H")){add("H",counts.at("H"));counts.erase("H");}
    }
    for(auto& [s,n]:counts) add(s,n);
    return result;
}
static Value symbolInfo(int,Args a){
    auto& e=lookup(str(a[0]));
    Value result=hajimu_array();
    hajimu_array_push(&result,hajimu_number(e.z));
    hajimu_array_push(&result,e.mass?hajimu_number(e.mass):hajimu_null());
    return result;
}
static Value formula(int,Args a){return textValue(hill(atoms(a[0])));}
static Value molar(int,Args a){return hajimu_number(molarMass(atoms(a[0])));}
template<bool percent> static Value composition(int,Args a){
    auto counts=atoms(a[0]);
    double mass=percent?molarMass(counts):1;
    Value result=hajimu_array();
    for(auto& [s,n]:counts){
        auto row=hajimu_array();
        hajimu_array_push(&row,textValue(s));
        hajimu_array_push(&row,hajimu_number(percent?100*n*massOf(s)/mass:n));
        hajimu_array_push(&result,row);
    }
    return result;
}
template<bool toGrams> static Value convertAmount(int,Args a){
    double mass=molarMass(atoms(a[0])),x=num(a[1]);
    double result=toGrams?mass*x:x/mass;
    check(x>=0 && isfinite(result),"負の量または計算範囲外です");
    return hajimu_number(result);
}

// 元素保存の連立方程式を有理数で解く。自由度が1でない式に任意の係数を返さない。
static Value balance(int,Args a){
    using namespace boost::multiprecision;
    int left=len(a[0]),right=len(a[1]);
    check(left>0 && right>0 && left<=20 && right<=20,"左右各1〜20項の式が必要です");
    int n=left+right;
    map<string,vector<cpp_rational>> rows;
    for(int i=0;i<n;++i){
        auto group=atoms(i<left?at(a[0],i):at(a[1],i-left));
        for(auto& [s,c]:group){
            auto& row=rows[s];
            row.resize(n);
            row[i]=i<left?c:-c;
        }
    }
    vector<vector<cpp_rational>> matrix;
    for(auto& item:rows) matrix.push_back(std::move(item.second));
    int rank=0,freeColumn=-1;
    vector<int> pivot;
    for(int col=0;col<n;++col){
        int i=rank;
        while(i<int(matrix.size()) && matrix[i][col]==0) ++i;
        if(i==int(matrix.size())){freeColumn=col;continue;}
        swap(matrix[i],matrix[rank]);
        auto divisor=matrix[rank][col];
        for(auto& x:matrix[rank]) x/=divisor;
        for(int k=0;k<int(matrix.size());++k) if(k!=rank && matrix[k][col]!=0){
            auto scale=matrix[k][col];
            for(int j=0;j<n;++j) matrix[k][j]-=scale*matrix[rank][j];
        }
        pivot.push_back(col);
        ++rank;
    }
    check(rank<n,"原子数を保存する解がありません");
    check(rank==n-1,"係数を一意に決められません");
    vector<cpp_rational> solution(n,1);
    cpp_int factor=1;
    for(int i=0;i<rank;++i){
        auto& x=solution[pivot[i]];
        x=-matrix[i][freeColumn];
        check(x>0,"正の係数のみでは釣り合いません");
        factor=lcm(factor,denominator(x));
    }
    vector<double> values;
    for(auto& x:solution){
        x*=factor;
        check(x<=9007199254740991LL,"係数が数値精度を超えています");
        values.push_back(x.convert_to<double>());
    }
    auto out=hajimu_array();
    for(double x:values) hajimu_array_push(&out,hajimu_number(x));
    return out;
}
