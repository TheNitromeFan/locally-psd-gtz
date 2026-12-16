// Independent exact node checker. Include after pilot.cpp with PILOT_LIBRARY.
// It uses only shared Box/Witness types; no proposal configuration, intervals,
// active rows, contraction, or floating-point arithmetic is consulted.
#pragma once
#include <map>
#include <tuple>
#include <set>
#include <stdexcept>
#include <limits>
#include "local_centers.hpp"
namespace signed_independent {
using Wide=__int128;
using Small=long long;
constexpr Small grid=65536,scale=16777216;
inline Wide magnitude(Wide x){return x<0?-x:x;}
inline void demand(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
inline bool fits64(Wide x){return x>=std::numeric_limits<Small>::min()&&x<=std::numeric_limits<Small>::max();}
inline Small narrow(Wide x){demand(fits64(x),"source int64 arithmetic bound");return Small(x);}
using Poly=std::map<unsigned long long,Small>;
inline Poly product(const Poly&a,const Poly&b){Poly c;for(auto x:a)for(auto y:b)c[x.first+y.first]+=x.second*y.second;for(auto i=c.begin();i!=c.end();)if(!i->second)i=c.erase(i);else ++i;return c;}
inline void plus(Poly&a,const Poly&b,Small s=1){for(auto x:b){a[x.first]+=s*x.second;if(!a[x.first])a.erase(x.first);}}
struct Relation{int target;std::vector<std::tuple<int,int,int>> terms;};
struct Chart{
    std::array<std::array<int,3>,35> triples;
    std::array<Poly,35> minors;
    std::array<int,12> coord,orientation;
    std::vector<Relation> relations;
    std::vector<std::array<int,35>> inequalities;
    int pivot,which;
    std::pair<int,int> oriented(std::array<int,3> t)const{
        int sign=1;for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){demand(t[i]!=t[j],"repeated bracket row");if(t[i]>t[j])sign=-sign;}
        std::sort(t.begin(),t.end());for(int j=0;j<35;j++)if(triples[j]==t)return {j,sign};
        throw std::runtime_error("invalid bracket");
    }
    explicit Chart(int branch):which(branch){
        demand(0<=branch&&branch<=2,"branch range");
        int k=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int c=b+1;c<7;c++)triples[k++]={a,b,c};
        const std::array<int,3> pv=branch==0?std::array<int,3>{0,1,2}:(branch==1?std::array<int,3>{2,3,4}:std::array<int,3>{3,4,5});
        pivot=oriented(pv).first;
        std::array<Poly,3> frame[7];std::vector<int> free;
        for(int r=0;r<7;r++){
            auto p=std::find(pv.begin(),pv.end(),r);
            if(p!=pv.end())frame[r][p-pv.begin()][0]=1;
            else{int q=free.size();free.push_back(r);for(int c=0;c<3;c++)frame[r][c][1ULL<<(4*(3*q+c))]=1;}
        }
        for(int j=0;j<35;j++){
            std::array<int,3> p={0,1,2};do{
                int sign=1;for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)if(p[a]>p[b])sign=-sign;
                plus(minors[j],product(product(frame[triples[j][0]][p[0]],frame[triples[j][1]][p[1]]),frame[triples[j][2]][p[2]]),sign);
            }while(std::next_permutation(p.begin(),p.end()));
        }
        demand(minors[pivot]==Poly{{0,1}},"pivot determinant");
        for(int a=0;a<12;a++){
            int found=0;for(int j=0;j<35;j++)if(minors[j].size()==1&&minors[j].begin()->first==(1ULL<<(4*a))){coord[a]=j;orientation[a]=minors[j].begin()->second;found++;}
            demand(found==1&&(orientation[a]==1||orientation[a]==-1),"coordinate determinant");
        }
        std::set<std::tuple<int,std::vector<std::tuple<int,int,int>>>> seen;
        for(int j=0;j<35;j++){
            int overlap=0;for(int r:triples[j])overlap+=std::find(pv.begin(),pv.end(),r)!=pv.end();if(overlap>1)continue;
            for(int row:triples[j]){
                if(std::find(pv.begin(),pv.end(),row)!=pv.end())continue;
                Relation rel;rel.target=j;int f=std::find(free.begin(),free.end(),row)-free.begin();
                for(int c=0;c<3;c++){
                    if(std::find(triples[j].begin(),triples[j].end(),pv[c])!=triples[j].end())continue;
                    auto replaced=triples[j];for(int&i:replaced)if(i==row)i=pv[c];auto br=oriented(replaced);
                    int u=coord[3*f+c],v=br.first;rel.terms.emplace_back(orientation[3*f+c]*br.second,std::min(u,v),std::max(u,v));
                }
                std::sort(rel.terms.begin(),rel.terms.end());
                if(!seen.insert(std::make_tuple(j,rel.terms)).second)continue;
                Poly result;for(auto t:rel.terms)plus(result,product(minors[std::get<1>(t)],minors[std::get<2>(t)]),std::get<0>(t));
                demand(result==minors[j],"symbolic determinant identity");relations.push_back(rel);
            }
        }
        demand(relations.size()==30,"thirty determinant identities");
        int two=0,three=0;for(auto&r:relations){two+=r.terms.size()==2;three+=r.terms.size()==3;}demand(two==18&&three==12,"identity degrees");
        for(auto B:triples){std::array<int,35> h;for(int j=0;j<35;j++){int overlap=0;for(int r:triples[j])overlap+=std::find(B.begin(),B.end(),r)!=B.end();int c=1;for(int z=0;z<overlap;z++)c*=-6;h[j]=(branch&&B==std::array<int,3>{0,1,2})?-c:c;}inequalities.push_back(h);}
        if(branch){std::array<int,35> h;for(int j=0;j<35;j++){int r=0;for(int x:triples[j])r+=x<3;h[j]=-3+14*r-49*r*(r-1)/2;}inequalities.push_back(h);}
    }
};
inline const Chart& chart(int b){demand(0<=b&&b<3,"branch range");static const Chart c0(0),c1(1),c2(2);return b==0?c0:(b==1?c1:c2);}
struct Bounds{Small lo,hi;};
inline Wide floor_div(Wide a,Small b){demand(b>0,"division denominator");Wide q=a/b,r=a%b;return q-(r<0);}
inline Wide ceil_div(Wide a,Small b){return -floor_div(-a,b);}
inline std::pair<Wide,Wide> multiply(Bounds a,Bounds b){Wide p[]={Wide(a.lo)*b.lo,Wide(a.lo)*b.hi,Wide(a.hi)*b.lo,Wide(a.hi)*b.hi};return {*std::min_element(p,p+4),*std::max_element(p,p+4)};}
inline bool valid_box(const Box&b){for(auto x:b.x)if(x.a < -grid||x.b>grid||x.a>x.b)return false;return true;}
inline std::vector<std::tuple<int,int,int>> make_chamber(int branch){
    std::vector<std::tuple<int,int,int>> rows;
    if(branch!=1){for(int a=1;a<(branch==0?12:9);a++){rows.emplace_back(0,a,1);rows.emplace_back(0,a,-1);}rows.emplace_back(1,2,-1);rows.emplace_back(3,6,-1);if(!branch)rows.emplace_back(6,9,-1);}
    else{rows.emplace_back(0,3,-1);rows.emplace_back(6,9,-1);rows.emplace_back(1,2,-1);}return rows;
}
inline const std::vector<std::tuple<int,int,int>>& chamber(int branch){
    demand(0<=branch&&branch<3,"chamber branch");static const auto a=make_chamber(0),b=make_chamber(1),c=make_chamber(2);return branch==0?a:(branch==1?b:c);
}
inline bool contract_independent(int b,Box& x){
    const auto& rows=chamber(b);
    for(int pass=0;pass<1024;pass++){
        bool changed=false;for(auto t:rows){int a=std::get<0>(t),j=std::get<1>(t),s=std::get<2>(t);
            Small l=std::max(x.x[a].a,s==1?-x.x[j].b:x.x[j].a);changed|=l!=x.x[a].a;x.x[a].a=l;
            if(s==1){l=std::max(x.x[j].a,-x.x[a].b);changed|=l!=x.x[j].a;x.x[j].a=l;}
            else{Small h=std::min(x.x[j].b,x.x[a].b);changed|=h!=x.x[j].b;x.x[j].b=h;}
            if(x.x[a].a>x.x[a].b||x.x[j].a>x.x[j].b)return false;
        }if(!changed)return true;
    }throw std::runtime_error("chamber propagation did not stabilize");
}
inline bool interval_bounds(const Chart&c,const Box&b,std::array<Bounds,70>&v){
    for(int j=0;j<35;j++)v[j]={-scale,scale};v[c.pivot]={scale,scale};
    for(int a=0;a<12;a++){Small lo=b.x[a].a,hi=b.x[a].b;if(c.orientation[a]<0){Small t=lo;lo=-hi;hi=-t;}v[c.coord[a]]={lo*(scale/grid),hi*(scale/grid)};}
    for(unsigned degree=2;degree<=3;degree++)for(auto&r:c.relations)if(r.terms.size()==degree){Wide lo=0,hi=0;
        for(auto t:r.terms){auto p=multiply(v[std::get<1>(t)],v[std::get<2>(t)]);if(std::get<0>(t)>0){lo+=p.first;hi+=p.second;}else{lo-=p.second;hi-=p.first;}}
        narrow(lo);narrow(hi);auto&z=v[r.target];z.lo=std::max(z.lo,narrow(floor_div(lo,scale)));z.hi=std::min(z.hi,narrow(ceil_div(hi,scale)));if(z.lo>z.hi)return false;
    }
    for(int j=0;j<35;j++){auto z=v[j];Wide a=Wide(z.lo)*z.lo,b=Wide(z.hi)*z.hi;v[j+35]={z.lo<=0&&z.hi>=0?0:narrow(floor_div(std::min(a,b),scale)),narrow(ceil_div(std::max(a,b),scale))};}return true;
}
struct IntegralRow{
    Wide c=0,l1=0;std::array<Small,35> coeff{};std::array<int,35> indices{};int additions=0;
    explicit IntegralRow(Wide initial=0):c(initial){narrow(c);}
    void add(int j,Wide w,const std::array<Bounds,70>&v){
        demand(0<=j&&j<70,"row index");narrow(w);Wide t=w*(v[j].hi-v[j].lo);narrow(t);c+=w*(v[j].hi+v[j].lo);narrow(c);
        if(t){demand(additions<35,"source row storage bound");indices[additions]=j;coeff[additions++]=narrow(t);l1+=magnitude(t);narrow(l1);}
    }
};
template<class Callback> inline int emit_rows(const Chart&c,const std::array<Bounds,70>&v,Callback&& consume){
    int count=0;bool stopped=false;
    auto push=[&](const IntegralRow&r){if(stopped)return;if(r.c>=r.l1)return;demand(count<640,"active row bound");narrow(r.c+r.l1);consume(r,count++);if(r.c+r.l1<0)stopped=true;};
    for(auto h:c.inequalities){IntegralRow r;for(int j=0;j<35;j++)r.add(j+35,Wide(scale)*h[j],v);push(r);if(stopped)return count;}
    for(auto t:chamber(c.which)){IntegralRow r;int a=std::get<0>(t),b=std::get<1>(t);r.add(c.coord[a],Wide(scale)*c.orientation[a],v);r.add(c.coord[b],Wide(scale)*c.orientation[b]*std::get<2>(t),v);push(r);if(stopped)return count;}
    for(int j=0;j<35;j++)if(j!=c.pivot){Small a=v[j].lo,b=v[j].hi;IntegralRow sec(-2*Wide(a)*b);sec.add(j,a+b,v);sec.add(j+35,-scale,v);push(sec);if(stopped)return count;
        const Small points[]={a,(a+b)/2,b};for(Small t:points){IntegralRow r(2*Wide(t)*t);r.add(j,-2*Wide(t),v);r.add(j+35,scale,v);push(r);if(stopped)return count;}
    }
    for(auto&r:c.relations)for(int orientation:{-1,1})for(unsigned mask=0;mask<(1U<<r.terms.size());mask++){
        IntegralRow row;row.add(r.target,-Wide(orientation)*scale,v);
        for(unsigned z=0;z<r.terms.size();z++){auto t=r.terms[z];int s=orientation*std::get<0>(t),i=std::get<1>(t),j=std::get<2>(t);bool bit=(mask>>z)&1;Small l=bit?v[i].hi:v[i].lo,h=(bit^(s==1))?v[j].hi:v[j].lo;row.c-=2*Wide(s)*l*h;narrow(row.c);row.add(i,Wide(s)*h,v);row.add(j,Wide(s)*l,v);}push(row);if(stopped)return count;
    }return count;
}
inline std::vector<IntegralRow> regenerate_rows(const Chart&c,const std::array<Bounds,70>&v){
    std::vector<IntegralRow> out;out.reserve(540);emit_rows(c,v,[&](const IntegralRow&r,int){out.push_back(r);});return out;
}
inline bool weighted_negative(const std::vector<IntegralRow>&rows,const Witness&w){
    if(w.n<=0||w.n>640)return false;Wide constant=0;std::array<Wide,70> a{};
    for(int t=0;t<w.n;t++){if(w.j[t]<0||w.j[t]>=int(rows.size())||w.wt[t]<=0||w.wt[t]>(1LL<<40))return false;const auto&r=rows[w.j[t]];constant+=r.c*w.wt[t];for(int j=0;j<r.additions;j++)a[r.indices[j]]+=Wide(r.coeff[j])*w.wt[t];}
    // Every individual source coefficient has magnitude <2^63, each row has
    // at most35 terms, and at most640 weights <=2^40 occur. The total absolute
    // sum is <640*36*2^103 <2^118, strictly inside signed128 arithmetic.
    for(Wide x:a)constant+=magnitude(x);return constant<0;
}
inline bool streaming_negative(const Chart&c,const std::array<Bounds,70>&v,const Witness&w){
    if(w.n<=0||w.n>640)return false;
    std::array<Wide,640> weights{};int largest=-1;
    for(int t=0;t<w.n;t++){
        if(w.j[t]<0||w.j[t]>=640||w.wt[t]<=0||w.wt[t]>(1LL<<40))return false;
        weights[w.j[t]]+=w.wt[t];largest=std::max(largest,w.j[t]);
    }
    Wide constant=0;std::array<Wide,70> coeff{};
    int count=emit_rows(c,v,[&](const IntegralRow&r,int index){
        Wide weight=weights[index];if(!weight)return;
        constant+=r.c*weight;for(int j=0;j<r.additions;j++)coeff[r.indices[j]]+=Wide(r.coeff[j])*weight;
    });
    if(largest>=count)return false;
    for(Wide x:coeff)constant+=magnitude(x);
    return constant<0;
}
inline bool gram_exclusion(const Box&b){
    for(int transpose=0;transpose<2;transpose++){int n=transpose?4:3,m=transpose?3:4;Wide norm=0;
        for(int i=0;i<n;i++){Wide row=0;for(int j=0;j<n;j++){Wide lo=0,hi=0;for(int a=0;a<m;a++){auto x=b.x[transpose?3*i+a:3*a+i],y=b.x[transpose?3*j+a:3*a+j];if(i==j){Wide u=Wide(x.a)*x.a,v=Wide(x.b)*x.b;lo+=x.a<=0&&x.b>=0?0:std::min(u,v);hi+=std::max(u,v);}else{auto p=multiply({x.a,x.b},{y.a,y.b});lo+=p.first;hi+=p.second;}}row+=std::max(magnitude(lo),magnitude(hi));}norm=std::max(norm,row);}if(norm<=6*Wide(grid)*grid)return true;
    }return false;
}
inline bool local_exclusion(int branch,const Box&b,int index){
    if(branch==1||index<0||index>=(branch==0?45:4))return false;const auto&c=branch==0?local_caps_0[index]:local_caps_2[index];
    for(int i=0;i<12;i++){Small lo=b.x[i].a,hi=b.x[i].b;int s=c.sign[i];if(!s){if(lo < -c.eps||hi>c.eps)return false;continue;}if(s<0){Small old=lo;lo=-hi;hi=-old;}Wide lower=lo+c.eps,upper=hi-c.eps,radicand=Wide(c.num[i])*grid*grid;if(lower<0||lower*lower*c.den[i]<radicand||(upper>0&&upper*upper*c.den[i]>radicand))return false;}return true;
}
inline std::string& last_error(){static std::string text;return text;}
inline bool audit(int b,const Box&before,const Box&after,char action,int arg,const Witness&w){
    demand(0<=b&&b<3&&valid_box(before),"invalid input branch/box");Box enclosure=before;bool possible=contract_independent(b,enclosure);
    if(action=='O')return !possible;demand(possible&&valid_box(after),"invalid contracted box");
    for(int i=0;i<12;i++)demand(before.x[i].a<=after.x[i].a&&after.x[i].b<=before.x[i].b&&after.x[i].a<=enclosure.x[i].a&&enclosure.x[i].b<=after.x[i].b,"unsafe chamber contraction");
    if(action=='G')return gram_exclusion(after);
    if(action=='L')return local_exclusion(b,after,arg);
    if(action=='K')return true;
    if(action=='B'){int axis=-1;Small width=1;for(int i=0;i<12;i++)if(after.x[i].b-after.x[i].a>width){width=after.x[i].b-after.x[i].a;axis=i;}return axis>=0&&axis==arg;}
    if(action!='I'&&action!='D'&&action!='P')return false;
    std::array<Bounds,70> bounds;const auto&c=chart(b);bool nonempty=interval_bounds(c,after,bounds);if(action=='I')return !nonempty;if(!nonempty)return false;
    return streaming_negative(c,bounds,w);
}
} // namespace signed_independent
inline bool audit_node(int branch,const Box&before,const Box&after,char action,int arg,const Witness&w){
    try{signed_independent::last_error().clear();bool ok=signed_independent::audit(branch,before,after,action,arg,w);if(!ok)signed_independent::last_error()="exact predicate failed";return ok;}
    catch(const std::exception&e){signed_independent::last_error()=e.what();return false;}
}
