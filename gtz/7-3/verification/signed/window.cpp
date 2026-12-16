// Native integer outer-polytope pilot. Only exact supports decide exclusions.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <array>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <chrono>
#include <cassert>
using namespace std;
using I=long long;
using Z=__int128;
const I S=65536,T=1LL<<24;
struct Iv{I a,b;I get(int bit)const{return bit?b:a;}};
struct Box{Iv x[12];};
struct Term{int s,i,k;};
struct Expansion{int j,n;Term terms[3];};
int branch,pid,ix[12],sg[12],nh,H[36][35];
Expansion rel[30];
Iv v[70];
void config(){
    ifstream f("config"+to_string(branch)+".txt");f>>pid;
    for(int i=0;i<12;i++)f>>ix[i]>>sg[i];
    for(auto &p:rel){
        f>>p.j>>p.n;assert(p.n==2||p.n==3);
        for(int a=0;a<p.n;a++){auto &t=p.terms[a];f>>t.s>>t.i>>t.k;}
    }
    f>>nh;assert(nh==35+(branch!=0));
    for(int j=0;j<nh;j++)for(int i=0;i<35;i++)f>>H[j][i];
    assert(f);
}
I down(I z){return z>=0?z/T:-((-z+T-1)/T);}
I up(I z){return -down(-z);}
bool intervals(const Box &b){
    for(int i=0;i<35;i++)v[i]={-T,T};
    v[pid]={T,T};
    for(int a=0;a<12;a++){
        auto x=b.x[a];assert(-S<=x.a&&x.a<=x.b&&x.b<=S);
        if(sg[a]==-1)x={-x.b,-x.a};
        v[ix[a]]={x.a*(T/S),x.b*(T/S)};
    }
    for(int m=2;m<=3;m++)for(auto&p:rel)if(p.n==m){
        I lo=0,hi=0;
        for(int a=0;a<m;a++){
            auto t=p.terms[a];auto x=v[t.i],y=v[t.k];
            I l=min(min(x.a*y.a,x.a*y.b),min(x.b*y.a,x.b*y.b));
            I h=max(max(x.a*y.a,x.a*y.b),max(x.b*y.a,x.b*y.b));
            lo+=t.s==1?l:-h;hi+=t.s==1?h:-l;
        }
        auto &j=v[p.j];j.a=max(j.a,down(lo));j.b=min(j.b,up(hi));
        if(j.a>j.b)return false;
    }
    for(int i=0;i<35;i++){
        auto x=v[i];I l=x.a*x.a,h=x.b*x.b;
        v[i+35]={x.a<=0&&x.b>=0?0:down(min(l,h)),up(max(l,h))};
    }
    return true;
}
// Each variable is (l+h+(h-l)*u)/(2T) with -1<=u<=1.
// c and val are exact numerators of the resulting affine forms.
struct Row{
    I c,val[35];
    int n,j[35];double a[35],b,fac,lambda;
    void init(I z){n=0;c=z;lambda=0;}
    void add(int i,I w){
        c+=w*(v[i].a+v[i].b);
        I t=w*(v[i].b-v[i].a);
        if(t){j[n]=i;val[n++]=t;}
    }
    I support()const{I m=c;for(int k=0;k<n;k++)m+=abs(val[k]);return m;}
    bool complete(){
        I l1=0;double ss=0;
        for(int k=0;k<n;k++){l1+=abs(val[k]);a[k]=double(val[k]);ss+=a[k]*a[k];}
        if(c>=l1)return false;
        b=double(c);fac=ss?1.6/ss:0;
        return true;
    }
};
Row active[640];int nr,early;
bool push(){
    auto&r=active[nr];
    if(r.complete()){
        if(r.support()<0){early=nr;nr++;return false;}
        nr++;assert(nr<640);
    }
    return true;
}
bool order(int a,int b,int sign){
    auto&r=active[nr];r.init(0);
    r.add(ix[a],T*sg[a]);r.add(ix[b],T*sg[b]*sign);return push();
}
bool build(){
    nr=0;early=-1;
    for(int t=0;t<nh;t++){
        auto&r=active[nr];r.init(0);
        for(int i=0;i<35;i++)r.add(i+35,T*H[t][i]);
        if(!push())return false;
    }
    if(branch==0||branch==2){
        int m=branch==0?12:9;
        for(int a=1;a<m;a++)for(int s:{1,-1})if(!order(0,a,s))return false;
        if(!order(1,2,-1)||!order(3,6,-1)||(branch==0&&!order(6,9,-1)))return false;
    }else if(!order(0,3,-1)||!order(6,9,-1)||!order(1,2,-1))return false;
    for(int j=0;j<35;j++)if(j!=pid){
        I a=v[j].a,b=v[j].b;
        auto&r=active[nr];r.init(-2*a*b);r.add(j,a+b);r.add(j+35,-T);
        if(!push())return false;
        for(I t:{a,(a+b)/2,b}){
            auto&z=active[nr];z.init(2*t*t);z.add(j,-2*t);z.add(j+35,T);
            if(!push())return false;
        }
    }
    for(auto&p:rel)for(int o:{-1,1})for(int mask=0;mask<(1<<p.n);mask++){
        auto&r=active[nr];r.init(0);r.add(p.j,-o*T);
        for(int a=0;a<p.n;a++){
            auto t=p.terms[a];int s=o*t.s,bit=(mask>>a)&1;
            I l=v[t.i].get(bit),h=v[t.k].get(bit^(s==1));
            r.c-=2*s*l*h;r.add(t.i,s*h);r.add(t.k,s*l);
        }
        if(!push())return false;
    }
    return true;
}
struct Witness{int n=0;int j[640];I wt[640];};
bool exact(const Witness &w){
    Z m=0,agg[70]={};
    for(int t=0;t<w.n;t++){
        auto &r=active[w.j[t]];I x=w.wt[t];
        assert(0<x&&x<=(1LL<<40));
        m+=Z(r.c)*x;
        for(int k=0;k<r.n;k++)agg[r.j[k]]+=Z(r.val[k])*x;
    }
    for(auto a:agg)m+=(a<0?-a:a);
    return m<0;
}
bool extract(Witness &w){
    double mx=0;
    for(int i=0;i<nr;i++)mx=max(mx,active[i].lambda);
    if(!(mx>0))return false;
    w.n=0;
    for(int i=0;i<nr;i++)if(active[i].lambda>0){
        I a=llround(active[i].lambda/mx*(1LL<<38));
        if(a>0){w.j[w.n]=i;w.wt[w.n++]=a;}
    }
    return exact(w);
}
int separate(const Box& b,int sweeps,Witness &w){
    w.n=0;
    if(!intervals(b))return -2;
    if(!build()){w.n=1;w.j[0]=early;w.wt[0]=1;assert(exact(w));return -1;}
    double u[70]={};
    for(int step=1;step<=sweeps;step++){
        for(int i=0;i<nr;i++){
            auto&r=active[i];double d=r.b;
            for(int k=0;k<r.n;k++)d+=r.a[k]*u[r.j[k]];
            if(d>=0)continue;
            double m=-d*r.fac;r.lambda+=m;
            for(int k=0;k<r.n;k++){
                auto&z=u[r.j[k]];z=max(-1.,min(1.,z+m*r.a[k]));
            }
        }
        if(((step&(step-1))==0||step==sweeps||step%16==0)){
            if(extract(w))return step;
            for(int i=0;i<nr;i++)active[i].lambda=0;
        }
    }
    return 0;
}
#ifndef SIEVE_LIBRARY
int main(int argc,char**argv){
    assert(argc>=4);branch=atoi(argv[1]);int sweeps=atoi(argv[2]);config();
    ifstream f(argv[3]);Box b;int n=0,pruned=0,rows=0;vector<int> hist(sweeps+3);
    auto st=chrono::steady_clock::now();Witness w;
    while(f>>b.x[0].a>>b.x[0].b){
        for(int i=1;i<12;i++)f>>b.x[i].a>>b.x[i].b;
        assert(f);int t=separate(b,sweeps,w);hist[t+2]++;n++;if(t){pruned++;rows+=w.n;}
    }
    double sec=chrono::duration<double>(chrono::steady_clock::now()-st).count();
    cout<<n<<" pruned "<<pruned<<" rows "<<rows<<" sec "<<sec<<"\n";
    for(int i=0;i<int(hist.size());i++)if(hist[i])cout<<i-2<<"="<<hist[i]<<" ";cout<<"\n";
}
#endif

