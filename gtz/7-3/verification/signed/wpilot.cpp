#define SIEVE_LIBRARY
#include "window.cpp"
struct Center{I eps,sign[12],num[12],den[12];};
vector<Center> centers;
void initcenters(){
    if(branch==1)return;
    ifstream f(branch==0?"../interval_dec4/all_empty_balanced/all_centers.tsv":"center2.txt");
    int n;f>>n;assert(n==(branch==0?45:4));
    for(int j=0;j<n;j++){
        Center c;I d;f>>d;assert(d>0&&S%d==0);c.eps=S/d;
        for(int i=0;i<12;i++)f>>c.sign[i]>>c.num[i]>>c.den[i];
        assert(f);centers.push_back(c);
    }
}
int local(const Box&b){
    for(int j=0;j<(int)centers.size();j++){
        auto &c=centers[j];bool ok=true;
        for(int i=0;i<12&&ok;i++){
            I l=b.x[i].a,h=b.x[i].b,s=c.sign[i],n=c.num[i],d=c.den[i];
            if(!s)ok=l>=-c.eps&&h<=c.eps;
            else{
                I a=(s<0?-h:l)+c.eps,t=(s<0?-l:h)-c.eps;
                ok=a>=0&&Z(a)*a*d>=Z(n)*S*S&&(t<=0||Z(t)*t*d<=Z(n)*S*S);
            }
        }
        if(ok)return j;
    }return -1;
}
bool contract(Box&b){
    auto x=b.x;
    auto order=[&](int a,int l){x[a].a=max(x[a].a,x[l].a);x[l].b=min(x[l].b,x[a].b);};
    for(int pass=0;pass<2;pass++){
        if(branch!=1){
            for(int i=1;i<(branch==0?12:9);i++){
                x[i].a=max(x[i].a,-x[0].b);x[i].b=min(x[i].b,x[0].b);
                x[0].a=max(x[0].a,max(x[i].a,-x[i].b));
            }
            order(1,2);order(3,6);if(!branch)order(6,9);
        }else{order(0,3);order(6,9);order(1,2);}
        for(auto p:b.x)if(p.a>p.b)return false;
    }return true;
}
bool gram(const Box&b){
    auto x=b.x;
    for(int rev=0;rev<2;rev++){
        int n=rev?4:3,m=rev?3:4;I top=0;
        for(int i=0;i<n;i++){
            I sum=0;
            for(int k=0;k<n;k++){
                I l=0,h=0;
                for(int j=0;j<m;j++){
                    auto a=x[rev?3*i+j:3*j+i],t=x[rev?3*k+j:3*j+k];
                    l+=min(min(a.a*t.a,a.a*t.b),min(a.b*t.a,a.b*t.b));
                    h+=max(max(a.a*t.a,a.a*t.b),max(a.b*t.a,a.b*t.b));
                }
                sum+=max(h,-l);
            }top=max(top,sum);
        }
        if(top<=6*S*S)return true;
    }
    return false;
}
Box root(){
    Box b;
    for(auto &x:b.x)x={-S,S};
    for(int i:{0,1,2,3,6,9})b.x[i].a=0;
    return b;
}
struct Visit{Box b;int d;};
#ifndef PILOT_LIBRARY
int main(int argc,char**argv){
    assert(argc>=5);branch=atoi(argv[1]);int sweeps=atoi(argv[2]),limit=atoi(argv[3]);config();initcenters();
    vector<Visit> todo;
    if(string(argv[4])=="root"){
        assert(branch!=1);todo.push_back({root(),0});
    }else{
        ifstream f(argv[4]);Box a;
        while(f>>a.x[0].a>>a.x[0].b){
            for(int i=1;i<12;i++)f>>a.x[i].a>>a.x[i].b;
            assert(f);todo.push_back({a,0});
        }
    }
    int count=0,closed=0,depth=0,sub=0,term=0,loc=0,g=0,lp=0,sw=0;Witness w;
    auto st=chrono::steady_clock::now();
    auto progress=[&](){cout<<"nodes "<<count<<" complete roots "<<closed<<" maxdepth "<<depth<<" split "<<sub<<" local "<<loc<<" gram "<<g<<" lp "<<lp<<" sweeps "<<sw<<" terminal "<<term<<" todo "<<todo.size()<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<endl;};
    int walk=0;
    while(!todo.empty()&&count<limit){
        auto item=todo.back();todo.pop_back();int d=item.d;auto b=item.b;
        if(!d)walk=0;
        ++count;++walk;
        if(count%25000==0)progress();
        depth=max(depth,d);
        if(!contract(b)){}
        else if(gram(b))g++;
        else if(local(b)>=0)loc++;
        else{
            int t=separate(b,sweeps,w);
            if(t!=0){lp++;sw+=max(t,1);}
            else{
                int k=-1;I width=1;
                for(int i=0;i<12;i++)if(b.x[i].b-b.x[i].a>width){width=b.x[i].b-b.x[i].a;k=i;}
                if(k<0){if(term++==0){cout<<"GRID";for(auto x:b.x)cout<<" "<<x.a<<" "<<x.b;cout<<endl;}}
                else{
                    Box other=b;other.x[k].a=b.x[k].b=b.x[k].a+width/2;
                    todo.push_back({other,d+1});todo.push_back({b,d+1});sub++;continue;
                }
            }
        }
        if(todo.empty()||!todo.back().d){closed++;if(walk>500)cout<<"cost "<<walk<<" root "<<closed<<endl;}
    }
    progress();
}
#endif

