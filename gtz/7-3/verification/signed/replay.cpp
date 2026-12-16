// Verify the recorded geometry and rederive an integral combination for
// each terminal exclusion. Build -DINDEPENDENT for separate row reconstruction.
#ifdef NDEBUG
#error assertions are required
#endif
#define PILOT_LIBRARY
#ifdef WINDOW
#include "wpilot.cpp"
constexpr int version_expected=2;
#else
#include "pilot.cpp"
constexpr int version_expected=1;
#endif
#include <sstream>
#ifdef INDEPENDENT
#ifdef FAST_CHECK
#include "../signed_verify_native_dec12/audit_node_fast.hpp"
#else
#include "../signed_verify_native_dec12/audit_node.hpp"
#endif
#endif
struct Totals{
    I roots=0,nodes=0,splits=0,kept=0,order=0,loc=0,gram=0,lp=0,early=0,empty=0,weights=0;
} st;
struct Cursor{
    const string &s;size_t p=0;
    int integer(){
        assert(p<s.size()&&s[p]>='0'&&s[p]<='9');int v=0;
        do{v=v*10+s[p++]-'0';assert(v<=1000000);}while(p<s.size()&&s[p]>='0'&&s[p]<='9');
        return v;
    }
};
static void verify_root_box(const Box&b){
    for(auto a:b.x)assert(-S<=a.a&&a.a<=a.b&&a.b<=S);
}
int main(int argc,char **argv){
    // tree prefix, expected branch and exact original source path, [start,end) of
    // required replay coverage. The last optional pair permits sharded replay.
    assert(argc==6||argc==8);
    string name=argv[1],expected=argv[3],tag,path,line;
    ifstream g(name+".tree",ios::binary),k(name+".retained",ios::binary);assert(g&&k);
    int version,m,cap,lo,hi;g>>tag>>version>>branch>>m>>cap>>lo>>hi>>path;
    assert(g&&tag=="GTZ7"&&version==version_expected&&branch==atoi(argv[2])&&branch>=0&&branch<=2&&path==expected);
    int end=atoi(argv[5]);assert(lo==atoi(argv[4])&&lo>=0&&lo<end&&hi>=end&&m>0&&m<=65536&&cap>0);
    int from=argc==8?atoi(argv[6]):lo,to=argc==8?atoi(argv[7]):end;
    assert(lo<=from&&from<to&&to<=end);getline(g,line);assert(line.empty());
    config();initcenters();
    ifstream f;int num=1;
    if(path!="-"){
        int grid;f.open(path);f>>grid>>num;assert(f&&grid==S&&num>=end);getline(f,line);
        for(int i=0;i<lo;i++)assert(getline(f,line));
    }else assert(lo==0&&end==1);
    I skipped_retained=0;
#ifdef FAST_CHECK
    ofstream monitor(name+"."+to_string(from)+".progress");
#else
    auto&monitor=cerr;
#endif
    vector<Visit> todo;Witness w;
    auto tic=chrono::steady_clock::now();
    auto seconds=[&](){return chrono::duration<double>(chrono::steady_clock::now()-tic).count();};
    double last=0;
    for(int i=lo;i<to;i++){
        Box src;int id=i,depth=0;
        if(path=="-"){
            for(int r=0;r<4;r++)for(int c=0;c<3;c++)
                src.x[3*r+c]={r==0||c==0?0:-S,S};
        }else{
            assert(getline(f,line));istringstream a(line);a>>id>>depth;
            for(auto &x:src.x)a>>x.a>>x.b;
            assert(a&&depth>=0);string garbage;assert(!(a>>garbage));
        }
        verify_root_box(src);
        assert(getline(g,line));istringstream row(line);int i0,d0,j0;
        string program,extra;row>>i0>>j0>>d0>>program;
        assert(row&&i0==i&&j0==id&&depth==d0&&!(row>>extra));
        if(i<from){
            for(char c:program)if(c=='K'){assert(getline(k,line));skipped_retained++;}
            continue;
        }
        Cursor stream{program};todo.push_back({src,0});
        while(!todo.empty()){
            auto item=todo.back();todo.pop_back();
            auto before=item.b,after=before;
            bool valid=contract(after);
            assert(stream.p<program.size());char c=program[stream.p++];
            int arg=(c=='P'||c=='B'||c=='L')?stream.integer():-1;
            assert((c=='O')==(!valid));st.nodes++;w.n=0;
            if(c=='O')st.order++;
            else if(c=='G'){assert(gram(after));st.gram++;}
            else if(c=='L'){assert(arg==local(after));st.loc++;}
            else if(c=='I'){assert(!intervals(after));st.empty++;}
            else if(c=='D'||c=='P'){
                if(c=='P')assert(1<=arg&&arg<=m);
                int t=separate(after,c=='D'?1:arg,w);
                assert(t==arg&&w.n>0&&w.n<640&&exact(w));
                st.weights+=w.n;
                if(c=='P')st.lp++;else st.early++;
            }else if(c=='B'){
                int axis=arg;assert(axis>=0&&axis<12);
                auto low=after,high=after;auto x=after.x[axis];
                I cut=x.a+(x.b-x.a)/2;assert(x.a<cut&&cut<x.b);
                low.x[axis].b=high.x[axis].a=cut;
                todo.push_back({high,item.d+1});todo.push_back({low,item.d+1});st.splits++;
            }else if(c=='K'){
                int fid,fd;assert(getline(k,line));
                istringstream text(line);text>>fid>>fd;assert(text&&fid==i&&fd==depth+item.d);
                for(auto x:after.x){I a,b;text>>a>>b;assert(text&&a==x.a&&b==x.b);}
                assert(!(text>>extra));st.kept++;
            }else assert(false);
#ifdef INDEPENDENT
            assert(audit_node(branch,before,after,c,arg,w));
#endif
        }
        assert(stream.p==program.size());st.roots++;
        if(st.roots%512==0&&seconds()-last>15){
            monitor<<name<<" verified "<<st.roots<<" of "<<to-from<<" roots / "<<st.nodes<<" nodes / "<<seconds()<<"s"<<endl;last=seconds();
        }
    }
    if(to==end){assert(g.peek()==EOF&&k.peek()==EOF);}
    assert(st.roots==to-from&&st.nodes==2*st.splits+st.roots);
    assert(st.roots+st.splits==st.order+st.gram+st.loc+st.lp+st.early+st.empty+st.kept);
#ifdef INDEPENDENT
    string kind="independent";
#else
    string kind="primary";
#endif
    cout<<"{\"status\":\"PASS\",\"replay\":\""<<kind<<"\",\"branch\":"<<branch<<",\"version\":"<<version<<",\"from\":"<<from<<",\"to\":"<<to<<",\"roots\":"<<st.roots<<",\"nodes\":"<<st.nodes<<",\"splits\":"<<st.splits<<",\"retained\":"<<st.kept<<",\"order\":"<<st.order<<",\"gram\":"<<st.gram<<",\"local\":"<<st.loc<<",\"lp\":"<<st.lp<<",\"direct\":"<<st.early<<",\"interval\":"<<st.empty<<",\"weights\":"<<st.weights<<",\"seconds\":"<<seconds()<<"}"<<endl;
}

