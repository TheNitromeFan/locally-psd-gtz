// Exact finite search for strict empty-family counterexamples.
// Every node operation is logged for independent replay; no float prunes.
#include <array>
#include <vector>
#include <deque>
#include <fstream>
#include <iostream>
#include <string>
#include <algorithm>
#include <cstdint>
#include <chrono>
#include <stdexcept>
using namespace std;using I128=__int128_t;
constexpr int S=65536;
struct Iv{int64_t lo,hi;};
Iv add(Iv a,Iv b){return {a.lo+b.lo,a.hi+b.hi};}
Iv neg(Iv a){return {-a.hi,-a.lo};}
Iv mul(Iv a,Iv b){int64_t z[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};return {*min_element(z,z+4),*max_element(z,z+4)};}
struct Node{array<int,12> lo,hi;int depth=0;uint64_t id=0;};
const int perms[6][4]={{0,1,2,1},{0,2,1,-1},{1,0,2,-1},{1,2,0,1},{2,0,1,1},{2,1,0,-1}};
struct Radical{int sign;int64_t numerator,denominator;};
struct LocalCenter{int radius_denominator;array<Radical,12> entries;};
vector<array<int,3>> triples;vector<array<int,35>> H;vector<LocalCenter> centers;
I128 QMAX=(I128)S*S*S*S*S*S;
bool near_coordinate(int lo,int hi,const Radical&c,int radius_denominator){
 if(S%radius_denominator)throw runtime_error("radius does not divide grid");int eps=S/radius_denominator;
 if(c.sign==0){if(c.numerator)throw runtime_error("zero center");return lo>=-eps&&hi<=eps;}
 if(c.sign!=1&&c.sign!=-1)throw runtime_error("center sign");
 if(c.sign==-1){int z=lo;lo=-hi;hi=-z;}
 I128 a=(I128)lo+eps,b=(I128)hi-eps,rr=(I128)c.numerator*S*S;
 return a>=0&&(I128)c.denominator*a*a>=rr&&(b<=0||(I128)c.denominator*b*b<=rr);
}
int local_reject(const Node&n){
 for(int c=0;c<(int)centers.size();c++){bool inside=true;for(int i=0;i<12;i++)if(!near_coordinate(n.lo[i],n.hi[i],centers[c].entries[i],centers[c].radius_denominator)){inside=false;break;}if(inside)return -1000-c;}
 return -1;
}
int gram_reject(const Node&n){
 int64_t frob=0;for(int i=0;i<12;i++)frob+=max((int64_t)n.lo[i]*n.lo[i],(int64_t)n.hi[i]*n.hi[i]);
 const int64_t threshold=(int64_t)6*S*S;if(frob<=threshold)return -2000;
 for(int transpose=0;transpose<2;transpose++){
  int size=transpose?4:3,inner=transpose?3:4;int64_t bound=0;
  for(int i=0;i<size;i++){
   int64_t row=0;
   for(int j=0;j<size;j++){
    if(i==j){for(int k=0;k<inner;k++){int v=transpose?3*i+k:3*k+i;row+=max((int64_t)n.lo[v]*n.lo[v],(int64_t)n.hi[v]*n.hi[v]);}}
    else{Iv dot{0,0};for(int k=0;k<inner;k++){int u=transpose?3*i+k:3*k+i,v=transpose?3*j+k:3*k+j;dot=add(dot,mul({n.lo[u],n.hi[u]},{n.lo[v],n.hi[v]}));}row+=max(abs(dot.lo),abs(dot.hi));}
   }
   bound=max(bound,row);
  }
  if(bound<=threshold)return transpose?-2002:-2001;
 }
 return -1;
}
bool tighten(Node&n){
 for(int pass=0;pass<3;pass++){
  for(int i=1;i<12;i++){n.lo[i]=max(n.lo[i],-n.hi[0]);n.hi[i]=min(n.hi[i],n.hi[0]);int amin=n.lo[i]>0?n.lo[i]:(n.hi[i]<0?-n.hi[i]:0);n.lo[0]=max(n.lo[0],amin);}
  for(auto ab:vector<pair<int,int>>{{1,2},{3,6},{6,9}}){int a=ab.first,b=ab.second;n.lo[a]=max(n.lo[a],n.lo[b]);n.hi[b]=min(n.hi[b],n.hi[a]);}
  for(int i=0;i<12;i++)if(n.lo[i]>n.hi[i])return false;
 }
 return true;
}
int reject(const Node&n,int passes){
 Iv Y[7][3];for(int r=0;r<7;r++)for(int c=0;c<3;c++){
  if(r>=3&&r<6)Y[r][c]={r-3==c?S:0,r-3==c?S:0};else{int v=3*(r==6?3:r)+c;Y[r][c]={n.lo[v],n.hi[v]};}
 }
 I128 qlo[35],qhi[35];
 for(int i=0;i<35;i++){
  Iv d{0,0};auto&t=triples[i];
  for(auto&p:perms){Iv z=mul(mul(Y[t[0]][p[0]],Y[t[1]][p[1]]),Y[t[2]][p[2]]);d=add(d,p[3]>0?z:neg(z));}
  I128 a=(I128)d.lo*d.lo,b=(I128)d.hi*d.hi;qlo[i]=(d.lo<=0&&d.hi>=0)?0:min(a,b);qhi[i]=min(max(a,b),QMAX);
  if(qlo[i]>QMAX)return -2;
 }
 for(int pass=0;pass<=passes;pass++){
  bool changed=false;
  for(int h=0;h<(int)H.size();h++){
   I128 upper=0;for(int i=0;i<35;i++)upper+=(I128)H[h][i]*(H[h][i]>0?qhi[i]:qlo[i]);if(upper<0)return h;
   if(pass==passes)continue;
   for(int i=0;i<35;i++){
    int a=H[h][i],aa=abs(a);if(a==0||upper>=(I128)aa*(qhi[i]-qlo[i]))continue;
    I128 gap=(upper+aa-1)/aa;
    if(a>0){I128 bound=qhi[i]-gap;if(bound>qlo[i]){qlo[i]=bound;changed=true;}}
    else{I128 bound=qlo[i]+gap;if(bound<qhi[i]){qhi[i]=bound;changed=true;}}
   }
  }
  if(!changed)break;
 }
 return -1;
}
void write_node(ostream&out,const Node&n){out<<n.id<<' '<<n.depth;for(int i=0;i<12;i++)out<<' '<<n.lo[i]<<' '<<n.hi[i];out<<'\n';}
int main(int argc,char**argv){
 if(argc<5)throw runtime_error("args: directory budget propagation_passes prefix [widest|cyclic] [initial.tsv|-]");
 string folder=argv[1],prefix=argv[4],policy=argc>5?argv[5]:"widest",initial=argc>6?argv[6]:"-",queue_policy=argc>7?argv[7]:"bfs";
 if(queue_policy!="bfs"&&queue_policy!="dfs")throw runtime_error("queue policy");bool dfs=queue_policy=="dfs";
 if(policy!="widest"&&policy!="cyclic")throw runtime_error("branch policy");int budget=stoi(argv[2]),passes=stoi(argv[3]);
 if(budget<0||passes<0)throw runtime_error("negative budget");ifstream in(folder+"/interval_generators.tsv");int nh;in>>nh;if(!in||nh<1)throw runtime_error("generators");H.resize(nh);for(auto&h:H)for(int&c:h)in>>c;if(!in)throw runtime_error("generator rows");
 ifstream ci(folder+"/all_centers.tsv");int nc;ci>>nc;if(nc!=45)throw runtime_error("local certificate");centers.resize(nc);for(auto&c:centers){ci>>c.radius_denominator;for(auto&v:c.entries){ci>>v.sign>>v.numerator>>v.denominator;if(v.numerator<0||v.denominator<=0||v.numerator>v.denominator)throw runtime_error("radical center");}}if(!ci)throw runtime_error("center rows");
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)triples.push_back({i,j,k});
 deque<Node> todo;uint64_t next_id=0;
 if(initial=="-"){Node root;for(int i=0;i<12;i++){root.lo[i]=-S;root.hi[i]=S;}for(int i:{0,1,2,3,6,9})root.lo[i]=0;root.id=next_id++;todo.push_back(root);}
 else{ifstream f(initial);int scale,count;f>>scale>>count;if(scale!=S||count<1)throw runtime_error("initial header");for(int j=0;j<count;j++){Node n;f>>n.depth;for(int i=0;i<12;i++){f>>n.lo[i]>>n.hi[i];if(n.lo[i]<-S||n.hi[i]>S||n.lo[i]>n.hi[i])throw runtime_error("initial box");}n.id=next_id++;todo.push_back(n);}if(!f)throw runtime_error("initial rows");}
 size_t initial_count=todo.size();ofstream init(folder+"/"+prefix+"_initial.tsv");init<<S<<' '<<initial_count<<'\n';for(auto&n:todo)write_node(init,n);init.close();
 vector<Node> terminal;vector<int> hist(nh,0);array<int,3> grampruned{};int visited=0,pruned=0,orderpruned=0,maxvolpruned=0,localpruned=0,split=0,maxdepth=0;auto start=chrono::steady_clock::now();
 ofstream ledger(folder+"/"+prefix+"_ledger.tsv");ledger<<S<<' '<<initial_count<<'\n';
 while(!todo.empty()&&visited<budget){
  Node n=dfs?todo.back():todo.front();if(dfs)todo.pop_back();else todo.pop_front();visited++;maxdepth=max(maxdepth,n.depth);bool valid=tighten(n);int r=-1,axis=-1,mid=0;char action;
  if(!valid){action='O';orderpruned++;}
  else{
   r=local_reject(n);if(r==-1)r=gram_reject(n);if(r==-1)r=reject(n,passes);
   if(r!=-1){action='P';pruned++;if(r==-2)maxvolpruned++;else if(r<=-2000)grampruned[-2000-r]++;else if(r<=-1000)localpruned++;else hist[r]++;}
   else{
    axis=policy=="cyclic"?n.depth%12:0;for(int t=1;t<12;t++){int i=policy=="cyclic"?(n.depth+t)%12:t;if(n.hi[i]-n.lo[i]>n.hi[axis]-n.lo[axis])axis=i;}
    if(n.hi[axis]-n.lo[axis]<=1){action='T';terminal.push_back(n);}
    else{action='S';mid=(n.hi[axis]+n.lo[axis])/2;if(mid==n.lo[axis])mid++;Node a=n,b=n;a.hi[axis]=mid;b.lo[axis]=mid;a.depth=b.depth=n.depth+1;a.id=next_id++;b.id=next_id++;if(dfs){todo.push_back(b);todo.push_back(a);}else{todo.push_back(a);todo.push_back(b);}split++;}
   }
  }
  ledger<<action<<' '<<r<<' '<<axis<<' '<<mid<<' ';write_node(ledger,n);
  if(visited%100000==0)cout<<"PROGRESS "<<visited<<" PRUNED "<<pruned<<" LOCAL "<<localpruned<<" QUEUE "<<todo.size()<<" SECONDS "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
 }
 ofstream boxes(folder+"/"+prefix+"_frontier.tsv");boxes<<S<<' '<<todo.size()+terminal.size()<<'\n';for(auto&n:todo)write_node(boxes,n);for(auto&n:terminal)write_node(boxes,n);
 double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();ofstream report(folder+"/"+prefix+"_report.json");
 report<<"{\n\"queue_policy\":\""<<queue_policy<<"\",\n\"scope\":\"Exact integer interval diagnostic for strict empty-family counterexamples; four endpoint neighborhoods and pivot Gram tests exclude whole boxes; unresolved frontier is retained\",\n\"domain\":\""<<(initial=="-"?"full canonical max-volume chamber":"canonical-chamber intersection of custom initial boxes")<<"\",\n\"propagation_passes\":"<<passes<<",\n\"branch_policy\":\""<<policy<<"\",\n\"smallest_local_radius\":\"1/256\",\n\"local_centers\":"<<nc<<",\n\"local_pruned\":"<<localpruned<<",\n\"gram_prunes\":["<<grampruned[0]<<','<<grampruned[1]<<','<<grampruned[2]<<"],\n\"grid_denominator\":"<<S<<",\n\"initial_boxes\":"<<initial_count<<",\n\"visited\":"<<visited<<",\n\"splits\":"<<split<<",\n\"all_pruned\":"<<pruned<<",\n\"symmetry_order_pruned\":"<<orderpruned<<",\n\"maxvolume_pruned\":"<<maxvolpruned<<",\n\"unresolved\":"<<todo.size()+terminal.size()<<",\n\"grid_terminal\":"<<terminal.size()<<",\n\"max_depth\":"<<maxdepth<<",\n\"seconds\":"<<sec<<",\n\"constraint_prunes\":[";for(int i=0;i<nh;i++){if(i)report<<',';report<<hist[i];}report<<"]\n}\n";
 cout<<"VISITED "<<visited<<" PRUNED "<<pruned<<" LOCAL "<<localpruned<<" ORDER "<<orderpruned<<" UNRESOLVED "<<todo.size()+terminal.size()<<" DEPTH "<<maxdepth<<" SECONDS "<<sec<<'\n';
}
