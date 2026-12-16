// Exact finite search for singleton overlap-zero strict counterexamples.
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
vector<array<int,3>> triples;vector<array<int,35>> H;
I128 QMAX=(I128)S*S*S*S*S*S;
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
 // A PSD comparison matrix implies 6I-X^T X is PSD for the whole box.
 // Its off-diagonal entries are minus the largest absolute Gram bounds.
 I128 d[3],a[3][3]{};
 for(int i=0;i<3;i++){
  d[i]=threshold;
  for(int r=0;r<4;r++){int v=3*r+i;d[i]-=max((int64_t)n.lo[v]*n.lo[v],(int64_t)n.hi[v]*n.hi[v]);}
  if(d[i]<0)return -1;
  for(int j=i+1;j<3;j++){
   Iv dot{0,0};for(int r=0;r<4;r++){int u=3*r+i,v=3*r+j;dot=add(dot,mul({n.lo[u],n.hi[u]},{n.lo[v],n.hi[v]}));}
   a[i][j]=a[j][i]=max(abs(dot.lo),abs(dot.hi));
  }
 }
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(d[i]*d[j]<a[i][j]*a[i][j])return -1;
 I128 det=d[0]*d[1]*d[2]-d[0]*a[1][2]*a[1][2]-d[1]*a[0][2]*a[0][2]-d[2]*a[0][1]*a[0][1]-2*a[0][1]*a[0][2]*a[1][2];
 if(det>=0)return -2003;
 return -1;
}
Iv square_small(Iv a){int64_t x=a.lo*a.lo,y=a.hi*a.hi;return {(a.lo<=0&&a.hi>=0)?0:min(x,y),max(x,y)};}
Iv scale_small(Iv a,int c){return c>=0?Iv{c*a.lo,c*a.hi}:Iv{c*a.hi,c*a.lo};}
#include "pivot_radius.inc"
#include "marked_schur.inc"
bool tighten(Node&n){
 for(int pass=0;pass<3;pass++){
  for(int i=1;i<9;i++){
   int minimum=n.lo[i]<=0&&n.hi[i]>=0?0:min(abs(n.lo[i]),abs(n.hi[i]));
   n.lo[0]=max(n.lo[0],minimum);n.lo[i]=max(n.lo[i],-n.hi[0]);n.hi[i]=min(n.hi[i],n.hi[0]);
  }
  for(auto ab:vector<pair<int,int>>{{1,2},{3,6}}){int a=ab.first,b=ab.second;n.lo[a]=max(n.lo[a],n.lo[b]);n.hi[b]=min(n.hi[b],n.hi[a]);}
  for(int i=0;i<12;i++)if(n.lo[i]>n.hi[i])return false;
 }
 return true;
}
int floor_root(int64_t x){int lo=0,hi=S+1;while(lo+1<hi){int m=lo+(hi-lo)/2;if((int64_t)m*m<=x)lo=m;else hi=m;}return lo;}
int trace_contract(Node&n){
 int64_t upper[12],total=0;for(int i=0;i<12;i++){upper[i]=max((int64_t)n.lo[i]*n.lo[i],(int64_t)n.hi[i]*n.hi[i]);total+=upper[i];}
 if(total<=(int64_t)6*S*S)return 0;int changes=0;
 for(int i=0;i<12;i++){
  int64_t need=(int64_t)6*S*S-total+upper[i];if(need<=0)continue;
  int low=floor_root(need);
  if(n.lo[i]>=0&&low>n.lo[i]){n.lo[i]=low;changes++;}
  else if(n.hi[i]<=0&&-low<n.hi[i]){n.hi[i]=-low;changes++;}
 }
 return changes;
}
struct Minor{vector<int> rows,cols;};vector<Minor> minors;
vector<vector<pair<int,int>>> sparse_H;
void qbounds(const Node&n,array<I128,35>&ql,array<I128,35>&qh){
 for(int i=0;i<35;i++){
  auto&m=minors[i];int k=m.rows.size();Iv det{(int64_t)S*S*S,(int64_t)S*S*S};
  if(k==1){int j=3*m.rows[0]+m.cols[0];det={(int64_t)n.lo[j]*S*S,(int64_t)n.hi[j]*S*S};}
  else if(k==2){
   Iv z[2][2];for(int r=0;r<2;r++)for(int c=0;c<2;c++){int j=3*m.rows[r]+m.cols[c];z[r][c]={n.lo[j],n.hi[j]};}
   det=add(mul(z[0][0],z[1][1]),neg(mul(z[0][1],z[1][0])));det.lo*=S;det.hi*=S;
  }else if(k==3){
   det={0,0};for(auto&p:perms){Iv term{1,1};for(int r=0;r<3;r++){int j=3*m.rows[r]+p[r];term=mul(term,{n.lo[j],n.hi[j]});}det=add(det,p[3]>0?term:neg(term));}
  }
  I128 a=(I128)det.lo*det.lo,b=(I128)det.hi*det.hi;
  ql[i]=det.lo<=0&&det.hi>=0?0:min(a,b);qh[i]=min(max(a,b),QMAX);
 }
}
int reject(const Node&n,int passes){
 if(passes!=0)throw runtime_error("This stage uses direct scalar tests only");
 array<I128,35>ql{},qh{};qbounds(n,ql,qh);for(auto a:ql)if(a>QMAX)return -2;
 for(int h=0;h<(int)H.size();h++){
  I128 upper=0;for(auto t:sparse_H[h])upper+=(I128)t.second*(t.second>0?qh[t.first]:ql[t.first]);
  if(upper<0)return h;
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
 int nc=0;
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)triples.push_back({i,j,k});
 for(auto I:triples){
  Minor m;for(int r:I)if(r<3||r==6)m.rows.push_back(r==6?3:r);
  for(int c=0;c<3;c++)if(find(I.begin(),I.end(),3+c)==I.end())m.cols.push_back(c);
  if(m.rows.size()!=m.cols.size())throw runtime_error("minor indexing");minors.push_back(m);
 }
 for(auto&h:H){vector<pair<int,int>>v;for(int i=0;i<35;i++)if(h[i])v.push_back({i,h[i]});sparse_H.push_back(v);}
 deque<Node> todo;uint64_t next_id=0;
 if(initial=="-"){Node root;for(int i=0;i<12;i++){root.lo[i]=-S;root.hi[i]=S;}for(int i:{0,1,2,3,6,9})root.lo[i]=0;root.lo[0]=37837;root.id=next_id++;todo.push_back(root);}
 else{ifstream f(initial);int scale,count;f>>scale>>count;if(scale!=S||count<1)throw runtime_error("initial header");for(int j=0;j<count;j++){Node n;f>>n.depth;for(int i=0;i<12;i++){f>>n.lo[i]>>n.hi[i];if(n.lo[i]<-S||n.hi[i]>S||n.lo[i]>n.hi[i])throw runtime_error("initial box");}n.id=next_id++;todo.push_back(n);}if(!f)throw runtime_error("initial rows");}
 size_t initial_count=todo.size();ofstream init(folder+"/"+prefix+"_initial.tsv");init<<S<<' '<<initial_count<<'\n';for(auto&n:todo)write_node(init,n);init.close();
 vector<Node> terminal;vector<int> hist(nh,0);array<int,5> grampruned{};array<int,9> markedpruned{};int trace_nodes=0,trace_coordinates=0;int visited=0,pruned=0,orderpruned=0,maxvolpruned=0,localpruned=0,split=0,maxdepth=0;auto start=chrono::steady_clock::now();
 ofstream ledger(folder+"/"+prefix+"_ledger.tsv");ledger<<S<<' '<<initial_count<<'\n';
 while(!todo.empty()&&visited<budget&&chrono::duration<double>(chrono::steady_clock::now()-start).count()<600){
  Node n=dfs?todo.back():todo.front();if(dfs)todo.pop_back();else todo.pop_front();visited++;maxdepth=max(maxdepth,n.depth);bool valid=tighten(n);if(valid){int changes=trace_contract(n);if(changes){trace_nodes++;trace_coordinates+=changes;}valid=tighten(n);}int r=-1,axis=-1,mid=0;char action;
  if(!valid){action='O';orderpruned++;}
  else{
   r=gram_reject(n);if(r==-1)r=pivot_radius_reject(n);if(r==-1)r=marked_reject(n);if(r==-1)r=reject(n,passes);
   if(r!=-1){action='P';pruned++;if(r==-2)maxvolpruned++;else if(r<=-3000)markedpruned[-3000-r]++;else if(r<=-2000)grampruned[-2000-r]++;else if(r<=-1000)localpruned++;else hist[r]++;}
   else{
    axis=policy=="cyclic"?n.depth%12:0;for(int t=1;t<12;t++){int i=policy=="cyclic"?(n.depth+t)%12:t;if(n.hi[i]-n.lo[i]>n.hi[axis]-n.lo[axis])axis=i;}
    if(n.hi[axis]-n.lo[axis]<=1){action='T';terminal.push_back(n);}
    else{action='S';mid=(n.hi[axis]+n.lo[axis])/2;if(mid==n.lo[axis])mid++;Node a=n,b=n;a.hi[axis]=mid;b.lo[axis]=mid;a.depth=b.depth=n.depth+1;a.id=next_id++;b.id=next_id++;if(dfs){todo.push_back(b);todo.push_back(a);}else{todo.push_back(a);todo.push_back(b);}split++;}
   }
  }
  ledger<<action<<' '<<r<<' '<<axis<<' '<<mid<<' ';write_node(ledger,n);
  if(visited%100000==0)cout<<"PROGRESS "<<visited<<" PRUNED "<<pruned<<" LOCAL "<<localpruned<<" QUEUE "<<todo.size()<<" SECONDS "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
 }
 ofstream boxes(folder+"/"+prefix+"_frontier.tsv",ios::binary);boxes<<S<<' '<<todo.size()+terminal.size()<<'\n';for(auto&n:todo)write_node(boxes,n);for(auto&n:terminal)write_node(boxes,n);
 double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();ofstream report(folder+"/"+prefix+"_report.json");
 report<<"{\n\"trace_contracted_nodes\":"<<trace_nodes<<",\n\"trace_coordinate_updates\":"<<trace_coordinates<<",\n\"marked_schur_prunes\":[";for(int i=0;i<9;i++){if(i)report<<',';report<<markedpruned[i];}report<<"],\n\"queue_policy\":\""<<queue_policy<<"\",\n\"scope\":\"Exact integer interval diagnostic for singleton overlap-zero strict counterexamples; pivot Gram tests exclude whole boxes; unresolved frontier is retained\",\n\"domain\":\""<<(initial=="-"?"full singleton overlap-zero max-volume chamber":"canonical-chamber intersection of custom initial boxes")<<"\",\n\"propagation_passes\":"<<passes<<",\n\"branch_policy\":\""<<policy<<"\",\n\"smallest_local_radius\":\"none\",\n\"local_centers\":"<<nc<<",\n\"local_pruned\":"<<localpruned<<",\n\"gram_prunes\":["<<grampruned[0]<<','<<grampruned[1]<<','<<grampruned[2]<<','<<grampruned[3]<<','<<grampruned[4]<<"],\n\"grid_denominator\":"<<S<<",\n\"initial_boxes\":"<<initial_count<<",\n\"visited\":"<<visited<<",\n\"splits\":"<<split<<",\n\"all_pruned\":"<<pruned<<",\n\"symmetry_order_pruned\":"<<orderpruned<<",\n\"maxvolume_pruned\":"<<maxvolpruned<<",\n\"unresolved\":"<<todo.size()+terminal.size()<<",\n\"grid_terminal\":"<<terminal.size()<<",\n\"max_depth\":"<<maxdepth<<",\n\"seconds\":"<<sec<<",\n\"constraint_prunes\":[";for(int i=0;i<nh;i++){if(i)report<<',';report<<hist[i];}report<<"]\n}\n";
 cout<<"VISITED "<<visited<<" PRUNED "<<pruned<<" LOCAL "<<localpruned<<" ORDER "<<orderpruned<<" UNRESOLVED "<<todo.size()+terminal.size()<<" DEPTH "<<maxdepth<<" SECONDS "<<sec<<'\n';
}
