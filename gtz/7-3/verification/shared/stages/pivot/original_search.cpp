// Exact finite search for singleton overlap-one strict counterexamples.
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
const int directions[8][2]={{1,0},{0,1},{1,1},{1,-1},{1,2},{1,-2},{2,1},{2,-1}};
int schur_reject(const Node&n){
 const int64_t SS=(int64_t)S*S;Iv k{6*SS,6*SS};
 for(int r=0;r<4;r++)k=add(k,scale_small(square_small({n.lo[3*r],n.hi[3*r]}),r<2?6:-1));
 if(k.lo<4*SS)throw runtime_error("marked Schur positive pivot bound");
 for(int index=0;index<8;index++){
  int u=directions[index][0],v=directions[index][1];Iv t{-(u*u+v*v)*SS,-(u*u+v*v)*SS},cross{0,0};
  for(int r=0;r<4;r++){
   Iv dot=add(scale_small({n.lo[3*r+1],n.hi[3*r+1]},u),scale_small({n.lo[3*r+2],n.hi[3*r+2]},v));
   int weight=r<2?6:-1;t=add(t,scale_small(square_small(dot),weight));
   cross=add(cross,scale_small(mul({n.lo[3*r],n.hi[3*r]},dot),weight));
  }
  if(t.lo<=0)continue;
  I128 square_upper=max((I128)cross.lo*cross.lo,(I128)cross.hi*cross.hi);
  if(square_upper-(I128)k.lo*t.lo<0)return -3000-index;
 }
 return -1;
}
bool tighten(Node&n){
 for(int pass=0;pass<3;pass++){
  for(auto ab:vector<pair<int,int>>{{0,3},{6,9},{1,2}}){int a=ab.first,b=ab.second;n.lo[a]=max(n.lo[a],n.lo[b]);n.hi[b]=min(n.hi[b],n.hi[a]);}
  for(int i=0;i<12;i++)if(n.lo[i]>n.hi[i])return false;
 }
 return true;
}
int floor_root(int64_t x){
 int lo=0,hi=S+1;while(lo+1<hi){int m=lo+(hi-lo)/2;if((int64_t)m*m<=x)lo=m;else hi=m;}return lo;
}
int trace_contract(Node&n){
 int64_t upper[12],total=0,threshold=(int64_t)6*S*S;
 for(int i=0;i<12;i++){upper[i]=max((int64_t)n.lo[i]*n.lo[i],(int64_t)n.hi[i]*n.hi[i]);total+=upper[i];}
 if(total<=threshold)return 0; // The subsequent Gram test excludes it.
 int changes=0;
 for(int i=0;i<12;i++){
  int64_t need=threshold-total+upper[i];if(need<=0)continue;
  if(need>upper[i])throw runtime_error("trace lower bound range");int low=floor_root(need);
  if(n.lo[i]>=0&&low>n.lo[i]){n.lo[i]=low;changes++;}
  else if(n.hi[i]<=0&&-low<n.hi[i]){n.hi[i]=-low;changes++;}
 }
 return changes;
}
struct QStep{int row,index;bool lower;I128 value;};
using QVec=array<I128,35>;
array<int,12> exchange_indices;
vector<array<int,5>> minor_cells;
int reject(const Node&n,int passes,QVec*output_lo=nullptr,QVec*output_hi=nullptr,vector<QStep>*steps=nullptr){
 Iv Y[7][3];for(int r=0;r<7;r++)for(int c=0;c<3;c++){
  if(r>=2&&r<5)Y[r][c]={r-2==c?S:0,r-2==c?S:0};else{int v=3*(r<2?r:r-3)+c;Y[r][c]={n.lo[v],n.hi[v]};}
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
    if(a>0){I128 bound=qhi[i]-gap;if(bound>qlo[i]){qlo[i]=bound;changed=true;if(steps)steps->push_back({h,i,true,bound});}}
    else{I128 bound=qlo[i]+gap;if(bound<qhi[i]){qhi[i]=bound;changed=true;if(steps)steps->push_back({h,i,false,bound});}}
   }
  }
  if(!changed)break;
 }
 if(output_lo)copy(qlo,qlo+35,output_lo->begin());if(output_hi)copy(qhi,qhi+35,output_hi->begin());
 return -1;
}
void write_node(ostream&out,const Node&n){out<<n.id<<' '<<n.depth;for(int i=0;i<12;i++)out<<' '<<n.lo[i]<<' '<<n.hi[i];out<<'\n';}
// Exact feedback from Q=S^2*(a*d-b*c)^2. Coordinates are continuous,
// while stored box endpoints are integers; all divisions round outward.
int64_t minor_floor_root(I128 value){
 const int64_t ss=(int64_t)S*S;
 if(value==0)return 0;if(value==(I128)ss*ss)return ss;
 int64_t low=0,high=ss+1;
 while(low+1<high){int64_t mid=low+(high-low)/2;if((I128)mid*mid<=value)low=mid;else high=mid;}
 return low;
}
int64_t floor_divide(int64_t numerator,int64_t denominator){
 if(denominator<0){denominator=-denominator;numerator=-numerator;}
 int64_t quotient=numerator/denominator,remainder=numerator%denominator;
 return quotient-(remainder<0);
}
int64_t ceil_divide(int64_t numerator,int64_t denominator){
 if(denominator<0){denominator=-denominator;numerator=-numerator;}
 int64_t quotient=numerator/denominator,remainder=numerator%denominator;
 return quotient+(remainder>0);
}
int minor_contract(Node&n,const array<int,5>&cells,I128 qlow,I128 qhigh){
 const int64_t ss=(int64_t)S*S;
 int64_t lower=minor_floor_root(qlow/ss),upper=minor_floor_root(qhigh/ss);
 if((I128)upper*upper*ss<qhigh)upper++;
 int changes=0;
 for(int position:{0,3,1,2}){
  Iv coordinate[4];for(int i=0;i<4;i++)coordinate[i]={n.lo[cells[i]],n.hi[cells[i]]};
  Iv ad=mul(coordinate[0],coordinate[3]),bc=mul(coordinate[1],coordinate[2]);
  Iv raw{ad.lo-bc.hi,ad.hi-bc.lo};
  Iv allowed=raw.lo>=0?Iv{lower,upper}:raw.hi<=0?Iv{-upper,-lower}:Iv{-upper,upper};
  Iv delta{max(raw.lo,allowed.lo),min(raw.hi,allowed.hi)};
  int cell=cells[position];
  if(delta.lo>delta.hi){n.lo[cell]=1;n.hi[cell]=0;return changes+1;}
  Iv target=(position==0||position==3)?Iv{bc.lo+delta.lo,bc.hi+delta.hi}:Iv{ad.lo-delta.hi,ad.hi-delta.lo};
  Iv denominator=coordinate[3-position];
  if(denominator.lo<=0&&denominator.hi>=0)continue;
  // Quotients may reach +/-2*S^2. Intersect before casting to int32.
  int64_t quotient_low=3*ss,quotient_high=-3*ss;
  for(int64_t a:{target.lo,target.hi})for(int64_t b:{denominator.lo,denominator.hi}){
   quotient_low=min(quotient_low,floor_divide(a,b));quotient_high=max(quotient_high,ceil_divide(a,b));
  }
  int64_t new_low=max((int64_t)n.lo[cell],quotient_low),new_high=min((int64_t)n.hi[cell],quotient_high);
  if(new_low>new_high){n.lo[cell]=1;n.hi[cell]=0;return changes+1;}
  if(new_low!=n.lo[cell]||new_high!=n.hi[cell]){changes++;n.lo[cell]=(int)new_low;n.hi[cell]=(int)new_high;}
 }
 return changes;
}

int q_feedback(Node&n,const QVec&ql,const QVec&qh){
 const I128 unit=(I128)S*S*S*S;int changes=0;
 for(int i=0;i<12;i++){
  int j=exchange_indices[i];int lower=floor_root((int64_t)(ql[j]/unit)),upper=floor_root((int64_t)(qh[j]/unit));
  if((I128)upper*upper*unit<qh[j])upper++;
  int lo=max(n.lo[i],-upper),hi=min(n.hi[i],upper);
  if(lo>=0)lo=max(lo,lower);else if(hi<=0)hi=min(hi,-lower);
  if(lo!=n.lo[i]||hi!=n.hi[i]){changes++;n.lo[i]=lo;n.hi[i]=hi;}
 }
 for(const auto&cells:minor_cells){
  changes+=minor_contract(n,cells,ql[cells[4]],qh[cells[4]]);
  bool empty=false;for(int i=0;i<12;i++)if(n.lo[i]>n.hi[i])empty=true;
  if(empty)break;
 }
 return changes;
}
void write_int128(ostream&out,I128 v){
 if(v==0){out<<'0';return;}if(v<0){out<<'-';v=-v;}string s;while(v){s.push_back('0'+v%10);v/=10;}reverse(s.begin(),s.end());out<<s;
}
void write_steps(ostream&out,const Node&n,int phase,const vector<QStep>&steps){
 out<<n.id<<' '<<phase<<' '<<steps.size();for(const auto&s:steps){out<<' '<<s.row<<' '<<s.index<<' '<<int(s.lower)<<' ';write_int128(out,s.value);}out<<'\n';
}
int main(int argc,char**argv){
 if(argc<5)throw runtime_error("args: directory budget propagation_passes prefix [widest|cyclic] [initial.tsv|-]");
 string folder=argv[1],prefix=argv[4],policy=argc>5?argv[5]:"widest",initial=argc>6?argv[6]:"-",queue_policy=argc>7?argv[7]:"bfs";
 if(queue_policy!="bfs"&&queue_policy!="dfs")throw runtime_error("queue policy");bool dfs=queue_policy=="dfs";
 if(policy!="widest"&&policy!="cyclic")throw runtime_error("branch policy");int budget=stoi(argv[2]),passes=stoi(argv[3]);
 if(budget<0||passes<0)throw runtime_error("negative budget");ifstream in(folder+"/interval_generators.tsv");int nh;in>>nh;if(!in||nh<1)throw runtime_error("generators");H.resize(nh);for(auto&h:H)for(int&c:h)in>>c;if(!in)throw runtime_error("generator rows");
 int nc=0;
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)triples.push_back({i,j,k});
 const int pv[3]={2,3,4},xr[4]={0,1,5,6};
 for(int r=0;r<4;r++)for(int c=0;c<3;c++){array<int,3> I={xr[r],pv[(c+1)%3],pv[(c+2)%3]};sort(I.begin(),I.end());auto it=find(triples.begin(),triples.end(),I);if(it==triples.end())throw runtime_error("exchange index");exchange_indices[3*r+c]=it-triples.begin();}

 for(int r=0;r<4;r++)for(int s=r+1;s<4;s++)for(int c=0;c<3;c++)for(int d=c+1;d<3;d++){
  array<int,3>I={xr[r],xr[s],pv[3-c-d]};sort(I.begin(),I.end());auto it=find(triples.begin(),triples.end(),I);if(it==triples.end())throw runtime_error("two-minor index");
  minor_cells.push_back({3*r+c,3*r+d,3*s+c,3*s+d,(int)(it-triples.begin())});
 }
 if(minor_cells.size()!=18)throw runtime_error("two-minor count");
 deque<Node> todo;uint64_t next_id=0;
 if(initial=="-"){Node root;for(int i=0;i<12;i++){root.lo[i]=-S;root.hi[i]=S;}for(int i:{0,1,2,3,6,9})root.lo[i]=0;root.id=next_id++;todo.push_back(root);}
 else{ifstream f(initial);int scale,count;f>>scale>>count;if(scale!=S||count<1)throw runtime_error("initial header");for(int j=0;j<count;j++){Node n;f>>n.depth;for(int i=0;i<12;i++){f>>n.lo[i]>>n.hi[i];if(n.lo[i]<-S||n.hi[i]>S||n.lo[i]>n.hi[i])throw runtime_error("initial box");}n.id=next_id++;todo.push_back(n);}if(!f)throw runtime_error("initial rows");}
 size_t initial_count=todo.size();ofstream init(folder+"/"+prefix+"_initial.tsv");init<<S<<' '<<initial_count<<'\n';for(auto&n:todo)write_node(init,n);init.close();
 vector<Node> terminal;vector<int> hist(nh,0);array<int,5> grampruned{};array<int,8> schurpruned{};int qback_nodes=0,qback_phases=0,qback_coordinates=0;uint64_t qback_updates=0;const int MAX_FEEDBACK=2;int trace_nodes=0,trace_coordinates=0;int visited=0,pruned=0,orderpruned=0,maxvolpruned=0,localpruned=0,split=0,maxdepth=0;auto start=chrono::steady_clock::now();
 ofstream ledger(folder+"/"+prefix+"_ledger.tsv");ledger<<S<<' '<<initial_count<<'\n';
 ofstream witnesses(folder+"/"+prefix+"_q_witness.tsv");witnesses<<S<<' '<<MAX_FEEDBACK<<'\n';
 while(!todo.empty()&&visited<budget&&chrono::duration<double>(chrono::steady_clock::now()-start).count()<150){
  Node n=dfs?todo.back():todo.front();if(dfs)todo.pop_back();else todo.pop_front();visited++;maxdepth=max(maxdepth,n.depth);bool valid=tighten(n);if(valid){int changed=trace_contract(n);if(changed){trace_nodes++;trace_coordinates+=changed;}if(!tighten(n))throw runtime_error("unexpected trace-order contradiction");}int r=-1,axis=-1,mid=0;char action;
  if(!valid){action='O';orderpruned++;}
  else{
   int phase=0;
   for(;;){
    r=gram_reject(n);if(r==-1)r=pivot_radius_reject(n);if(r==-1)r=schur_reject(n);
    if(r==-1){
     QVec ql{},qh{};vector<QStep> steps;r=reject(n,passes,&ql,&qh,&steps);
     if(r==-1&&phase<MAX_FEEDBACK){
      int changed=q_feedback(n,ql,qh);
      if(changed){
       /* A zero-step phase may use maxvolume-only two-minor bounds. */write_steps(witnesses,n,phase,steps);phase++;qback_phases++;qback_coordinates+=changed;qback_updates+=steps.size();
       valid=tighten(n);if(!valid)break;continue;
      }
     }
    }
    break;
   }
   if(phase)qback_nodes++;
   if(!valid){action='O';orderpruned++;}
   else if(r!=-1){action='P';pruned++;if(r==-2)maxvolpruned++;else if(r<=-3000)schurpruned[-3000-r]++;else if(r<=-2000)grampruned[-2000-r]++;else if(r<=-1000)localpruned++;else hist[r]++;}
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
 report<<"{\n\"q_feedback_nodes\":"<<qback_nodes<<",\n\"q_feedback_phases\":"<<qback_phases<<",\n\"q_feedback_coordinate_updates\":"<<qback_coordinates<<",\n\"q_feedback_witness_updates\":"<<qback_updates<<",\n\"q_feedback_limit\":"<<MAX_FEEDBACK<<",\n\"trace_contracted_nodes\":"<<trace_nodes<<",\n\"trace_coordinate_updates\":"<<trace_coordinates<<",\n\"schur_prunes\":[";for(int i=0;i<8;i++){if(i)report<<',';report<<schurpruned[i];}report<<"],\n\"queue_policy\":\""<<queue_policy<<"\",\n\"scope\":\"Exact integer interval diagnostic for singleton overlap-one strict counterexamples; witnessed single-exchange and two-minor feedback, pivot trace contractions and matrix tests preserve coverage; unresolved frontier is retained\",\n\"domain\":\""<<(initial=="-"?"full singleton overlap-one max-volume chamber":"canonical-chamber intersection of custom initial boxes")<<"\",\n\"propagation_passes\":"<<passes<<",\n\"branch_policy\":\""<<policy<<"\",\n\"smallest_local_radius\":\"none\",\n\"local_centers\":"<<nc<<",\n\"local_pruned\":"<<localpruned<<",\n\"gram_prunes\":["<<grampruned[0]<<','<<grampruned[1]<<','<<grampruned[2]<<','<<grampruned[3]<<','<<grampruned[4]<<"],\n\"grid_denominator\":"<<S<<",\n\"initial_boxes\":"<<initial_count<<",\n\"visited\":"<<visited<<",\n\"splits\":"<<split<<",\n\"all_pruned\":"<<pruned<<",\n\"symmetry_order_pruned\":"<<orderpruned<<",\n\"maxvolume_pruned\":"<<maxvolpruned<<",\n\"unresolved\":"<<todo.size()+terminal.size()<<",\n\"grid_terminal\":"<<terminal.size()<<",\n\"max_depth\":"<<maxdepth<<",\n\"seconds\":"<<sec<<",\n\"constraint_prunes\":[";for(int i=0;i<nh;i++){if(i)report<<',';report<<hist[i];}report<<"]\n}\n";
 cout<<"VISITED "<<visited<<" PRUNED "<<pruned<<" LOCAL "<<localpruned<<" ORDER "<<orderpruned<<" UNRESOLVED "<<todo.size()+terminal.size()<<" DEPTH "<<maxdepth<<" SECONDS "<<sec<<'\n';
}
