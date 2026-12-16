// Marked K=6A^T A-I-d^T d has at most one positive direction.
// Strict bad-pivot norm plus a00=max|A| proves k=K00>0 at feasible points.
// A coarse enclosing box need not have k.lo>=0: use full I128 products.
const int directions[8][2]={{1,0},{0,1},{1,1},{1,-1},{1,2},{1,-2},{2,1},{2,-1}};
int marked_reject(const Node&n){
 const int64_t SS=(int64_t)S*S;Iv k{-SS,-SS};
 for(int r=0;r<4;r++)k=add(k,scale_small(square_small({n.lo[3*r],n.hi[3*r]}),r<3?6:-1));
 for(int index=0;index<8;index++){
  int u=directions[index][0],v=directions[index][1];
  Iv t{-(u*u+v*v)*SS,-(u*u+v*v)*SS},cross{0,0};
  for(int r=0;r<4;r++){
   Iv dot=add(scale_small({n.lo[3*r+1],n.hi[3*r+1]},u),scale_small({n.lo[3*r+2],n.hi[3*r+2]},v));
   int weight=r<3?6:-1;t=add(t,scale_small(square_small(dot),weight));
   cross=add(cross,scale_small(mul({n.lo[3*r],n.hi[3*r]},dot),weight));
  }
  I128 products[4]={(I128)k.lo*t.lo,(I128)k.lo*t.hi,(I128)k.hi*t.lo,(I128)k.hi*t.hi};
  I128 upper=max((I128)cross.lo*cross.lo,(I128)cross.hi*cross.hi)-*min_element(products,products+4);
  if(upper<0)return -3000-index;
 }
 // The remaining coordinate pair also cannot be positive definite.
 Iv a{-SS,-SS},b{-SS,-SS},c{0,0};
 for(int r=0;r<4;r++){
  int w=r<3?6:-1;Iv x{n.lo[3*r+1],n.hi[3*r+1]},y{n.lo[3*r+2],n.hi[3*r+2]};
  a=add(a,scale_small(square_small(x),w));b=add(b,scale_small(square_small(y),w));c=add(c,scale_small(mul(x,y),w));
 }
 if(a.lo>0&&b.lo>0&&(I128)a.lo*b.lo>max((I128)c.lo*c.lo,(I128)c.hi*c.hi))return -3008;
 return -1;
}
