// Uniform midpoint-minus-radius lower bound for K=6I-X^T X.
// Entries below enclose S^2*K; B/2 is a Loewner lower bound.
int pivot_radius_reject(const Node&n){
 const int64_t ss=(int64_t)S*S;
 Iv K[3][3];I128 B[3][3]{};
 for(int i=0;i<3;i++)for(int j=i;j<3;j++){
  Iv value{i==j?6*ss:0,i==j?6*ss:0};
  for(int r=0;r<4;r++){
   Iv a{n.lo[3*r+i],n.hi[3*r+i]},b{n.lo[3*r+j],n.hi[3*r+j]};
   value=add(value,neg(i==j?square_small(a):mul(a,b)));
  }
  K[i][j]=K[j][i]=value;
 }
 for(int i=0;i<3;i++){
  B[i][i]=(I128)2*K[i][i].lo;
  for(int j=0;j<3;j++)if(j!=i){
   B[i][i]-=K[i][j].hi-K[i][j].lo;
   B[i][j]=(I128)K[i][j].lo+K[i][j].hi;
  }
  if(B[i][i]<0)return -1;
 }
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)
  if(B[i][i]*B[j][j]-B[i][j]*B[i][j]<0)return -1;
 I128 determinant=B[0][0]*B[1][1]*B[2][2]+2*B[0][1]*B[0][2]*B[1][2]
  -B[0][0]*B[1][2]*B[1][2]-B[1][1]*B[0][2]*B[0][2]-B[2][2]*B[0][1]*B[0][1];
 return determinant>=0?-2004:-1;
}
