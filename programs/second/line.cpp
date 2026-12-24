// Theorem 2, four charges on a line, in double precision (cones.cpp does the same with integers only). D = A_F - A_B, A = product over the 128 weights of one parity modulo sign of (s + m^2).
// q1>=q2>=q3>=q4>=0 is cut into simplicial cones on which no form sum eps_i q_i changes its sign; q = sum t_i r_i with integer rays; every factor s+l(t)^2 has coefficients >= 0.
// Doubles, only additions and multiplications of numbers >= 0: relative error of every coefficient <= 800*2^-53 < 1e-13. A coefficient of D is accepted if D > 1e-12*(A_F+A_B).
// Coefficients that vanish identically (D is divisible by (q1 q2 q3 q4)^2) are skipped by the support rule and counted.
#include <cstdio>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <ctime>
#include <cstdlib>
using namespace std; typedef array<long,4> R; typedef array<R,4> Cone; typedef vector<double> P;
const int M=128; static int rowt[M/2+1][M+1][M+1]; static int off[M/2+1]; long g(long a,long b){return b?g(b,a%b):labs(a);}
int build(){ int n=0; for(int h=0;h<=M/2;h++){int d=2*h; off[h]=n; for(int a=0;a<=d;a++)for(int b=0;a+b<=d;b++){rowt[h][a][b]=n; n+=d-a-b+1;}} return n; }  // index row[h][e1][e2]+e3, e4=d-e1-e2-e3
void mulf(P&p,const long*v,int m){ // p has degree <= 2m, multiply by s+(v.t)^2
  for(int h=m+1;h>=1;h--){int d=2*h; for(int a=0;a<=d;a++)for(int b=0;a+b<=d;b++){ int len=d-a-b+1; double*o=&p[rowt[h][a][b]];
    for(int i=0;i<4;i++)for(int j=i;j<4;j++){ double c=(double)(v[i]*v[j])*(i==j?1:2); if(c==0)continue; int e[4]={0,0,0,0}; e[i]++;e[j]++; int a2=a-e[0],b2=b-e[1]; if(a2<0||b2<0)continue;
      // e3 runs from e[2] to d-a-b-e[3]
      int lo=e[2],hi=d-a-b-e[3]; if(hi<lo)continue; const double*q=&p[rowt[h-1][a2][b2]]-e[2]; for(int k=lo;k<=hi;k++)o[k]+=c*q[k]; } } } }
long ev(const R&f,const R&r){return f[0]*r[0]+f[1]*r[1]+f[2]*r[2]+f[3]*r[3];}
int main(int ac,char**av){ int only=ac>1?atoi(av[1]):-1, ctrl=ac>2?atoi(av[2]):0; int N=build(); vector<R> F,B; vector<int> mF,mB;
  for(int c=1;c<81;c++){int x=c; R e; int nz=0,first=0; for(int i=0;i<4;i++){e[i]=(x%3==2)?-1:x%3; x/=3; if(e[i]){nz++; if(!first)first=e[i];}} if(first<0)continue; int m=1<<(4-nz); if(nz%2){F.push_back(e);mF.push_back(m);}else{B.push_back(e);mB.push_back(m);} }
  int sF=0,sB=8; for(int m:mF)sF+=m; for(int m:mB)sB+=m;
  vector<Cone> todo,done; todo.push_back({R{1,0,0,0},R{1,1,0,0},R{1,1,1,0},R{1,1,1,1}}); vector<R> all=F; all.insert(all.end(),B.begin(),B.end());
  while(!todo.empty()){ Cone c=todo.back(); todo.pop_back(); bool cut=false; for(auto&f:all){ int p=-1,q=-1; for(int i=0;i<4;i++){long v=ev(f,c[i]); if(v>0&&p<0)p=i; if(v<0&&q<0)q=i;} if(p>=0&&q>=0){ long vp=ev(f,c[p]),vq=-ev(f,c[q]); R r; long d=0; for(int k=0;k<4;k++){r[k]=vq*c[p][k]+vp*c[q][k]; d=g(d,r[k]);} for(int k=0;k<4;k++)r[k]/=d; Cone c1=c,c2=c; c1[p]=r; c2[q]=r; todo.push_back(c1); todo.push_back(c2); cut=true; break; } } if(!cut)done.push_back(c); }
  printf("factors F %d B %d, monomials %d, cones %zu\n",sF,sB,N,done.size()); long bad=0,und=0,tot=0; double worst=1e9; P f(N),b(N);
  for(size_t ci=0;ci<done.size();ci++){ if(only>=0&&(int)ci>=only)break; Cone&c=done[ci]; clock_t t0=clock();
    for(int w=0;w<2;w++){ P&p=w?b:f; fill(p.begin(),p.end(),0); p[0]=1; int m=0; auto&L=w?B:F; auto&mm=w?mB:mF; if(w)m=0; for(size_t k=0;k<L.size();k++){ long v[4]; for(int i=0;i<4;i++)v[i]=ev(L[k],c[i]); if(v[0]+v[1]+v[2]+v[3]<0)for(auto&x:v)x=-x; int mu=mm[k]; if(ctrl&&w&&k==0)mu++; for(int z=0;z<mu&&m<64;z++){mulf(p,v,m);m++;} } }
    long neg=0,un=0,zero=0,ok=0; double lw=1e9; int ex[5]={0,0,0,0,0};
    for(int h=0;h<=64;h++){int d=2*h; for(int e1=0;e1<=d;e1++)for(int e2=0;e1+e2<=d;e2++)for(int e3=0;e1+e2+e3<=d;e3++){ int e[4]={e1,e2,e3,d-e1-e2-e3}; bool z=false; for(int k=0;k<4;k++){int s=0; for(int i=0;i<4;i++)if(c[i][k]>0)s+=e[i]; if(s<2*(4-k))z=false||z, z=z||(s<2*(4-k));} int id=rowt[h][e1][e2]+e3; double x=f[id],y=b[id],D=x-y,S=x+y;
        if(S==0){zero++;continue;} if(z){ if(fabs(D)>1e-12*S)un++; zero++; continue;} double r=D/S; if(r>1e-12){ok++; if(r<lw){lw=r; ex[0]=64-h;for(int i=0;i<4;i++)ex[i+1]=e[i];}} else if(r<-1e-12){neg++; if(neg<=3)printf("   NEG s^%d t^(%d %d %d %d) ratio %.3e\n",64-h,e[0],e[1],e[2],e[3],r);} else {un++; if(un<=400)printf("   UNDECIDED s^%d t^(%d %d %d %d) %.3e\n",64-h,e[0],e[1],e[2],e[3],r);} } }
    printf("cone %zu rays",ci); for(auto&r:c)printf(" %ld%ld%ld%ld",r[0],r[1],r[2],r[3]); printf(" ok %ld zero %ld NEG %ld undecided %ld min ratio %.3e at s^%d t(%d %d %d %d) %.1fs\n",ok,zero,neg,un,lw,ex[0],ex[1],ex[2],ex[3],ex[4],(clock()-t0)/1e6); fflush(stdout); bad+=neg; und+=un; tot+=ok; worst=min(worst,lw); }
  printf("cones %zu positive %ld negative %ld undecided %ld (they are computed exactly by line_zeros.py) min ratio %.3e\n",done.size(),tot,bad,und,worst); bool good=ctrl?bad>0:(bad==0&&und==16); puts(good?"RESULT ALL CHECKS PASSED":"RESULT OPEN"); return !good; }
