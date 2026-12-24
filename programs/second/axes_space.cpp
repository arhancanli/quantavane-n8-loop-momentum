// Theorem 2, charges on orthogonal axes, in double precision, zeros by residues.
// Four charges in the plane on two orthogonal lines: (2+2) q1,q2 along x, q3,q4 along y; (3+1) q1,q2,q3 along x, q4 along y. M^2 = f(q)^2 + g(q)^2. Cones for each line.
// D = A_F - A_B; doubles (relative error < 1e-12), undecided coefficients modulo 11 numbers near 2^61 (lcm 2^671).
#include <cstdio>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <ctime>
#include <cstdint>
#include <cstdlib>
using namespace std; typedef uint64_t U; typedef array<long,4> R; typedef array<R,4> Cone; const int M=128; static int rowt[M/2+1][M+1][M+1];
int build(){ int n=0; for(int h=0;h<=M/2;h++){int d=2*h; for(int a=0;a<=d;a++)for(int b=0;a+b<=d;b++){rowt[h][a][b]=n; n+=d-a-b+1;}} return n; }
template<class T,class Fm> void mulf(vector<T>&p,const long c[4][4],int m,Fm f){ for(int h=m+1;h>=1;h--){int d=2*h; for(int a=0;a<=d;a++)for(int b=0;a+b<=d;b++){ T*o=&p[rowt[h][a][b]];
    for(int i=0;i<4;i++)for(int j=i;j<4;j++){ long k0=c[i][j]*(i==j?1:2); if(!k0)continue; int e[4]={0,0,0,0}; e[i]++;e[j]++; int a2=a-e[0],b2=b-e[1]; if(a2<0||b2<0)continue; int lo=e[2],hi=d-a-b-e[3]; if(hi<lo)continue; const T*q=&p[rowt[h-1][a2][b2]]-e[2]; for(int k=lo;k<=hi;k++)o[k]=f(o[k],k0,q[k]); } } } }
int main(){ int N=build(); struct Case{const char*n; array<int,4> gr; vector<Cone> c;}; vector<Case> cs={{"2+1+1",{0,0,1,2},{Cone{R{1,0,0,0},R{1,1,0,0},R{0,0,1,0},R{0,0,0,1}}}},{"1+1+1+1",{0,1,2,3},{Cone{R{1,0,0,0},R{0,1,0,0},R{0,0,1,0},R{0,0,0,1}}}}}; /* old:{"2+2",2,{Cone{R{1,0,0,0},R{1,1,0,0},R{0,0,1,0},R{0,0,1,1}}}},{"3+1",3,{Cone{R{1,0,0,0},R{1,1,0,0},R{2,1,1,0},R{0,0,0,1}},Cone{R{1,1,0,0},R{2,1,1,0},R{1,1,1,0},R{0,0,0,1}}}}}; */ long bad=0;
  for(auto&C:cs)for(auto&c:C.c){ struct Fa{long c[4][4];int mu,par;}; vector<Fa> L; int s[2]={8,0}; for(int x0=1;x0<81;x0++){ int x=x0,e[4],nz=0,first=0; for(int i=0;i<4;i++){e[i]=(x%3==2)?-1:x%3;x/=3;if(e[i]){nz++;if(!first)first=e[i];}} if(first<0)continue; Fa f; f.mu=1<<(4-nz); f.par=nz%2; s[f.par]+=f.mu; for(auto&r:f.c)for(auto&x:r)x=0; for(int g=0;g<4;g++){ long v[4]; bool vp=false,vn=false; for(int r=0;r<4;r++){v[r]=0; for(int i=0;i<4;i++)if(C.gr[i]==g)v[r]+=e[i]*c[r][i]; vp|=v[r]>0; vn|=v[r]<0;} if(vp&&vn){puts("SIGN");return 1;} for(int i=0;i<4;i++)for(int j=0;j<4;j++)f.c[i][j]+=v[i]*v[j]; } L.push_back(f); }
    vector<double> P[2]; auto run=[&](auto*P,auto f){ for(int par=0;par<2;par++){ auto&p=P[par]; p.assign(N,0); p[0]=1; int m=0; for(auto&l:L)if(l.par==par)for(int z=0;z<l.mu;z++)mulf(p,l.c,m++,f); } }; run(P,[](double x,long k,double y){return x+(double)k*y;});
    long ok=0,neg=0,ze=0; double lw=1e9; vector<long> und; for(long i=0;i<N;i++){ double x=P[1][i],y=P[0][i],S=x+y; if(S==0){ze++;continue;} double q=(x-y)/S; if(q>1e-11){ok++;lw=min(lw,q);} else if(q<-1e-11)neg++; else und.push_back(i); }
    long nz=0; vector<U> Q[2]; int cnt=0; if(neg==0)for(U p=((U)1<<61)-1;cnt<11;p-=2){ bool pr=true; for(U t:{3,5,7,11,13,17,19,23,29,31,37,41,43})if(p%t==0)pr=false; if(!pr)continue; cnt++; run(Q,[p](U x,long k,U y){return (U)((x+(unsigned __int128)k*y)%p);}); for(long i:und)if(Q[0][i]!=Q[1][i])nz++; if(nz)break; }
    printf("case %s: degrees F %d B %d, positive %ld negative %ld zero %ld undecided %zu, of these not zero modulo the numbers: %ld, smallest ratio %.3g, %.0f s\n",C.n,s[1],s[0],ok,neg,ze,und.size(),nz,lw,clock()/1e6); fflush(stdout); bad+=neg+nz; }
  puts(bad?"RESULT OPEN":"RESULT ALL CHECKS PASSED"); return bad!=0; }
