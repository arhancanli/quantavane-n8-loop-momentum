// Theorem 3 in double precision, zeros by residues. Input: family_b0.in, the factors for six cones; first line of a cone: rays (u,v,k), number of factors; then the six coefficients of the quadratic form,
// a column that is not used (0), and the multiplicity (negative for bosons).
// D = prod_F - prod_B for factors s + q(t1,t2,t3) + b*beta, q quadratic with coefficients >= 0 (order 11,12,13,22,23,33): signs of all coefficients; doubles, sums of non-negative numbers, relative error < 1e-12.
#include <cstdio>
#include <vector>
#include <cmath>
#include <algorithm>
#include <ctime>
#include <array>
#include <cstdint>
typedef uint64_t U;
using namespace std; int n; vector<vector<vector<vector<long>>>> ix;
int main(){ int nc; if(scanf("%d %d",&nc,&n)!=2)return 1; long N=0; ix.resize(n+1); for(int a=0;a<=n;a++){ix[a].resize(n-a+1);for(int f=0;a+f<=n;f++){ix[a][f].resize(2*a+1);for(int e=0;e<=2*a;e++){ix[a][f][e].resize(2*a-e+1);for(int g=0;e+g<=2*a;g++){ix[a][f][e][g]=N;N+=1;} } } } // index e1,e2 -> contiguous in e2
  printf("degree %d monomials %ld cones %d\n",n,N,nc); vector<double> P[2]; long bad=0,und=0; const int d1[6]={2,1,1,0,0,0},d2[6]={0,1,0,2,1,0};
  for(int c=0;c<nc;c++){ int r[9],m; for(int i=0;i<9;i++)if(scanf("%d",r+i)!=1)return 1; if(scanf("%d",&m)!=1)return 1; vector<array<long,8>> fac(m); for(auto&f:fac)for(auto&x:f)if(scanf("%ld",&x)!=1)return 1; int d[2]; vector<U> R[2]; auto run=[&](auto&P,auto mulf){ d[0]=d[1]=0; for(auto&p:P){p.assign(N,0);p[0]=1;} for(int i=0;i<m;i++){ long q[6]; for(int h=0;h<6;h++)q[h]=fac[i][h]; long b=fac[i][6],w=fac[i][7]; auto&p=P[w<0]; int&dd=d[w<0]; bool z0=b==0; for(long x:q)z0=z0&&x==0; for(int z=0;z<labs(w);z++){ dd++; if(z0)continue; for(int t=min(dd,n);t>=1;t--)for(int a=0;a<=t;a++){int f=t-a; for(int e=0;e<=2*a;e++){ auto*o=&p[ix[a][f][e][0]]; int L=2*a-e;
            if(a>0)for(int h=0;h<6;h++){ if(!q[h]||e<d1[h])continue; int e0=e-d1[h]; int l=2*(a-1)-e0; if(l<0)continue; const auto*u=&p[ix[a-1][f][e0][0]]; auto*oo=o+d2[h]; for(int g=0;g<=l;g++)oo[g]=mulf(oo[g],q[h],u[g]); }
            if(f>0&&b){ const auto*u=&p[ix[a][f-1][e][0]]; for(int g=0;g<=L;g++)o[g]=mulf(o[g],b,u[g]); } } } } } };
    run(P,[](double x,long c,double y){return x+(double)c*y;}); vector<long> U0;
    long neg=0,un=0,ok=0,ze=0; double lw=1e9,mn=1e9; int sh=0; for(int a=0;a<=n;a++)for(int f=0;a+f<=n;f++)for(int e=0;e<=2*a;e++)for(int g=0;e+g<=2*a;g++){ long i=ix[a][f][e][g]; double x=P[1][i],y=P[0][i],S=x+y; if(S==0){ze++;continue;} double q=(x-y)/S; if(q>1e-11){ok++;lw=min(lw,q);} else if(q<-1e-11){neg++; mn=min(mn,q); if(sh++<4)printf("   NEG t(%d,%d,%d) beta^%d s^%d ratio %.3g\n",e,g,2*a-e-g,f,n-a-f,q);} else {un++; U0.push_back(i);} }
    long nz=0; if(neg==0&&un){ U p0=(U)1<<61; int cnt=0; for(U p=p0-1;cnt<11;p-=2){ bool pr=true; for(U t:{3,5,7,11,13,17,19,23,29,31,37,41,43})if(p%t==0)pr=false; if(!pr)continue; cnt++; run(R,[p](U x,long c,U y){return (U)((x+(unsigned __int128)c*y)%p);}); for(long i:U0)if(R[0][i]!=R[1][i]){nz++;} } if(nz)bad+=nz; printf("   undecided coefficients: difference 0 modulo 11 pairwise different moduli near 2^61: %s\n",nz?"NO":"yes, all"); }
    printf("cone (%d,%d,%d),(%d,%d,%d),(%d,%d,%d): degrees F %d B %d, positive %ld negative %ld undecided %ld zero %ld smallest ratio %.3g worst negative %.3g %.0f s\n",r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8],d[1],d[0],ok,neg,un,ze,lw,mn,clock()/1e6); fflush(stdout); bad+=neg; und+=un; }
  printf("negative %ld, undecided in double precision %ld\n",bad,und); puts(bad?"RESULT OPEN":"RESULT ALL CHECKS PASSED"); return bad!=0; }
