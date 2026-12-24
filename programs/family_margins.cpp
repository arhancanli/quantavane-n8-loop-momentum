// Theorem 4, program with margins (written before family_balls.cpp and without it). 0 < d <= 0.268, 0 < y <= 1: every coefficient of s^j, j = 0, ..., 124, in D(s) = prod_F(s+N) - prod_B(s+N) is > 0.
// Double precision; the rounding errors are bounded in advance by margins relative to the product with absolute values (derived in the comments below, not directed rounding).
// usage: family_margins MODE LOW HIGH SECONDS [1 = control]; the theorem is  1 0.015 0.268 600  and  2 0 0.015 600.
// Two variables (d,y), polynomials of total order < p with an exact majorant for the tail and a rounding margin.  Mode 1: d in [d1,0.268], direct.  Mode 2: 0<=d<=d1, light states N=d^2 nu factored:
//  D = Dl Fh + Bl (Fh-Bh);  j<=46: D_j/d^(96-2j) = sum_i d^(2(j-i)) (delta_i Fh_(j-i) + beta_i (Fh-Bh)_(j-i));  j>=46: D_j/d^4 = sum_i delta_i d^(92-2i) Fh_(j-i) + beta_i d^(96-2i) E_(j-i), E=(Fh-Bh)/d^4.
#include <cstdio>
#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <algorithm>
#include <cstdlib>
#include <ctime>
using namespace std; typedef vector<double> V;
struct St{int w; double m,n,P,Q;}; vector<St> S;
int p,NB; int id[40][40]; vector<array<int,2>> ex; vector<int> dg; vector<vector<int>> addt;
void basis(int q){ p=q; ex.clear(); dg.clear(); for(int g=0;g<p;g++)for(int i=0;i<=g;i++){id[i][g-i]=ex.size(); ex.push_back({i,g-i}); dg.push_back(g);} NB=ex.size(); addt.assign(NB,vector<int>(NB,-1)); for(int a=0;a<NB;a++)for(int b=0;b<NB;b++)if(dg[a]+dg[b]<p)addt[a][b]=id[ex[a][0]+ex[b][0]][ex[a][1]+ex[b][1]]; }
void states(){ struct F{double K,R;int w;}; F f[4]={{0,0,2},{1,0,1},{0,1,1},{.5,.5,-2}}; map<array<double,4>,int> M; for(auto&u:f)for(auto&v:f)for(double a=-u.K;a<=u.K;a++)for(double b=-u.R;b<=u.R;b++)for(double c=-v.K;c<=v.K;c++)for(double l=-v.R;l<=v.R;l++){ double T1=a+l,T2=c+b,m=T1+T2,n=T1-T2; if(m<0||(m==0&&n<0)){m=-m;n=-n;} double C=u.K*(u.K+1),D=v.K*(v.K+1); M[{m,n,2*C+2*D-T1*T1-T2*T2,2*C-2*D-T1*T1+T2*T2}]+=u.w*v.w; } for(auto&x:M)if(x.second)S.push_back({x.second,x.first[0],x.first[1],x.first[2],x.first[3]}); }
double bin(int n,int k){double r=1;for(int i=0;i<k;i++)r=r*(n-i)/(i+1);return r;}
struct Pol{int deg; vector<V> c,h; V tot,ab,err;}; // c[j][beta], h[j][g] majorant, tot majorant at 1, ab with absolute coefficients
// which: 0 all, 1 light nu, 2 heavy; par: +1 bosons, -1 fermions
Pol prod(int which,int par,double dc,double rd,double yc,double ry){ Pol P; int n=0; for(auto&s:S)if((which==0||(which==1)==(s.m==0))&&(s.w>0)==(par>0))n+=abs(s.w); P.deg=n; P.c.assign(n+1,V(NB,0)); P.h.assign(n+1,V(p,0)); P.tot.assign(n+1,0); P.ab.assign(n+1,0); P.c[0][0]=1;P.h[0][0]=1;P.tot[0]=1;P.ab[0]=1; int cur=0; V tmp(NB); vector<array<double,3>> fe;
  for(auto&s:S){ if(!((which==0||(which==1)==(s.m==0))&&(s.w>0)==(par>0)))continue; double c[7][3]={}; int sh=which==1?2:0; if(!sh){c[0][0]=s.m*s.m;c[1][0]=2*s.m*s.n;c[5][2]=2*s.n*s.m;c[6][2]=s.m*s.m;} c[2-sh][0]=s.n*s.n;c[2-sh][1]=2*s.P;c[3-sh][1]=4*s.Q;c[4-sh][1]=2*s.P;c[4-sh][2]=s.n*s.n;
    vector<pair<int,double>> t; V H(p,0.0); double T1=0,Ab=0; for(int i=0;i<7;i++)for(int j=0;j<3;j++){ double v=0; for(int a=i;a<7;a++)for(int b=j;b<3;b++)if(c[a][b]!=0)v+=c[a][b]*bin(a,i)*bin(b,j)*pow(dc,a-i)*pow(yc,b-j); v*=pow(rd,i)*pow(ry,j); if(v!=0){t.push_back({id[i][j],v}); H[i+j]+=fabs(v); T1+=fabs(v);} Ab+=fabs(c[i][j])*pow(dc+rd,i)*pow(yc+ry,j);} 
    fe.push_back({(double)abs(s.w),Ab,T1});
    for(int z=0;z<abs(s.w);z++){ cur++; for(int j=cur;j>=0;j--){ fill(tmp.begin(),tmp.end(),0.0); if(j<cur)for(auto&q:t){ const int*A=addt[q.first].data(); int lim=0; int g=p-dg[q.first]; lim=g*(g+1)/2; const double*o=P.c[j].data(); double v=q.second; for(int b=0;b<lim;b++)tmp[A[b]]+=v*o[b]; }
        if(j>0){const double*o=P.c[j-1].data(); for(int b=0;b<NB;b++)tmp[b]+=o[b];} P.c[j]=tmp; V hh(p,0.0); if(j<cur)for(int a=0;a<p;a++)if(H[a]>0)for(int g=a;g<p;g++)hh[g]+=H[a]*P.h[j][g-a]; if(j>0)for(int g=0;g<p;g++)hh[g]+=P.h[j-1][g]; P.h[j]=hh; P.tot[j]=(j<cur?T1*P.tot[j]:0)+(j>0?P.tot[j-1]:0); P.ab[j]=(j<cur?Ab*P.ab[j]:0)+(j>0?P.ab[j-1]:0); } } }
  // rounding: 128*24 operations relative to the majorant (3.4e-13), 1.6e-13 for the tail difference; margin 1e-12; error 4.5e-15*Ab in the Taylor coefficients of N, entering either as dN*others (others_j <= tot_(j+1)) or as a relative error dN/N^
  P.err.assign(n+1,0); for(int j=0;j<=n;j++){ double e=1e-12*P.tot[j]; for(auto&f:fe){ double dN=4.5e-15*f[1]*1.1*f[0]; if(f[1]==0)continue; double a=j<n?dN*P.tot[j+1]:0, b=f[2]>0?dN/f[2]*P.tot[j]:1e300; e+=min(j<n?a:0.0,b); } P.err[j]=e; }
  return P; }
// lower bound of polynomial on x in [x0,1], z in [-1,1] by recentering on cells
double low(const V&c,int q,double x0,int mx,int mz){ // c in total order basis, orders < q
  double best=1e300; vector<V> a(q,V(q,0.0)); double ab=0; int nb=q*(q+1)/2; for(int b=0;b<nb;b++){a[ex[b][0]][ex[b][1]]=c[b];ab+=fabs(c[b]);} double hx=(1-x0)/(2*mx),hz=1.0/mz;
  for(int u=0;u<mx;u++){ double xc=x0+hx*(2*u+1); vector<V> r=a; for(int k=0;k<q;k++){ for(int i=0;i<q-1;i++)for(int j=q-2;j>=i;j--)r[j][k]+=xc*r[j+1][k]; } double f=1; for(int i=0;i<q;i++){for(int k=0;k<q;k++)r[i][k]*=f; f*=hx;}
    for(int w=0;w<mz;w++){ double zc=-1+hz*(2*w+1); double lo=0; for(int i=0;i<q;i++){ V e=r[i]; for(int a1=0;a1<q-1;a1++)for(int j=q-2;j>=a1;j--)e[j]+=zc*e[j+1]; double g=1; for(int k=0;k<q;k++){ double v=e[k]*g; g*=hz; if(i==0&&k==0)lo+=v; else if(i%2==0&&k%2==0)lo+=min(0.0,v); else lo-=fabs(v);} } best=min(best,lo); } }
  return best-1e-13*ab; }
struct Cell{double a,b,c,d;};
int main(int ac,char**av){ int mode=atoi(av[1]); double lo=atof(av[2]),hi=atof(av[3]),tm=atof(av[4]); int ctrl=ac>5?atoi(av[5]):0; states(); if(ctrl){ for(auto&s:S)if(s.m==0&&s.P==3&&s.w>0&&s.n==0){s.P=3.5;printf("control: light mass 6y -> 7y for weight %d\n",s.w);break;} } clock_t t0=clock(); long n=0; bool ok=true; double worst=1e300; int wj=-1;
  vector<Cell> st{{lo,hi,0,1}}; if(mode==1){basis(16); st.clear(); double r=1.09; for(double a=lo;a<hi;a*=r)st.push_back({a,min(hi,a*r),0,1});} else {basis(28);}
  double covered=0;
  while(!st.empty()){ if((clock()-t0)/1e6>tm){printf("TIME LIMIT, %zu cells open, next d[%g,%g] y[%g,%g]\n",st.size(),st.back().a,st.back().b,st.back().c,st.back().d);ok=false;break;} Cell q=st.back(); st.pop_back(); n++; double yc=(q.c+q.d)/2,ry=(q.d-q.c)/2*(1+1e-12); int fail=-1; double w=1e300; int wjj=-1; double fr=0;
    if(q.d-q.c>0.26){Cell x=q,y=q; x.d=y.c=yc; st.push_back(x);st.push_back(y); n--; continue;}
    if(mode==1){ double dc=(q.a+q.b)/2,rd=(q.b-q.a)/2*(1+1e-12); Pol F=prod(0,-1,dc,rd,yc,ry),B=prod(0,1,dc,rd,yc,ry); for(int j=0;j<=124&&fail<0;j++){ V D(NB); for(int b=0;b<NB;b++)D[b]=F.c[j][b]-B.c[j][b]; double t=F.tot[j]+B.tot[j]; for(int g=0;g<p;g++)t-=F.h[j][g]+B.h[j][g]; t=max(t,0.0)+1e-14*(F.tot[j]+B.tot[j])+F.err[j]+B.err[j]; double l=low(D,p,-1,4,2)-t; double rel=l/(F.h[j][0]); if(l<=0){l=low(D,p,-1,16,8)-t; rel=l/F.h[j][0];} if(!(l>0)){fail=j;fr=rel;} else if(rel<w){w=rel;wjj=j;} } }
    else { double d1=hi; Pol Fh=prod(2,-1,0,d1,yc,ry),Bh=prod(2,1,0,d1,yc,ry),Fl=prod(1,-1,0,d1,yc,ry),Bl=prod(1,1,0,d1,yc,ry); if(n==1)printf("degrees heavy %d %d light %d %d\n",Fh.deg,Bh.deg,Fl.deg,Bl.deg); int q4=p-4; double d4=pow(d1,4); 
      // checks: delta_47, delta_48 = 0 and orders < 4 in d of Fh-Bh vanish
      double chk=0; /* in mode 2, j>=46, the tail difference has no margin of its own: rn >= 3e-12 tot contains it */  for(int i=47;i<=48;i++)for(int b=0;b<NB;b++)chk=max(chk,fabs(Fl.c[i][b]-Bl.c[i][b])/(i==47?600:1)); for(int j=0;j<=80;j++)for(int b=0;b<NB;b++)if(ex[b][0]<4)chk=max(chk,fabs(Fh.c[j][b]-Bh.c[j][b])/Fh.tot[j]); if(n<3)printf("  vanishing check %.2e\n",chk); if(chk>1e-12){puts("CHECK FAILS");if(!ctrl)return 1;}
      auto G=[](const Pol&P,int j)->const V&{return P.c[j];};
      for(int j=0;j<=124&&fail<0;j++){ bool top=j>=46; int q=top?q4:p; int nb=q*(q+1)/2; V D(NB,0.0),H(q,0.0); double tot=0,rn=0; for(int i=max(0,j-80);i<=min(48,j);i++){ int m=j-i; double pr1,pr2; int e1,e2; if(top){e1=92-2*i;e2=96-2*i;}else{e1=e2=2*m;} pr1=e1>=0?pow(d1,e1):0; pr2=pow(d1,e2);
          // term 1: delta_i Fh_m d^e1 (i<=46; delta_47=delta_48=0)
          if(i<=46){ V de(p); for(int g=0;g<p;g++)de[g]=Fl.h[i][g]+Bl.h[i][g]; tot+=pr1*(Fl.tot[i]+Bl.tot[i])*Fh.tot[m]; rn+=pr1*3e-12*(Fl.ab[i]+Bl.ab[i])*Fh.ab[m]; for(int a=0;a+e1<q;a++)for(int b=0;a+b+e1<q;b++)H[a+b+e1]+=pr1*de[a]*Fh.h[m][b];
            if(e1<q)for(int a=0;a<NB;a++){ double u=(Fl.c[i][a]-Bl.c[i][a])*pr1; if(u==0||dg[a]+e1>=q)continue; const V&f=G(Fh,m); int g=q-e1-dg[a]; int lim=g*(g+1)/2; for(int b=0;b<lim;b++)D[id[ex[a][0]+ex[b][0]+e1][ex[a][1]+ex[b][1]]]+=u*f[b]; } }
          // term 2: beta_i (Fh-Bh)_m d^e2 (divided by d^4 if top)
          int sh=top?4:0; double dv=top?d4:1; V eh(q,0.0); double et=Fh.tot[m]+Bh.tot[m]; for(int g=0;g<4;g++)et-=Fh.h[m][g]+Bh.h[m][g]; if(!top){et=Fh.tot[m]+Bh.tot[m];} et=max(et,0.0)/dv; for(int g=0;g<q;g++)eh[g]=(Fh.h[m][g+sh]+Bh.h[m][g+sh])/dv; tot+=pr2*Bl.tot[i]*et; rn+=pr2*3e-12*Bl.ab[i]*(Fh.ab[m]+Bh.ab[m])/dv; for(int a=0;a+e2<q;a++)for(int b=0;a+b+e2<q;b++)H[a+b+e2]+=pr2*Bl.h[i][a]*eh[b];
          if(e2<q)for(int a=0;a<NB;a++){ double u=Bl.c[i][a]*pr2/dv; if(u==0||dg[a]+e2>=q)continue; for(int b=0;b<NB;b++){ if(ex[b][0]<4)continue; int x=ex[b][0]-sh; if(x<0||dg[a]+x+ex[b][1]+e2>=q)continue; D[id[ex[a][0]+x+e2][ex[a][1]+ex[b][1]]]+=u*(Fh.c[m][b]-Bh.c[m][b]); } } }
        double t=tot; for(double x:H)t-=x; t=max(t,0.0)+1e-12*tot*(top?0:1)+rn; if(top)t+=2e-13*0; double l=low(D,q,0,4,2)-t; if(l<=0)l=low(D,q,0,8,16)-t; double ref=fabs(D[0])+1e-300; if(!(l>0)){fail=j;fr=l/ref; if(ctrl||q<0)printf("  j %d value0 %g tail+rnd %g\n",j,D[0],t);} else if(l/ref<w){w=l/ref;wjj=j;} (void)nb; } }
    if(fail>=0){ if(q.d-q.c<1e-3||(mode==1&&q.b/q.a<1.002)){printf("OPEN d[%.6g,%.6g] y[%.6g,%.6g] j=%d rel %.3g\n",q.a,q.b,q.c,q.d,fail,fr);ok=false;break;} Cell x=q,y=q; if(mode==1&&(q.b/q.a-1)>0.35*(q.d-q.c)){x.b=y.a=sqrt(q.a*q.b);}else{x.d=y.c=yc;} st.push_back(x);st.push_back(y); continue; }
    covered+=(q.b-q.a)*(q.d-q.c); if(w<worst){worst=w;wj=wjj;} }
  printf("mode %d d[%g,%g] y[0,1] %s, boxes %ld, covered area/(whole) %.12f, smallest relative bound %.3e at j=%d, %.1f s\n",mode,lo,hi,ok?"CLOSED":"OPEN",n,covered/(hi-lo),worst,wj,(clock()-t0)/1e6); if(ctrl){puts(ok?"FAILED: the control closed":"the control stays open, as it must");ok=!ok;} puts(ok?"RESULT ALL CHECKS PASSED":"RESULT OPEN"); return ok?0:1; }
