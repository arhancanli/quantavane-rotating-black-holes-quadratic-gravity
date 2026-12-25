/* rotation.c: the first order in the rotation for the static black holes of quadratic gravity. FLOATING POINT, no error bounds.
   Units m=1; p = horizon radius. Independent variable L=ln(r/p). Background: f=|grad r|^2, q, a=-dq/dL, and s:
     df/dL=(q+Q)/6, dq/dL=-a, da/dL=-a-Q(6r^2+a)/(6f), d ln s/dL=Q/(6f),
     xi=(2fa+q^2/2-2q+6r^2(1-f))/(6r^2+a), Q=q-6xi, B=1-f-xi.  The second hole is found by bisection in kappa=p f'(p).
   Rotation: G=-d omega/dz solves f G''+(q/6-f)G'=cG-j (dashes: d/dL), c=r^2+6-(4/3)q; this is equation (2) of the paper.
   K = Omega_H r_h^3/(2J). To first order Kerr has K=1. The moment of inertia is J/Omega_H = r_h^3/(2K).
   p_1 is the zero of the Wronskian of the solution that is regular at the horizon with the one that decays at infinity.
   Controls: (1) Schwarzschild must give K=1; (2) with 1 instead of 4/3 it must not; (3) a wrong equation that agrees with the right one on
   Schwarzschild, c+-0.2 Q, must move p_1.
   usage: ./rotation                      all tests
          ./rotation background N p ...   data for polar.py (a negative p means Schwarzschild with radius |p|) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static double P,W=0,C43=4./3;static int zeros;
static void bg(double L,const double*y,double*Q,double*B,double*xi){double r2=P*P*exp(2*L),f=y[0],q=y[1],a=y[2];
 *xi=(2*f*a+q*q/2-2*q+6*r2*(1-f))/(6*r2+a);*Q=q-6**xi;*B=1-f-*xi;}
/* y: f q a ln(s)  Gh Gh' Ih  Gp Gp' Ip   (h: homogeneous, regular; p: with j=1; I=int G dz) */
static void F(double L,const double*y,double*d,int n){double r2=P*P*exp(2*L),Q,B,xi;bg(L,y,&Q,&B,&xi);double f=y[0],q=y[1],a=y[2];
 d[0]=(q+Q)/6;d[1]=-a;d[2]=-a-Q/(6*f)*(6*r2+a);d[3]=Q/(6*f);
 if(n>4){double c=r2+6-C43*q+W*Q,w=exp(-y[3])/sqrt(r2);
  for(int k=0;k<2;k++){const double*g=y+4+3*k;double*e=d+4+3*k;e[0]=g[1];e[1]=(c*g[0]-k-(q/6-f)*g[1])/f;e[2]=g[0]*w;}}}
static void start(double k,double L,double*y){double m=P*P,a0=18*k-12+6*m/k-6*m,g=3*m*(k-1)/(k*k),a1=-a0-g*(6*m+a0)/6,f2=(-a0+3*m*(k-1)/k)/6;
 y[0]=k*L+f2*L*L/2;y[1]=6*k-a0*L-a1*L*L/2;y[2]=a0+a1*L;y[3]=g*L/6+log(k/P);
 double c=m+6-C43*6*k;y[4]=1+c/k*L;y[5]=c/k;y[6]=L/k;y[7]=-L/k;y[8]=-1/k;y[9]=0;}
static void step(double L,double h,double*y,int n){double k1[10],k2[10],k3[10],k4[10],w[10];int i;
 F(L,y,k1,n);for(i=0;i<n;i++)w[i]=y[i]+h/2*k1[i];F(L+h/2,w,k2,n);for(i=0;i<n;i++)w[i]=y[i]+h/2*k2[i];F(L+h/2,w,k3,n);
 for(i=0;i<n;i++)w[i]=y[i]+h*k3[i];F(L+h,w,k4,n);for(i=0;i<n;i++)y[i]+=h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);}
/* n=4: background only; returns +1 or -1 when it leaves the region with B Q<0 through Q=0 or B=0, 0 if it reaches r_b */
static int run(double k,double rb,int n,double*y,double hs){double L=1e-5,Lb=log(rb/P);start(k,L,y);int sg=k>1?1:-1;zeros=0;
 while(L<Lb){double h=hs*L,a=hs/(P*exp(L));if(a<h)h=a;if(L+h>Lb)h=Lb-L;double g=y[4];step(L,h,y,n);L+=h;
  if(n==10&&g*y[4]<0)zeros++;
  if(n==4&&k!=1){double Q,B,xi;bg(L,y,&Q,&B,&xi);if(!(y[0]>0))return 2;if(L>1e-3){if(sg*Q<=0)return 1;if(sg*B>=0)return -1;}}}
 return 0;}
static double kap(double rb,double hs){double y[10],sg=P>0.8761604?1:-1,lo=1e-5,hi;int c0=run(1+sg*lo,rb,4,y,hs);
 for(hi=lo;;){hi*=1.2;if(sg<0&&hi>=1)return -1;int c=run(1+sg*hi,rb,4,y,hs);if(c&&c!=c0)break;lo=hi;}
 for(int i=0;i<60;i++){double m=(lo+hi)/2;int c=run(1+sg*m,rb,4,y,hs);if(c==c0)lo=m;else hi=m;}return 1+sg*(lo+hi)/2;}
/* the solution without j that decays at infinity, on the Schwarzschild metric of mass M, integrated inwards to r_b */
static void end(double M,double rb,double*D){double r=rb+60,h=-0.004,y[2]={1,-r};int n=(int)((r-rb)/-h+.5);h=(rb-r)/n;
 for(int i=0;i<n;i++){double k[4][2],w[2];for(int s=0;s<4;s++){double e=(s==0?0:s==3?h:h/2),rr=r+e;for(int j=0;j<2;j++)w[j]=y[j]+e*(s?k[s-1][j]:0);
   double f=1-2*M/rr,c=rr*rr+6-C43*12*M/rr;k[s][0]=w[1]/rr;k[s][1]=(c*w[0]-(2*M/rr-f)*w[1])/f/rr;}
  for(int j=0;j<2;j++)y[j]+=h/6*(k[0][j]+2*k[1][j]+2*k[2][j]+k[3][j]);r+=h;double m=fabs(y[0]);y[0]/=m;y[1]/=m;}D[0]=y[0];D[1]=y[1];}
/* Wronskian; K and M on request. For r>r_b: G = al Gh+Gp = r^-2 + be D, since r^-2 solves the equation with j=1 on Schwarzschild */
static double wr(double k,double rb,double hs,double*K,double*M){double y[10],D[2];run(k,rb,10,y,hs);double m=rb*(1-y[0])/2;end(m,rb,D);if(M)*M=m;
 double w=(y[5]*D[0]-y[4]*D[1])/hypot(y[4],y[5])/hypot(D[0],D[1]);
 if(K){double a11=y[4],a12=-D[0],a21=y[5],a22=-D[1],b1=1/(rb*rb)-y[7],b2=-2/(rb*rb)-y[8],de=a11*a22-a12*a21,al=(b1*a22-a12*b2)/de,be=(a11*b2-a21*b1)/de;
  double s=exp(y[3]);*K=3*P*P*P*s*(al*y[6]+y[9]+(1/(3*rb*rb*rb)+be*D[0]/(rb*rb))/s);}
 return w;}
static double match(double p){return p<=1.3?9:9*p;}
static double hole(double p,double rb,double hs){P=p;return kap(p+1.35*(rb-p),hs);}
static double onset(double rb,double hs){double lo=.95,hi=1;for(int i=0;i<32;i++){double p=(lo+hi)/2,k=hole(p,rb,hs);if(wr(k,rb,hs,0,0)>0)lo=p;else hi=p;}return (lo+hi)/2;}
static int bad=0;static void test(int ok,const char*t){printf("  %-88s %s\n",t,ok?"ok":"FAILED");if(!ok)bad=1;}
static void background(int N,int c,char**v){for(int a=0;a<c;a++){double p=atof(v[a]);int schw=p<0;p=fabs(p);double rb=match(p),k=schw?1:hole(p,rb,.01),y[10];P=p;
  run(k,rb,4,y,.01);double M=schw?p/2:rb*(1-y[0])/2,sb=y[3];printf("%.12g %.12g %d\n",p,k,schw);double L=1e-6;start(k,L,y);
  for(int i=0;i<N;i++){double u=(1+cos((i+.5)*M_PI/N))/2,T=-log(u),r=p/u;
   if(schw||r>rb){double e=schw?-log(p):sb;y[0]=1-2*M/r;y[1]=12*M/r;y[2]=12*M/r;y[3]=e;}
   else while(L<T){double h=.004*L,b=.004/(P*exp(L));if(b<h)h=b;if(L+h>T)h=T-L;step(L,h,y,4);L+=h;}
   double s=exp(y[3]),Q,B,xi;bg(T,y,&Q,&B,&xi);printf("%.16g %.16g %.16g %.16g %.16g %.16g\n",r,s*r*r,y[1],-y[2]*s*r,y[0]/(s*s*r*r),-(2*y[0]-xi)/(s*r));}}}
int main(int ac,char**av){
 if(ac>3&&!strcmp(av[1],"background")){background(atoi(av[2]),ac-3,av+3);return 0;}
 double K,M;printf("1. Schwarzschild: K must be 1; with the coefficient 1 instead of 4/3 it must not\n");double q[]={.6,.9,1.3,2,4};int o1=1,o2=1,o3=1;
 for(int i=0;i<5;i++){P=q[i];double w=wr(1,9,.01,&K,0),K2;C43=1;wr(1,9,.01,&K2,0);C43=4./3;printf("  m r_h=%.2f K=%.6f Wronskian %.4f | control %.4f\n",P,K,w,K2);o1&=fabs(K-1)<1e-4;o2&=w>.05;o3&=fabs(K2-1)>.02;}
 test(o1,"slow Kerr is reproduced");test(o2,"no static dipole on Schwarzschild at these radii");test(o3,"control: the wrong coefficient is rejected");
 printf("2. the second hole: kappa=r_h f'(r_h), mass M, K, J/(Omega_H r_h^3) (Kerr: 0.5), M/r_h, zeros of the regular solution\n");
 double t[]={.7,.8,.86,.9,.95,.97,.98,1,1.1,1.265,1.5,2,3,5};int ok=1,kerr=1;
 for(int i=0;i<14;i++){double rb=match(t[i]),k=hole(t[i],rb,.01);wr(k,rb,.01,&K,&M);printf("  %.3f %10.5f %10.4f %10.5f %10.5f %10.5f  %d\n",t[i],k,M,K,.5/K,M/t[i],zeros);
  if(t[i]<.876)kerr&=K>0&&K<1;else if(t[i]<.977)kerr&=K>1;ok&=(t[i]<.977)==(zeros==0)&&(t[i]<.977)==(K>0);}
 test(kerr,"horizon slower than Kerr below p_*, faster between p_* and p_1");test(ok,"one change of sign of J/Omega_H; one zero of the regular solution above p_1, none below");
 printf("3. the radius p_1 at which J=0 and Omega_H is not 0\n");double a=onset(9,.01),b=onset(7,.01),c=onset(9,.005);
 printf("  p_1 = %.7f, %.7f (other matching radius), %.7f (half the step); kappa=%.6f\n",a,b,c,hole(a,9,.01));
 test(fabs(a-b)<1e-6&&fabs(a-c)<1e-6&&fabs(a-.977063)<2e-6,"p_1=0.977063, the same in the three calculations");
 double k1,k2;wr(hole(a-1e-4,9,.01),9,.01,&k1,0);wr(hole(a+1e-4,9,.01),9,.01,&k2,0);printf("  1/K at p_1-1e-4: %.4e, at p_1+1e-4: %.4e\n",1/k1,1/k2);
 test(k1>0&&k2<0&&fabs(k2/k1+1)<.01,"the moment of inertia goes through 0 with a slope that is not 0");
 W=.2;double wa=onset(9,.01);W=-.2;double wb=onset(9,.01);W=0;printf("  wrong equations c+0.2Q, c-0.2Q: %.6f %.6f\n",wa,wb);
 test(fabs(wa-a)>5e-4&&fabs(wb-a)>5e-4,"control: an error that vanishes on Schwarzschild is seen");
 puts(bad?"RESULT FAILED":"RESULT ALL CHECKS PASSED");return bad;}
