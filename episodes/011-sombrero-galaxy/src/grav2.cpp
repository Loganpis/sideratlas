// Hamiltonian particle-grid field. Real solid harmonics with the addition-theorem normalization.
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstring>
constexpr int K=72, L=9, U=281, R=1101;
constexpr double lo=-4., dl=.17, du=1./280, dr=.01, b=.025, eps=0.11, rt=1.7320508075688772;
struct State {double x,y,z,vx,vy,vz;};
struct Vec {double x,y,z;};
struct Row {double a[L];};
struct Cache {double t,d,u,v,w; int j;};
inline void bs(double t,double *a,double *g) {
 double s=1-t;
 a[0]=s*s*s/6; a[1]=(4-6*t*t+3*t*t*t)/6; a[2]=(4-6*s*s+3*s*s*s)/6; a[3]=t*t*t/6;
 g[0]=-.5*s*s;g[1]=1.5*t*t-2*t;g[2]=2*s-1.5*s*s;g[3]=.5*t*t;
}
inline void cat(double t,double *a,double *g) {
 double s=1-t;
 a[0]=-.5*t*s*s;a[1]=1-2.5*t*t+1.5*t*t*t;a[2]=1-2.5*s*s+1.5*s*s*s;a[3]=-.5*s*t*t;
 g[0]=s*(1.5*t-.5);g[1]=t*(4.5*t-5);g[2]=s*(5-4.5*s);g[3]=t*(.5-1.5*s);
}
inline Row harm(double x,double y,double z){
 return {1,x,y,z,(2*z*z-x*x-y*y)*.5,rt*x*z,rt*y*z,rt*.5*(x*x-y*y),rt*x*y};
}
inline Cache point(State p){
 double r2=p.x*p.x+p.y*p.y+p.z*p.z+eps*eps, d=1/std::sqrt(r2), s=(.5*std::log(r2)-lo)/dl;
 int j=std::min(K-3,std::max(1,int(s)));return {s-j,d,p.x*d,p.y*d,p.z*d,j-1};
}
void deposit(int n,const State *p,const double *m,Row *h,Cache *cache){
 for(int i=0;i<n;++i){
  Cache c=point(p[i]);if(cache)cache[i]=c;
  Row f=harm(c.u,c.v,c.w);double a[4],g[4];bs(c.t,a,g);
  for(int j=0;j<4;++j){double w=m[i]*a[j];for(int k=0;k<L;++k)h[c.j+j].a[k]+=w*f.a[k];}
 }
}
extern "C" void project(int n,const State *p,const double *m,Row *ref){deposit(n,p,m,ref,nullptr);}
void solve(Row *h,Row *out,double G){
 for(int j=0;j<K;++j) for(int k=0;k<K;++k){
  double q=exp(-dl*abs(j-k)),s=-G*exp(-lo-dl*std::max(j,k));
  for(int a=0;a<L;++a) out[j].a[a]+=s*h[k].a[a]*(a==0?1:a<4?q:q*q);
 }
}
inline double smooth(State p,Vec &a,const double *table){
 double r2=p.x*p.x+p.y*p.y+p.z*p.z+b*b,d=1/std::sqrt(r2),u=p.x*d,v=p.y*d,w=p.z*d;
 double s=(.5*std::log(r2)-lo)/dr,t=std::abs(w)/du; int i=int(s),j=int(t);
 if(i<1||i>=R-2) return NAN;
 double x[4],y[4],dx[4],dy[4];cat(s-i,x,dx);cat(t-j,y,dy);
 double E=0,gr=0,gz=0;
 for(int k=0;k<4;k++){
   double e=0,de=0; const double *row=table+(i+k-1)*(U+2)+j;
   for(int l=0;l<4;l++){e+=row[l]*y[l];de+=row[l]*dy[l];}
   E+=x[k]*e;gr+=dx[k]*e;gz+=x[k]*de;
 }
 gz*=(w<0?-1:1)/du; gr=(gr/dr-w*gz)*d; a={-gr*u,-gr*v,-gr*w-d*gz};return E;
}
inline double gather(Cache c,const Row *h,Vec &a,Vec *dip=nullptr){
 double u=c.u,v=c.v,w=c.w, f[L]={},ff[L]={}, y[4],dy[4];bs(c.t,y,dy);
 Row z=harm(u,v,w);
 for(int j=0;j<4;++j)for(int k=0;k<L;k++){double g=h[c.j+j].a[k];f[k]+=g*y[j];ff[k]+=g*dy[j];}
 double e=0,gr=0;
 for(int k=0;k<L;++k){e+=f[k]*z.a[k];gr+=ff[k]*z.a[k];}
 double gx=f[1]-u*f[4]+rt*(w*f[5]+u*f[7]+v*f[8]);
 double gy=f[2]-v*f[4]+rt*(w*f[6]-v*f[7]+u*f[8]);
 double gz=f[3]+2*w*f[4]+rt*(u*f[5]+v*f[6]);
 if(dip){
   double q=(ff[1]*u+ff[2]*v+ff[3]*w)/dl-(f[1]*u+f[2]*v+f[3]*w);
   *dip={-c.d*(f[1]+u*q),-c.d*(f[2]+v*q),-c.d*(f[3]+w*q)};
 }
 gr=gr/dl-u*gx-v*gy-w*gz;
 a.x-=c.d*(gx+u*gr);a.y-=c.d*(gy+v*gr);a.z-=c.d*(gz+w*gr);return e;
}
extern "C" void evolve(int n, State *p,const double *m,const Row *ref,const double *table,double G,double dt,int steps,Vec *acc,double *budget,int live,double* sums,double* series,const long long *pop,double *impulse,double *out){
 std::vector<Cache> cache(n);
 for(int k=0;k<=steps;k++){
  Row h[K]={},f[K]={};double de=0,tot=0;
  if(live){
   deposit(n,p,m,h,cache.data());
   for(int i=0;i<K;++i)for(int a=0;a<L;++a)h[i].a[a]-=ref[i].a[a];
   solve(h,f,G);
   for(int i=0;i<K;++i)for(int a=0;a<L;++a)de+=.5*h[i].a[a]*f[i].a[a];
  }
  if(series && steps>0 && k%(steps/5)==0 && k>0){
    // Position samples are synchronized even when velocities have a half kick pending.
    double* out=series+(k/(steps/5)-1)*32;
    for(int i=0;i<n;i++){
      double* u=out+3*pop[i];State r=p[i];
      u[0]+=m[i]*r.x;u[1]+=m[i]*r.y;u[2]+=m[i]*r.z;
    }
    double v[3]={},M=0;
    for(int i=0;i<n;i++)M+=m[i];
    for(int j=0;j<12;j++)v[j%3]+=out[j]/M;
    for(int i=0;i<n;i++){
      for(int a=0;a<2;a++){
        double x=p[i].x-a*v[0],y=p[i].y-a*v[1],z=p[i].z-a*v[2],q=x*x+y*y+z*z;
        double b=m[i]*exp(-q),d=b/sqrt(q+eps*eps);
        double* u=out+12+5*a;u[0]+=d*x;u[1]+=d*y;u[2]+=d*z;u[3]+=b;u[4]+=d*d*q;
      }
    }
  }
  for(int i=0;i<n;++i){
   State &r=p[i]; Vec a{},dip{};
   {double *q=out+3*(n*k+i);q[0]=r.x;q[1]=r.y;q[2]=r.z;}
   if(table)tot+=m[i]*smooth(r,a,table);
   Vec a0=a;
   if(live)gather(cache[i],f,a,&dip);
   if(k==steps)acc[i]=a;
   if(steps>0){
    double t=k==0||k==steps?.5*dt:dt;
    if(sums){
     double *q=sums+4*i;
     double vx=r.vx+.5*t*a.x,vy=r.vy+.5*t*a.y,vz=r.vz+.5*t*a.z;
     q[0]+=t*(r.x*dip.y-r.y*dip.x);
     q[1]+=t*(dip.x*vx+dip.y*vy+dip.z*vz);
     q[2]+=t*((a.x-a0.x)*vx+(a.y-a0.y)*vy+(a.z-a0.z)*vz);
     q[3]+=t*(r.x*a.y-r.y*a.x);
    }
    if(impulse){
      impulse[0]+=m[i]*t*a.x;impulse[1]+=m[i]*t*a.y;impulse[2]+=m[i]*t*a.z;
    }
    r.vx+=t*a.x;r.vy+=t*a.y;r.vz+=t*a.z;
    if(k<steps){r.x+=dt*r.vx;r.y+=dt*r.vy;r.z+=dt*r.vz;}
   }
  }
  budget[0]=tot;budget[1]=de;
 }
}

extern "C" void energies(int n,const State *p,const double *m,const Row *ref,const double *table,double G,double *pe,int live){
 Row h[K]={},f[K]={};
 if(live){
 deposit(n,p,m,h,nullptr);
 for(int i=0;i<K;++i)for(int a=0;a<L;++a)h[i].a[a]-=ref[i].a[a];
 solve(h,f,G);
 }
 for(int i=0;i<n;++i){Vec a{};pe[i]=smooth(p[i],a,table)+(live?gather(point(p[i]),f,a):0);}
}
