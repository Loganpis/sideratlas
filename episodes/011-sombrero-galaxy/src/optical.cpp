// Orthographic rays, native optical transfer, exposure-independent particle light.
#include <cmath>
#include <algorithm>
#include <cstdint>
using namespace std;
constexpr int W=1080,H=1920,N=768;
constexpr float pi=3.14159265359f;
struct Pose {
 float ci,si,ca,sa,cr,sr,s,xc,yc,h,timeMyr;
};
struct RGB{float c[3];};
struct Light{float f,b,m;};
static float omega[16001];
extern "C" void set_omega(float *src){std::copy(src,src+16001,omega);}
inline float col(const float *dust,const Pose &p,float X,float yy){
 float r=sqrtf(X*X+yy*yy);
 if(r>=15.997f)return 0;
 float radial=r*1000.f;
 int ir=int(radial);
 float speed=omega[ir]+(radial-ir)*(omega[ir+1]-omega[ir]);
 float b=(atan2f(yy,X)+atan2f(p.sa,p.ca)-p.timeMyr*speed)*(4096.f/(2*pi));
 b-=4096*floorf(b*(1.f/4096));
 float a=100*r; int i=int(a),j=min(4095,int(b));a-=i;b-=j;
 auto v=dust+i*4097+j;
 return (1-a)*(v[0]+b*(v[1]-v[0]))+a*(v[4097]+b*(v[4098]-v[4097]));
}
inline float tauV(const float *dust,const Pose&p,float X,float Y,float k,float f=1.f) {
 if(f<=0)return 0;
 float d=(p.si*p.h)/p.ci, yy=Y/p.ci+(1.f-f)*d;
 if(fabsf(yy)>16.2f||fabsf(X)>16)return 0;
 // The same ten depth samples at every angle avoid switching rules mid-scan.
 // Keep a midpoint for the smooth interior, with a continuous radial transition.
 float r2=yy*yy+X*X;
 float mid=0.f;
 if(r2<12.f)mid=col(dust,p,X,yy);
 if(r2<=6.f)return (k*f/p.ci)*mid;
 float step=f*d;
 float sum=0.f;
 sum+=0.147762112357f*(col(dust,p,X,yy-0.148874338982f*step)+col(dust,p,X,yy+0.148874338982f*step));
 sum+=0.134633359655f*(col(dust,p,X,yy-0.433395394129f*step)+col(dust,p,X,yy+0.433395394129f*step));
 sum+=0.109543181258f*(col(dust,p,X,yy-0.679409568299f*step)+col(dust,p,X,yy+0.679409568299f*step));
 sum+=0.074725674575f*(col(dust,p,X,yy-0.865063366689f*step)+col(dust,p,X,yy+0.865063366689f*step));
 sum+=0.033335672154f*(col(dust,p,X,yy-0.973906528517f*step)+col(dust,p,X,yy+0.973906528517f*step));
 float mix=clamp((r2-6.f)/6.f,0.f,1.f);
 return k*f/p.ci*(mid+mix*(sum-mid));
}
inline float source(float t){return t>.0006f?(1-expf(-t))/t:1-t*.5f;}
inline Light fetch(const Light*l,float x,float y) {
 int ix=int(x),iy=int(y);float u=x-ix,v=y-iy;
 auto L=l+iy*N+ix;
 auto w=[&](float a,float b,float c,float d){return (1-v)*(a+u*(b-a))+v*(c+u*(d-c));};
 return {w(L->f,L[1].f,L[N].f,L[N+1].f),w(L->b,L[1].b,L[N].b,L[N+1].b),w(L->m,L[1].m,L[N].m,L[N+1].m)};
}
// g is in nonnegative X, Y, weighted by intrinsic population colours.
extern "C" void project(const Pose*p,const Light*g,const float*dust,const float*k,RGB*out,float*trans,RGB*clear){
 float co=p->cr/p->s,sn=p->sr/p->s;
 const float d=767.f/sqrtf(32.f);
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  float x=i+.5f-p->xc,y=j+.5f-p->yc;
  float X=x*co-y*sn,Y=x*sn+y*co;
  int off=j*W+i;
  float u=min(766.999f,sqrtf(fabsf(X))*d),v=min(766.999f,sqrtf(fabsf(Y))*d);
  float tr[3]={},mid[3]={};
  float rr=X*X+Y*Y/(p->ci*p->ci);
  // Four spatial samples across each pixel in the structured annuli.
  if(rr<210){
   float a=clamp(min((rr-13)*.11f,(157-rr)*.028f),0.f,1.f);
   if(a<1){
    float t=tauV(dust,*p,X,Y,k[1]);
    for(int h=0;h<3;h++){
     float b=t*(k[h]/k[1]);
     tr[h]=(1-a)*expf(-b);mid[h]=(1-a)*source(b);
    }
   }
   if(a>0){
    for(int l=-1;l<=1;l+=2)for(int m=-1;m<=1;m+=2){
     float t=tauV(dust,*p,X+.25f*(l*co-m*sn),Y+.25f*(l*sn+m*co),k[1]);
     for(int h=0;h<3;h++){
      float b=t*(k[h]/k[1]);
      tr[h]+=a*.25f*expf(-b);mid[h]+=a*.25f*source(b);
     }
    }
   }
  }else for(int h=0;h<3;h++)tr[h]=mid[h]=1;
  for(int h=0;h<3;h++){
   auto L=fetch(g+h*N*N,u,v);
   if(Y<0)swap(L.b,L.f);
   out[off].c[h]=L.f+L.b*tr[h]+L.m*mid[h];
   if(clear)clear[off].c[h]=L.f+L.b+L.m;
  }
  if(trans)trans[off]=tr[1];
 }
}
inline void splat(RGB *dst,float x,float y,float sigma,float L,const RGB&col){
 float a[128],b[128],sx=0,sy=0;
 int x0=floorf(x-3.6f*sigma),x1=ceilf(x+3.6f*sigma),y0=floorf(y-3.6f*sigma),y1=ceilf(y+3.6f*sigma);
 if(x1<0||x0>=W||y0>=H||y1<0)return;
 float c=.5f/(sigma*sigma);
 for(int i=x0;i<=x1;i++){float z=i+.5f-x; sx+=(a[i-x0]=expf(-z*z*c));}
 for(int i=y0;i<=y1;i++){float z=i+.5f-y; sy+=(b[i-y0]=expf(-z*z*c));}
 L/=sx*sy;
 for(int j=max(y0,0);j<=min(H-1,y1);j++){
  float z=L*b[j-y0];float r=z*col.c[0],g=z*col.c[1],t=z*col.c[2];
  RGB* row=dst+j*W;
  for(int i=max(0,x0);i<=min(W-1,x1);i++){
   float w=a[i-x0];row[i].c[0]+=r*w;row[i].c[1]+=g*w;row[i].c[2]+=t*w;
  }
 }
}
extern "C" void stars(const Pose*poses,const float*dust,const float*k,const float*pos,const int*id,const RGB*color,const float*params,const float*dot,const float*soft,RGB*out,RGB*points, double*measure){
 const int n=64000;
 for(int h=0;h<5;h++)for(int j=0;j<n;j++){
  const Pose *p=poses+h;
  const float *v=pos+3*(h*n+j);
  float X=v[0]*p->ca+v[1]*p->sa,Y=(v[1]*p->ca-v[0]*p->sa)*p->ci-v[2]*p->si;
  float x=p->xc+p->s*(X*p->cr+Y*p->sr), y=p->yc+p->s*(Y*p->cr-X*p->sr);
  float f=clamp(.5f-.5f*v[2]/p->h,0.f,1.f);
  RGB a=color[id[j]];
  float tau=tauV(dust,*p,X,Y,k[1],f);
  for(int l=0;l<3;l++)a.c[l]*=expf(-tau*k[l]/k[1]);
  if(measure){
    auto d=measure+(h*n+j)*3;
    d[0]=x;d[1]=y;d[2]=tau;
  }
  float wt=p->s*p->s;
  if(h==2)splat(out,x,y,max(1.05f,p->s*params[5+id[j]]),wt*soft[j],a);
  if(dot[j]>0)splat(points,x,y,params[9],wt*dot[j]*params[h],a);
 }
}
// Smooth monotone film curve at a single fixed exposure.
extern "C" void film(RGB*l,RGB*points,const float*grade,unsigned char*image) {
 for(int i=0;i<W*H;i++){
  float V=l[i].c[1]+points[i].c[1];
  float val=asinhf(grade[3]*V);
  float t=1-expf(-grade[5]*val);
  float f=V/(V+grade[4]); t*=f;
  float h=1.f-.94f*powf(t,2.1f);
  for(int j=0;j<3;j++){
   float rgb=(l[i].c[j]+points[i].c[j])*grade[j]/max(V,1.e-14f);
   float q=t*powf(max(0.f,rgb),h);
   if(q>.933f)q=.933f+.061f*(1-expf(-((q-.933f)/.061f)));
   image[3*i+j]=uint8_t(.5f+255*q);
  }
 }
}

extern "C" void probe(const Pose*p,const float*d,const float*xy,float*out,int n){
 for(int i=0;i<n;++i)out[i]=col(d,*p,xy[2*i],xy[2*i+1]);
}
