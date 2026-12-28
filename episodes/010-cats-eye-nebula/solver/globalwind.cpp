// Full sphere, remapped late wind. Athena++ public problem and source interfaces.
// Units: 1e17 cm, 1e7 cm/s, 1e-20 g/cm^3, 1e10 s.
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "../coordinates/coordinates.hpp"
#include "../hydro/hydro.hpp"
#include "../mesh/mesh.hpp"
#include "../parameter_input.hpp"
#include "../scalars/scalars.hpp"
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <stdexcept>
namespace {
constexpr double pi=3.141592653589793,yr=.00315576,gm=2./3.,T0=8150.;
constexpr double munit=1.98847e33/31557600./1.e21;
constexpr double Tu=1.67262192369e-24*(1.4/2.2)*1e14/1.380649e-16;
constexpr double neunit=1e-20*1.1/(1.4*1.67262192369e-24);
double q=1.,interval=0;
int wedge=0;
double smooth(double t){t=std::min(1.,std::max(0.,t));return t*t*(3.-2*t);}
double angular(double a,double b){
 const double c=std::cos(a),d=std::cos(b);
 auto F=[](double x){return x*(1.-2.*x*x/3.+x*x*x*x/5.);};
 return (1.+(q-1.)*(F(c)-F(d))/(c-d))/(1.+(q-1.)*8./15.);
}
void wind(double t,double &rate,double &v,double &T){
 // Smooth interpolation of mass flux and terminal velocity. No forces on existing gas.
 double x=smooth(t/(300*yr));
 v=.15+7.85*x;
 rate=munit*(1.e-7+5.e-7*(1.-smooth(t/(100*yr))));
 T=T0+(40000.-T0)*x;
}

constexpr double rad=pi/180.,s0=640.0233151196062;
constexpr double cA=0.984807753012208; // cos 10 degrees
int on;
double beam(double th,double ph,double t){
 if(!on||t<=0||t>=48)return 0.;
 double psi=(t-24.)*2*pi/320.,a=38*rad,b=17*rad;
 double x=sin(b)*cos(a)+cos(b)*sin(a)*cos(psi),y=sin(a)*sin(psi);
 double z=cos(b)*cos(a)-sin(b)*sin(a)*cos(psi);
 double mu=std::abs(sin(th)*(x*cos(ph)+y*sin(ph))+z*cos(th));
 double h=std::max(0.,(mu-cA)/(1-cA));
 return 5.e-8*munit*3/(2*pi*(1-cA))*h*h*smooth(t/4)*smooth((48-t)/4);
}
// Time is in years since start of the early pulse. Advective time inside the
// unmodeled 0.36 is excluded. Both MK and cool phases keep the same EOS.
constexpr double faststart=288.,late=368.,Vjet=8.0106,Tjet=13400.;
double episode(){return 0.;}
int enhanced=0;
double extra(double s){
 return enhanced*2.94e-5*munit*smooth((s-48.)/48.)*smooth((288.-s)/48.);
}
Real stepLimit(MeshBlock*m){
 double t=m->pmy_mesh->time/yr;
 return (on&&t>=episode()-2&&t<episode()+6?.04:1.)*yr;
}
// All ghost cells represent the same background in all runs. The boundary
// flux, including the angular jet, is prescribed directly at the physical face.
void inlet(MeshBlock*m,Coordinates*co,AthenaArray<Real>&w,FaceField&b,
 Real t,Real dt,int is,int ie,int js,int je,int ks,int ke,int ng){
 double rate,v,T;wind(t-faststart*yr,rate,v,T);
 for(int k=ks;k<=ke;k++)for(int j=js;j<=je;j++)
 for(int i=is-ng;i<is;i++){
  const double e=extra(t/yr)*angular(co->x2f(j),co->x2f(j+1));
  const double r=co->x1v(i),d=(rate+e)/(4*pi*r*r*v);
  m->pscalars->r(2,k,j,i)=e/(rate+e);m->pscalars->r(3,k,j,i)=(t>=faststart*yr);
  w(IDN,k,j,i)=d;w(IVX,k,j,i)=v;w(IVY,k,j,i)=w(IVZ,k,j,i)=0;
  w(IPR,k,j,i)=d*T/Tu;
  m->pscalars->r(0,k,j,i)=m->pscalars->r(1,k,j,i)=0;
 }
}
// Step-averaged flux at the inlet only, evaluated at two time Gauss points.
// Sum slow/fast background and beam fluxes independently. No prior velocity
// averaging. The unresolved energy of mixing enters total energy.
void supply(MeshBlock*m,bool scalar){
 auto mesh=m->pmy_mesh;auto co=m->pcoord;
 double t=mesh->time/yr,dt=mesh->dt/yr;
 static double mass[128][64],mom[128][64],en[128][64],tracer[128][64],sw[128][64];
 static double previous=-1,previous_dt=0;
 int i=m->is;const double rin=co->x1f(i);
 if(previous!=t||previous_dt!=dt){
  previous=t;previous_dt=dt;
  double M=0,H=0,P=0,S=0;
  for(int ab=-1;ab<=1;ab+=2){
   double tt=t+dt*(.5+ab/std::sqrt(12.)),R,v,T;
   wind((tt-faststart)*yr,R,v,T);
   double F=R/(8*pi*rin*rin); S+=extra(tt)/(8*pi*rin*rin);
   M+=F; H+=F*(.5*v*v+2.5*T/Tu); P+=F*(v+T/(v*Tu));
  }
  for(int k=m->ks;k<=m->ke;k++)for(int j=m->js;j<=m->je;j++){
   int a=k-m->ks,b=j-m->js;
   double J=0;
   if(on&&t+dt>episode()&&t<episode()+48.){
    double c0=cos(co->x2f(j)),c1=cos(co->x2f(j+1));
    double p0=co->x3f(k),p1=co->x3f(k+1);
    for(int ab=-1;ab<=1;ab+=2){
     double tt=t+dt*(.5+ab/std::sqrt(12.))-episode();
     for(int l=-1;l<=1;l+=2)for(int n=-1;n<=1;n+=2)
      J+=.125*beam(acos(.5*(c0+c1+l*(c1-c0)/sqrt(3.))),.5*(p0+p1+n*(p1-p0)/sqrt(3.)),tt)/(rin*rin);
    }
   }
   const double f=S*angular(co->x2f(j),co->x2f(j+1));
   sw[a][b]=f;
   tracer[a][b]=J;mass[a][b]=M+J+f;
   mom[a][b]=P+J*(Vjet+Tjet/(Vjet*Tu))+f*(.15+8150./(.15*Tu));
   en[a][b]=H+J*(.5*Vjet*Vjet+2.5*Tjet/Tu)+f*(.5*.15*.15+2.5*8150./Tu);
  }
 }
 for(int k=m->ks;k<=m->ke;k++)for(int j=m->js;j<=m->je;j++){
  int a=k-m->ks,b=j-m->js;
  if(scalar){
   auto &F=m->pscalars->s_flux[X1DIR];
   F(0,k,j,i)=0;F(1,k,j,i)=tracer[a][b];F(2,k,j,i)=sw[a][b];F(3,k,j,i)=(t+dt*.5>=faststart?mass[a][b]:0.);
  }else{
   auto &F=m->phydro->flux[X1DIR];
   F(IDN,k,j,i)=mass[a][b];F(IEN,k,j,i)=en[a][b];
   F(IM1,k,j,i)=mom[a][b];F(IM2,k,j,i)=F(IM3,k,j,i)=0;
  }
 }
}

void xyz(double th,double ph,double r,double u,double v,double *a){
 double x=sin(th)*r+cos(th)*u;
 a[0]=cos(ph)*x-sin(ph)*v;a[1]=sin(ph)*x+cos(ph)*v;a[2]=cos(th)*r-sin(th)*u;
}
// Coarse Schure et al. 2009, table 2, log Lambda_N. Linear in log T.
double metal(double T){
 static double grid[19]={-21.6615,-21.3085,-20.8735,-20.7565,-20.7687,-20.7888,-21.4573,-21.6548,-21.7883,-21.8690,-22.2355,-22.4408,-22.4164,-22.4603,-22.6177,-22.7032,-22.6769,-22.60,-22.5367};
 double x=std::max(0.,std::min(17.99999,5*(std::log10(T)-4.4)));
 int i=int(x);return std::pow(10.,grid[i]+(x-i)*(grid[i+1]-grid[i]));
}
void source(MeshBlock*m,Real time,Real dt,const AthenaArray<Real>*flux,
 const AthenaArray<Real>&w,const AthenaArray<Real>&wr,const AthenaArray<Real>&bcc,
 AthenaArray<Real>&u,AthenaArray<Real>&sc){
 const double step=m->pmy_mesh->dt;bool last=dt<.75*step;
 auto co=m->pcoord;auto &L=m->pmy_mesh->ruser_mesh_data[0];

 if(wedge){
  auto face=[&](int side,int k,int j,int i){
   int l=side/2;
   double th=l==1?co->x2f(j):co->x2v(j),ph=l==2?co->x3f(k):co->x3v(k);
   double area=l==0?co->GetFace1Area(k,j,i):(l==1?co->GetFace2Area(k,j,i):co->GetFace3Area(k,j,i));
   double wgt=.5*step*area*(side%2?-1:1);
   auto &F=flux[l];int base=6*side;double vv[3];
   xyz(th,ph,F(IM1,k,j,i),F(IM2,k,j,i),F(IM3,k,j,i),vv);
   L(base)+=wgt*F(IDN,k,j,i);L(base+1)+=wgt*F(IEN,k,j,i);L(base+2)+=wgt*F(IM1,k,j,i);
   for(int a=0;a<3;a++)L(base+3+a)+=wgt*vv[a];
   if(side==0){
     int off=th<pi/2?45:49;
     L(off)+=wgt*F(IDN,k,j,i);
     for(int z=0;z<3;z++)L(off+1+z)+=wgt*vv[z];
    }
    L(44)+=std::abs(wgt)*sqrt(SQR(vv[0])+SQR(vv[1])+SQR(vv[2]));
  };
  for(int k=m->ks;k<=m->ke;k++)for(int j=m->js;j<=m->je;j++){
   face(0,k,j,m->is);face(1,k,j,m->ie+1);
  }
  for(int k=m->ks;k<=m->ke;k++)for(int i=m->is;i<=m->ie;i++){
   face(2,k,m->js,i);face(3,k,m->je+1,i);
  }
  for(int j=m->js;j<=m->je;j++)for(int i=m->is;i<=m->ie;i++){
   face(4,m->ks,j,i);face(5,m->ke+1,j,i);
  }
 }
 for(int k=m->ks;k<=m->ke;k++)for(int j=m->js;j<=m->je;j++){
   for(int i=m->is;i<=m->ie;i++){
     double vol=co->GetCellVolume(k,j,i);
     if(wedge){
       double a=co->x1f(i),b=co->x1f(i+1);
       L(36)+=.5*step*vol*1.5*(a+b)/(a*a+a*b+b*b)*(2*w(IPR,k,j,i)+w(IDN,k,j,i)*(SQR(w(IVY,k,j,i))+SQR(w(IVZ,k,j,i))));
     }
     double d=u(IDN,k,j,i);
     double p=gm*(u(IEN,k,j,i)-.5*(SQR(u(IM1,k,j,i))+SQR(u(IM2,k,j,i))+SQR(u(IM3,k,j,i)))/d);
     if(!(d>1.01e-14 && p>1.01e-12 && std::isfinite(d+p))){
      fprintf(stderr,"Guard t=%g dt=%g last=%d r=%g theta=%g d=%g p=%g\n",time/yr,dt/yr,last,co->x1v(i),co->x2v(j),d,p);
      throw std::runtime_error("pre-floor state rejected");
     }
     if(!last) continue;
     // Split isochoric update on the corrected state. Integrate frozen rate
     // exponentially toward equilibrium. Dense optical gas heats or cools.
     double T=Tu*p/d,ne=neunit*d;
     double excess=(p-d*T0/Tu)/gm, rate=ne/(4600.*10.*yr);
     if(T>25119.) {
       double wgt=smooth((T-25119.)/24881.);
       rate=rate*(1-wgt)+wgt*ne*ne*metal(T)*1.e16/(1.1*excess);
     }
     double de=excess*std::expm1(-step*rate);
     u(IEN,k,j,i)+=de;

     if(wedge){
       if(de>0)L(37)+=vol*de;else L(38)-=vol*de;
       if(step*rate>1)L(39)+=vol*std::abs(de);
       L(40)=std::max(L(40),step*rate);
       L(41)=std::min(L(41),d);L(42)=std::min(L(42),p);
     }
   }
 }
}
void snapshot(MeshBlock*m,int n,double t) {
 auto &L=m->pmy_mesh->ruser_mesh_data[0];auto &u=m->phydro->u;
 char path[80];int id=int(L(43));
 snprintf(path,sizeof(path),"s%03d.bin",id);
 FILE *f=fopen(path,"wb");if(!f)throw std::runtime_error("state");
 double sum[8]={},msw=0;
 auto c=m->pcoord;
 for(int k=m->ks;k<=m->ke;k++)for(int j=m->js;j<=m->je;j++){
   for(int i=m->is;i<=m->ie;i++){
    double vol=c->GetCellVolume(k,j,i),v[3];float b[9];
    for(int l=0;l<5;l++)b[l]=u(l,k,j,i);
    xyz(c->x2v(j),c->x3v(k),u(IM1,k,j,i),u(IM2,k,j,i),u(IM3,k,j,i),v);
    sum[0]+=vol*u(IDN,k,j,i);sum[1]+=vol*u(IEN,k,j,i);sum[2]+=vol*u(IM1,k,j,i);
    for(int l=0;l<3;l++)sum[3+l]+=vol*v[l];
    for(int l=0;l<2;l++){double d=m->pscalars->s(l,k,j,i);sum[6+l]+=vol*d;b[5+l]=d;}
    b[4]=gm*(u(IEN,k,j,i)-.5*(SQR(u(IM1,k,j,i))+SQR(u(IM2,k,j,i))+SQR(u(IM3,k,j,i)))/u(IDN,k,j,i));
    b[7]=m->pscalars->s(2,k,j,i);msw+=vol*m->pscalars->s(2,k,j,i);
    b[8]=m->pscalars->s(3,k,j,i);if(fwrite(b,sizeof(float),9,f)!=9)throw std::runtime_error("write");
   }
 }
 fclose(f);f=fopen("ledger.csv",id?"a":"w");if(!f)throw std::runtime_error("ledger");
 fprintf(f,"%d,%.16g,%d",id,t/yr,n);for(double v:sum)fprintf(f,",%.16g",v);
 for(int l=0;l<45;l++)fprintf(f,",%.16g",L(l));
 fprintf(f,",%.16g\n",msw);fclose(f);L(43)+=1;
 FILE *ex=fopen("lobes.csv",id?"a":"w");if(!ex)throw std::runtime_error("lobes");
 fprintf(ex,"%d,%.16g",id,t/yr);
 for(int z=45;z<53;z++)fprintf(ex,",%.16g",L(z));
 fprintf(ex,"\n");fclose(ex);
}
}
void TimeInlet(MeshBlock*m,bool scalar){supply(m,scalar);}
Real latitude(Real x,RegionSize rs){
 double a=x*pi;
 return a+.145*sin(2*a)+.041*sin(4*a)+.007*sin(6*a);
}
// Inner 20 parent cells halved. Next 12 covered by 16 widths varying
// smoothly from half to full. Original parent faces from R=.7568 out.
Real splitradius(Real x,RegionSize rs){
 double i=x*124.,y=(i-40)/16.;
 double edge=i<=40?.5*i:(i>=56?i-24:20.+16.*(.5*y+.5*y*y*y-.25*y*y*y*y));
 return .36+.0124*edge;
}
void Mesh::InitUserMeshData(ParameterInput*pin){
 if(mesh_size.x1rat<0.) EnrollUserMeshGenerator(X1DIR,splitradius);
 EnrollUserMeshGenerator(X2DIR,latitude);
 q=pin->GetReal("problem","contrast");wedge=pin->GetInteger("problem","wedge");
 enhanced=pin->GetInteger("problem","superwind");on=pin->GetInteger("problem","jet");interval=pin->GetReal("problem","interval")*yr;
 AllocateRealUserMeshDataField(1);ruser_mesh_data[0].NewAthenaArray(53);
 for(int n=0;n<53;n++)ruser_mesh_data[0](n)=(n==41||n==42)?1.e40:0.;
 EnrollUserTimeStepFunction(stepLimit);
 EnrollUserBoundaryFunction(BoundaryFace::inner_x1,inlet);
 EnrollUserExplicitSourceFunction(source);
}
void MeshBlock::ProblemGenerator(ParameterInput*pin){
 if(wedge){
   if(block_size.nx1>160 || block_size.nx2>64 || block_size.nx3>128)throw std::runtime_error("pilot dimensions exceeded");
   if(pmy_mesh->nbtotal!=1)throw std::runtime_error("patch ledger requires single block");
   FILE*f=fopen("start.bin","rb"); if(!f)throw std::runtime_error("no initial condition");
   // Exact conservative cell averages in angular, radial and field order.
   for(int k=ks;k<=ke;k++)for(int j=js;j<=je;j++)for(int i=is;i<=ie;i++){
      double a[9];if(fread(a,sizeof(double),9,f)!=9)throw std::runtime_error("size");
      for(int l=0;l<5;l++)phydro->u(l,k,j,i)=a[l];
      for(int l=0;l<4;l++)pscalars->s(l,k,j,i)=a[5+l];
   }
   if(fgetc(f)!=EOF)throw std::runtime_error("trailing data");
   fclose(f);
   FILE *geom=fopen("geometry.csv","w");if(!geom)throw std::runtime_error("geometry");
   for(int j=js;j<=je;j++)for(int i=is;i<=ie;i++)
    fprintf(geom,"%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
       pcoord->x1f(i),pcoord->x1f(i+1),pcoord->x2f(j),pcoord->x2f(j+1),pcoord->x1v(i),pcoord->x2v(j),pcoord->GetCellVolume(ks,j,i),
       pcoord->GetFace1Area(ks,j,i),pcoord->GetFace1Area(ks,j,i+1),pcoord->GetFace2Area(ks,j,i),pcoord->GetFace2Area(ks,j+1,i),pcoord->GetFace3Area(ks,j,i));
   fclose(geom);
   auto &ledger=pmy_mesh->ruser_mesh_data[0];
   ledger(43)=std::round(pmy_mesh->time/interval);
   snapshot(this,0,pmy_mesh->time);return;
 }
 auto &u=phydro->u;
 for(int k=ks;k<=ke;k++)for(int j=js;j<=je;j++){
  const double g=angular(pcoord->x2f(j),pcoord->x2f(j+1));
  for(int i=is;i<=ie;i++){
    double a=pcoord->x1f(i),b=pcoord->x1f(i+1);
    // Mean mass flux over the volume in each spherical cell. Gaussian quadrature.
    double r=(a+b)/2,h=(b-a)/std::sqrt(12.);
    double w=.5*(smooth((r+h-.16)/.34)+smooth((r-h-.16)/.34));
    double d=munit*1.e-5*(.06*(1-w)+g*w)*3./(4*pi*.15*(a*a+a*b+b*b));
    u(IDN,k,j,i)=d;u(IM1,k,j,i)=d*.15;u(IM2,k,j,i)=u(IM3,k,j,i)=0;
    u(IEN,k,j,i)=d*(T0/Tu/gm+.5*.15*.15);
    // Lagrangian label, dynamically passive. Same initial radii in both runs.
    pscalars->s(1,k,j,i)=0;pscalars->s(2,k,j,i)=0;pscalars->s(0,k,j,i)=d*std::max(0.,std::min(1.,(.84-a)/(b-a)));
  }
 }

}
void Mesh::UserWorkInLoop(){
 if(!wedge)return;
 auto &L=ruser_mesh_data[0];
 static FILE*stepfile=fopen("dt.bin","ab");double z[5]={time/yr,dt/yr,L(0),L(1),L(2)};
 if(!stepfile||fwrite(z,sizeof(double),5,stepfile)!=5)throw std::runtime_error("dt");
 if(ncycle%10==0)fflush(stepfile);
 if(time+dt>=L(43)*interval-1.e-12)snapshot(my_blocks(0),ncycle+1,time+dt);
}
