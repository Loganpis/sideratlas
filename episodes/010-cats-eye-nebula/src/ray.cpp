#include <cmath>
#include <algorithm>
extern "C" int ion(int nr,int nb,const double* dr,const double* fac,const double* q0,const double* sig,const double* nh,const double* t,const double* rec,double* y,double* esc){
 int n=96*44*nr,err=0;
 for(int a=0;a<96*44;++a){
  double q[64],w[64];std::copy(q0,q0+nb,q);
  for(int j=0;j<nr;++j){
   int l=a*nr+j;
   double d=nh[l],ne=1.1*d, h=1.,p=1.,p2=0.,r[7];
   if(t[l]>30000){y[l]=1;y[l+n]=0;y[l+2*n]=1;y[l+3*n]=1.2*d;continue;}
   for(int it=0;it<400;it++){
    std::fill(r,r+7,0.);
    for(int b=0;b<nb;b++){
     double tau=d*dr[j]*((1-h)*sig[7*b]+.1*((1-p-p2)*sig[7*b+1]+p*sig[7*b+2]));
     tau=std::max(0.,tau);w[b]=-std::expm1(-tau);
     double u=q[b]*fac[j]*(tau>1e-10?w[b]/tau:1-tau*.5);
     for(int k=0;k<7;++k)r[k]+=sig[7*b+k]*u;
    }
    double v=r[0]/(r[0]+ne*rec[l]),m=r[1]/(ne*rec[n+l]),z=r[2]/(ne*rec[2*n+l]),a1=m/(1+m+m*z),a2=z*a1;
    double dif=std::abs(v-h)+std::abs(a1-p)+std::abs(a2-p2);
    h=v;p=a1;p2=a2;double mne=std::max(d*(h+.1*(p+2*p2)),1e-20);if(mne<.6*d && dif>2e-10)ne=(mne+ne)*.5;else ne=mne;
    if(dif<2e-10)break;
    if(it==399)err++;
   }
   for(int b=0;b<nb;b++)q[b]*=1-w[b];
   y[l]=h;y[n+l]=p;y[2*n+l]=p2;y[3*n+l]=ne;
   for(int k:{3,5}){
    double u=r[k]/(ne*rec[k*n+l]),v=r[k+1]/(ne*rec[(k+1)*n+l]);
    y[(k==3?4:5)*n+l]=h*(k==3?u:1.)/(1+u+u*v);
   }
  }
  for(int b=0;b<nb;b++)esc[a*nb+b]=q[b];
 }
 return err;
}
