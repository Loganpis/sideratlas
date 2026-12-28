#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdio>
// Finite-volume luminosity redistributed over adjacent centres in both angles.
// Integrate radially through actual cell faces with four samples per radial cell.
struct Item{int index;float w;};
struct Angle{double x,y,w;};
extern "C" int build(const char*path,int W,int nr,double unit,double step,const double* t,const double* r,const double* v,int* offsets){
 FILE*fp=fopen(path,"wb");if(!fp)return -1;
 std::vector<double> acc(W*W);std::vector<int> ids;
 std::vector<Angle> rays;
 std::vector<Item> items;
 int col=0;
 for(int k=0;k<96;k++)for(int j=0;j<44;j++){
  const double dp=M_PI/48., p=dp*(k+.5), lo=j?t[j-1]:0.,hi=j==43?M_PI:t[j+1];
  for(int m=0;m<nr;m++){
   if(m%12==0){
    rays.clear();double dist=unit*r[std::min(nr,m+12)];
    int na=std::max(3,(int)ceil(dp*dist*std::min(1.,std::sin(t[j])+.11)/step));
    for(int u:{-1,1}){
     double delta=u==1?hi-t[j]:lo-t[j];
     int nt=std::max(3,(int)ceil(std::abs(delta)*dist/step));
     for(int b=0;b<nt;b++){
      double f=(b+.5)/nt, theta=t[j]+f*delta,st=std::sin(theta),ct=std::cos(theta);
      double w=st*std::abs(delta)/nt*((u==-1&&j==0)||(u==1&&j==43)?1.:1.-f);
      for(int a=-na;a<na;a++){
       double d=(a+.5)/na,phi=p+dp*d,x=st*std::cos(phi),y=st*std::sin(phi);
       rays.push_back({v[0]*x+v[1]*y+v[2]*ct,v[3]*x+v[4]*y+v[5]*ct,w*(1-std::abs(d))});
      }
     }
    }
   }
   for(double s:{.125,.375,.625,.875}){
    double R=unit*((1-s)*r[m]+s*r[m+1]);
    for(const auto& ray:rays){
     double x=W/2+R*ray.x,y=W/2+R*ray.y;int i=int(x),l=int(y);
     if(i<0||l<0||i+1>=W||l+1>=W)return -2;
     double fx=x-i,fy=y-l,w=ray.w*R*R;
     auto add=[&](int a,double val){if(val<=0)return;if(acc[a]==0)ids.push_back(a); acc[a]+=val;};
     int b=l*W+i;add(b,w*(1-fx)*(1-fy));add(b+1,w*fx*(1-fy));add(b+W,w*(1-fx)*fy);add(b+W+1,w*fx*fy);
    }
   }
   double sum=0;for(int a:ids)sum+=acc[a];
   for(int a:ids){items.push_back({a,float(acc[a]/sum)});acc[a]=0;}
   offsets[col+1]=offsets[col]+ids.size();++col;ids.clear();
  }
  if(fwrite(items.data(),sizeof(Item),items.size(),fp)!=items.size())return -3;items.clear();
 }
 return fclose(fp);
}
// Preintegrated luminosity, pressure column and angle interpolation.
// Preserve positive flux by looking up adjacent longitudes on a periodic grid.
extern "C" void apply4(int cells,int stride,const int* offsets,const Item* tab,const float* vals,float* pix,int shift,float t){
 for(int s=0;s<cells;s++){
  int i=s+shift*stride;if(i>=cells)i-=cells;
  int j=i+stride;if(j>=cells)j-=cells;
  float v[4];for(int c=0;c<4;c++)v[c]=(1-t)*vals[4*i+c]+t*vals[4*j+c];
  if(v[0]+v[1]+v[2]+v[3]==0)continue;
  for(int k=offsets[s];k<offsets[s+1];k++){
   float* out=pix+4*tab[k].index;
   for(int c=0;c<4;c++)out[c]+=tab[k].w*v[c];
  }
 }
}
