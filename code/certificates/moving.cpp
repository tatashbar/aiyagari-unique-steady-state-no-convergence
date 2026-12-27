// All differences are upper bounds in fixed-point units.
#include <algorithm>
#include <cassert>
#include <cmath>
using namespace std;
using I=long long;
constexpr I S=10000000;
constexpr int L=25;
I up(I a,I b){assert(b>0);return a/b+(a%b>0);}
I mul(I a,I b){return up(a*b,S);}
I ex(I a){assert(0<=a && a<S);return S+up(S*a,2*(S-a));}
struct Box{I d[L][L];};
struct Search{
int n,count,limit;
I P,N,a,m,e,w,x,eta,lo,nu,nlo,E,E0,E1,H,Z,Z0,dr,dp;
I *weights;
bool visit(Box b){
 if(++count>limit)return false;
 auto &d=b.d;
 for(int step=0;step<20;step++){
  bool change=false;
  auto put=[&](int i,int j,I v){if(d[i][j]>v){d[i][j]=v;change=true;}};
  for(int k=0;k<n;k++){
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    I v=d[i][k]+d[k][j];if(v< -S || (i==j && v<0))return true;
    d[i][j]=min(d[i][j],v);
   }
  }
  for(int i=0;i<n;i++){
   int j=(i+1)%n,t=(i+n-1)%n;
   I U=min(E,E0+mul(E1,d[i][0])),z=i?Z:Z0;
   auto lift=[&](I v){return mul(v,v>0?H:z);};
   auto back=[&](I v){return up(v*S,v>0?z:H);};
   put(j,i,lift(d[i][t])+U);
   put(t,i,back(d[i][j]+U));
   put(j,0,d[i][0]+lift(d[i][0]+d[0][t])+U);
   put(t,0,d[i][0]+back(d[i][0]+d[0][j]+U));
   auto mean=[&](I v){return up((d[0][j]+U)*S+v*d[0][t],S+v);};
   put(0,i,max(mean(H),mean(z)));
   if(d[0][i]+d[i][0]<0 || d[j][i]+d[i][j]<0 || d[i][t]+d[t][i]<0)return true;
  }
  I u[L][L],row[L]={},q[L][L]={},yl[L]={},yh[L]={},tl[L]={},bl[L]={},dl[L]={},dh[L]={};
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   I v=d[i][j];u[i][j]=v*(v>=0?nu:nlo);row[i]+=u[i][j];
   I f=v*(v>=0?eta:lo);dh[i]+=f;dl[j]+=f;
  }
  for(int i=0;i<n;i++){
   I h=0;
   for(int z=1;z<n;z++){
    int s=(i+1-z+n)%n;
    h+=row[s];
    for(int t=s;t!=i;){t=(t+1)%n;h-=u[s][t]+u[t][s];}
    int j=(i+n-z)%n;
    q[i][j]=up(h,n*S);
    I y=d[i][j]+q[i][j];
    yl[i]=max(yl[i],y);yh[j]=max(yh[j],y);
    tl[z]=max(tl[z],y);bl[n-z]=max(bl[n-z],q[i][j]);
   }
  }
  for(int i=0;i<n;i++){
   int j=(i+1)%n;
   I U=max(0LL,d[i][j]),C=N+mul(dr,d[0][i]),W=P+mul(dp,d[0][i]);
   I Cr=C+mul(w,U);
   I inc=0,dec=0,ib=0,db=0;
   I threshold[2]={},squares[2]={};
   auto mixed=[&](I Y,I V,bool plus){
    if(weights[0]==0 || V==0)return V;
    I tau=V*3/5, sum=0;
    for(int k=1;k<n;k++){
     int h=(i+k)%n;
     I l=plus?q[h][i]+bl[k]:q[i][h]+bl[n-k];
     I u=max(0LL,min(V,mul(e,l))-tau);
     sum+=mul(weights[k],mul(u,u));
    }
    threshold[plus]=tau;squares[plus]=sum;
    I disc=(tau+Y)*(tau+Y)+S*sum;
    I t=I(sqrt(double(disc)))+1;
    assert(t*t>=disc);
    return min(V,mul(m,Y)+up(tau-Y+t,2));
   };
   I Vf=0,Vr=0,Y=0;
   for(int z=1;z<n;z++){
    int t=(i+z)%n;
    Vf=max(Vf,mul(e,bl[z]+q[t][i]));
    Vr=max(Vr,mul(e,bl[n-z]+q[i][t]));
    Y=max(Y,tl[z]);
   }
   I F=mixed(Y,Vf,true),R=mixed(Y,Vr,false);
   I scale=ex(mul(w,Y+F));
   inc=mul(scale,mul(S-m,Y)+F);ib=mul(scale,F);
   dec=mul(S-m,Y)+R;db=R;
   auto chord=[&](I c,I save,I A,I B){
    return mul(A,c)+mul(up((B-A)*m,S-m),max(0LL,save));
   };
   I rd=up(dl[i],n*S),rh=up(dh[i],n*S);
   I ab=max(rd,rh);
   if(ab<0)return true;
   I err=mul(mul(x,ab),mul(ab,ex(mul(x,ab))));
   I f=rd+err+mul(mul(S-m,W),yl[i])+chord(C,a,inc,ib);
   I g=rh+mul(mul(S-m,W),mul(yh[i],ex(mul(w,yh[i]))))+chord(Cr,a-mul(w,U),dec,db);
   I rent=S+mul(mul(x,max(0LL,rd)),ex(mul(x,max(0LL,rd))));
   for(int side=0;side<2;side++){
    bool plus=side!=0;
    I v=plus?Vf:Vr,c=plus?C:Cr,save=plus?a:max(0LL,a-mul(w,U));
    if(c<0 || (!plus && weights[n+1]==0))continue;
    I pressure=mul(S-m,W);
    if(!plus)pressure=mul(pressure,ex(mul(w,yh[i])));
    I cash=mul(S-m,c)+mul(-m,save);
    for(int nd=1;nd<=5;nd++){
     I slope=nd*S/20;
     if(!plus && slope>weights[n+1])break;
     I height=0,gap=0;
     for(int s=0;s<n;s++){
      I y=plus?d[i][s]+q[i][s]:d[s][i]+q[s][i];
      gap=max(gap,y-slope*((i+n-s)%n));
      for(int z=0;z<n;z++)
       height=max(height,y+tl[plus?z:(n-z)%n]-slope*((i+z+n-s)%n));
     }
     assert(height>=gap);
     I factor=plus?ex(mul(w,height+v)):S;
     I base=mul(mul(weights[n],slope),rent);
     if(plus)base=mul(base,ex(mul(w,slope)));
     auto value=[&](I l,bool simple){
       I T=height-l,F=v;
       if(!simple && weights[0] && v){
        I tau=threshold[side],disc=(tau+T)*(tau+T)+squares[side]*S;
        I t=I(sqrt(double(disc)))+1;
        assert(t*t>=disc);
        F=mul(m,T)+up(tau-T+t,2);
       }
       return mul(pressure,l)+mul(factor,mul(cash,T)+mul(F,c));
     };
     I cost=base+min(max(value(0,true),value(gap,true)),max(value(0,false),value(gap,false)));
     if(plus)f=min(f,rd+err+cost);
     else g=min(g,rh+cost);
    }
   }
   put(j,i,max(0LL,f));put(i,j,max(0LL,up(g*S,S-up(x*U,2*S))));
   if(d[i][j]+d[j][i]<0)return true;
  }
  if(!change)break;
 }
 I width=0;int k=0;
 for(int i=0;i<n;i++)if(width<d[i][0]+d[0][i]){width=d[i][0]+d[0][i];k=i;}
 if(width<=4)return false;
 I mid=d[k][0]-width/2;
 Box other=b;other.d[0][k]=-mid;d[k][0]=mid;
 return visit(b)&&visit(other);
}
};
extern "C" int verify(int n,int limit,I *p){
 assert(n>=3&&n<=L);
 Search v{n,0,limit,p[0],p[1],p[2],p[3],p[4],p[5],p[6],p[7],p[8],p[9],p[10],p[11],p[12],p[13],p[14],p[15],p[16],p[17],p[18],p+19};
 for(int r=1;r<n;r++){
  Box b{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)b.d[i][j]=i==j?0:S;
  b.d[0][r]=-S;
  if(!v.visit(b))return -v.count;
 }
 return v.count;
}
