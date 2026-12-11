#include <cmath>
#include <algorithm>
extern "C" double walk(int n,double *lam,double *q,double s,double *z,double *u,double *out,double t){
 auto lp=[&](double a){double f=a*a/(s*s);for(int j=0;j<n;j++){double v=lam[j]+a*a;f+=log(v)+q[j]/v;}return -0.5*f;};
 double w=s/2,cur=lp(t);int acc=0,b=0;
 for(int i=0;i<150000;i++){
 double a=fabs(t+w*z[i]),l=lp(a);
 if(u[i]<l-cur){cur=l;t=a;b++;if(i>=50000)acc++;}
 if(i<40000 && i%100==99){w*=exp(0.5*(b/100.-0.44));b=0;}
 if(i>=50000 && i%10==9)out[(i-50000)/10]=t;
 }
 return acc/100000.;
}
