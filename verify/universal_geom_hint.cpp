// Optional numerical candidate filter. All accepted witnesses are
// subsequently checked using the rational inequalities in Python.
#include <algorithm>
#include <cmath>

using std::min;
using std::max;
using std::abs;
using std::sqrt;

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif

static inline double peak(double a,double b) {return max(abs(a),abs(b));}
static inline double near_zero(double a,double b) {return max(0.,max(a,-b));}

extern "C" EXPORT int traceversion() {return 1;}
extern "C" EXPORT int mixversion() {return 1;}
extern "C" EXPORT int extraversion() {return 1;}

static inline double kernel_factor(double dim,int k,int last) {
    if(dim>=0 || k!=last || k>=-dim)return 1.;
    double d=-dim;
    return min(1.,1.-k/d+min(1./k,.5/k+1./(d-k)));
}

extern "C" EXPORT int linear(const double* v,int k0,int k1,
                            double lam,int single) {
    if ((single&1) && k0<k1) {
        for (int k=k1;k>=k0;--k) {
            if (!linear(v,k,k,lam,single&6)) return 0;
        }
        return 1;
    }
    double C=v[2],x=v[3],en=v[4],var=v[5],v2=v[6],d=abs(v[7]);
    int n=static_cast<int>(v[8]);
    bool mixed=(single&2) && lam>=0 && k0==k1 && n<=128;
    double bins[128][4];
    double M=k1*x;
    double D=v[0]+2*min(0.,lam*C);
    if (M>=.5 || D<=0 || k0<=4) return 0;
    double Dhi=v[1]+2*max(0.,lam*C);
    double gain=peak(1+lam,1+lam/(1-2*x))/D;
    double e=gain*gain*en,zl=0,zu=0,ml=1,mu=0,dm=1,R=0;
    for (int i=0;i<n;++i) {
        const double* p=v+9+i*4;
        double y=p[0],z=p[1],l=p[2],h=p[3];
        double a=1+lam/(1-2*y), b=1+lam/(1-2*z);
        double cost=-2*lam*C*(1-z)/(1-2*z);
        double rl=min(min(a*l,a*h),min(b*l,b*h))+min(0.,cost);
        double ru=max(max(a*l,a*h),max(b*l,b*h))+max(0.,cost);
        rl/=rl<0?D:Dhi;
        ru/=ru>0?D:Dhi;
        double m=k1*z;
        if(mixed) {
            bins[i][0]=k0*y;
            bins[i][1]=m;
            bins[i][2]=rl/(1+rl);
            bins[i][3]=ru/(1+ru);
        }
        if (rl<=-.5 || m*(1+ru)>=1-x) return 0;
        R=max(R,-rl);
        double cm=min(m,(1+ru)/(2*(1+2*ru)));
        if (cm*(1+ru-cm*(1+2*ru))>.5*(1-x)) return 0;
        double low=1-m+(1-2*m)*rl,high=1-m+(1-2*m)*ru;
        dm=min(dm,low);
        zl=min(zl,rl/low);
        zu=max(zu,ru/high);
        ml=min(ml,k0*y*(1+2*rl)/(1+rl));
        mu=max(mu,m*(1+2*ru)/(1+ru));
    }
    double ez=(k1-1)*e/dm;
    if (R>0) {
        double a=1-M,b=1-2*M;
        ez=min(ez,(k1-1)*e*a/((a-b*R)*(a+b*e/R)));
    }
    if (mu>=1 || ez>=1) return 0;
    double bl=max(0.,k0*(1/d-2*sqrt(var*e)));
    double bh=min(M,k1*(1/d+v2+2*sqrt(var*e)));
    if (bl>bh) return 0;
    double T=k0*(1-bh)/(1-bh/k0);
    if (T<=4) return 0;
    double osc=1/(1-mu)-1/(1-ml);
    double ym=max(1/(1-mu)-1/(1-bl),1/(1-bh)-1/(1-ml));
    double ca=(1-1./k1)*(1-bl/k1)/(1-ez);
    double cb=(1-1./k1)*(1-bl);
    double powT=T*sqrt(sqrt(T));
    constexpr double rows[5][5]={{5./3,8,2,1./3,10},{1.8,7,2,.45,10},
                                  {1.5,8.6,1.8,.2,12},{1.4,9.15,1.75,.15,12},
                                  {4./3,9.5,1.7,1./16,12}};
    const int count=(single&4)?5:3;
    for (int row_id=0;row_id<count;++row_id) {
        const auto& row=rows[row_id];
        if (cb*osc*osc*max(kernel_factor(v[7],k0,k1),row[4]/k0)>row[3]*(1-4/T)) continue;
        double f=row[0]+row[1]/powT;
        double mid=min(f*zu/(5+f),max(f*zl/(5+f),(zu+zl)/2));
        double h=max(zu-mid,mid-zl);
        double radius=ca*h*h+cb*ym*ym/k0;
        if (f*radius+5*ca*mid*mid+row[2]*ez/((1-ez)*T)<=1) return 1;
    }
    if(!mixed || bh<ml || bl>mu)return 0;
    bl=max(bl,ml);
    bh=min(bh,mu);
    double r=min(bh,max(bl,(ml+mu)/2)),k=k0;
    double ey=(mu-r)*(r-ml)/((1-ml)*(1-mu));
    double q0=(1-bh)/(k-bh),q1=(1-bl)/(k-bl);
    double ma=(1-1/k)*(1-bl/k),mb=(1-1/k)*(1-bl);
    for(int index : {4,2,6,1,8}) {
        double t=index/16.;
        double den=1-t*t*q1;
        double ee=(ez+t*t*q1*ey)/den;
        if(ee>=1)continue;
        double low=0., high=0., yl=1/(1-bl), yu=1/(1-bh);
        for(int i=0;i<n;i++) {
            double p=bins[i][0], z=bins[i][1], a=bins[i][2], b=bins[i][3];
            double l=a-t*q1, u=b-t*q0;
            low=min(low,l/(1-(l<0?z:p)*(1+a))+t/(k-bl));
            high=max(high,u/(1-(u>0?z:p)*(1+b))+t/(k-bh));
            yl=min(yl,min((1-t*a)/(1-p*(1+a)),(1-t*b)/(1-p*(1+b))));
            yu=max(yu,max((1-t*a)/(1-z*(1+a)),(1-t*b)/(1-z*(1+b))));
        }
        double yosc=yu-yl,ymx=max(yu-1/(1-bl),1/(1-bh)-yl);
        double ca1=ma/(den*(1-ee)),cb1=mb/den;
        for(int row_id=0;row_id<count;++row_id) {
            const auto& row=rows[row_id];
            if(cb1*yosc*yosc*max(kernel_factor(v[7],k0,k1),row[4]/k)>row[3]*(1-4/T))continue;
            double f=row[0]+row[1]/powT;
            double mid=min(f*high/(5+f),max(f*low/(5+f),(low+high)/2));
            double h=max(high-mid,mid-low);
            double radius=ca1*h*h+cb1*ymx*ymx/k;
            if(f*radius+5*ca1*mid*mid+row[2]*ee/((1-ee)*T)<=1)return 1;
        }
    }
    return 0;
}

extern "C" EXPORT int candidate(const double* v,int k0,int k1,
                               double L,double A,double B,double first) {
    double C=v[2],x=v[3],en=v[4],var=v[5],v2=v[6],d=abs(v[7]);
    int n=static_cast<int>(v[8]);
    double e=L-first, t=A-B;
    double b=v[0]+min(0.,e*C);
    if (b<=0 || k0<=4 || k1*x>=.5) return 0;
    double w=C*abs(t)/b;
    double S=b-w*C*abs(t);
    double stop=v[1]+max(0.,e*C);
    if (S<=0) return 0;
    double gy=peak(L,L+e*2*x/(1-2*x));
    double gt=peak(A,A+2*x*t/(1-2*x));
    double ey=(gy+w*gt)/S;
    double et=(gt+w*gy)/S;
    ey*=ey*en;
    et*=et*en;
    double zl=0,zu=0,ml=1,mu=0,dm=1,M=0;
    for (int i=0;i<n;++i) {
        const double* h=v+9+i*4;
        double x0=h[0],x1=h[1],h0=h[2],h1=h[3];
        double q=2*x1/(1-2*x1);
        double el=min(0.,q*h0)-2*C*(1-x1)/(1-2*x1);
        double eu=max(0.,q*h1);
        double al=min(L*h0,L*h1)+min(e*el,e*eu);
        double au=max(L*h0,L*h1)+max(e*el,e*eu);
        double bl=min(A*h0,A*h1)+min(t*el,t*eu);
        double bu=max(A*h0,A*h1)+max(t*el,t*eu);
        double da=w*peak(bl,bu),db=w*peak(al,au);
        double yl=1+(al-da)/(al<da?S:stop);
        double yu=1+(au+da)/(au>-da?S:stop);
        double tl=(bl-db)/(bl<db?S:stop);
        double tu=(bu+db)/(bu>-db?S:stop);
        double high=k1*x1*yu;
        if (yl<=peak(tl,tu) || high>=.5) return 0;
        M=max(M,high);
        double low=k0*x0*yl;
        double a=max(0.,-tl)/yl,b=max(0.,tu)/yl;
        zl=min(zl,-a/(1-high*(1-a*a)));
        zu=max(zu,b/(1-high*(1-b*b)));
        double r=max(a,b),s=near_zero(tl,tu);
        ml=min(ml,low*(1-r*r));
        mu=max(mu,high*(1-(s/yu)*(s/yu)));
        dm=min(dm,yl-k1*x1*(yl*yl-s*s));
    }
    if (M>.5*(1-M/k0)) return 0;
    double ez=(k1-1)*et/dm;
    if (ez>=1) return 0;
    double dev=2*sqrt(var*ey);
    double low=max(0.,k0*(1/d-dev-x*et));
    double high=min(M,k1*(1/d+dev+v2+x*ey));
    if (low>high) return 0;
    double T=k0*(1-high)/(1-high/k0);
    if (T<=4) return 0;
    double osc=1/(1-mu)-1/(1-ml);
    double ym=max(1/(1-mu)-1/(1-low),1/(1-high)-1/(1-ml));
    double ca=(1-1./k1)*(1-low/k1)/(1-ez);
    double cb=(1-1./k1)*(1-low);
    double powT=T*sqrt(sqrt(T));
    constexpr double rows[3][5]={{5./3,8,2,1./3,10},{1.8,7,2,.45,10},
                                  {1.5,8.6,1.8,.2,12}};
    for (const auto& row:rows) {
        if (cb*osc*osc*max(kernel_factor(v[7],k0,k1),row[4]/k0)>row[3]*(1-4/T)) continue;
        double coeff=row[0]+row[1]/powT;
        double mid=min(coeff*zu/(5+coeff),max(coeff*zl/(5+coeff),(zu+zl)/2));
        double h=max(zu-mid,mid-zl);
        double radius=ca*h*h+cb*ym*ym/k0;
        if (coeff*radius+5*ca*mid*mid+row[2]*ez/((1-ez)*T)<=1) return 1;
    }
    return 0;
}

// Evaluate a full list of approximate parameter choices in one call.
// The caller must still re-create and verify accepted rows over Q.
extern "C" EXPORT int screening(const double* v,const double* info,
                              const double* grid,int count,int skew,
                              int each,double offset,int conditional,int* hits) {
    const double p=info[0],var=info[1],d=info[2],m=info[3];
    const double *w=info+4,*theta=info+7,*omega=info+10;
    const double J=p*(p-1)+var,G=p-d,H=J-(m-1)*G;
    int used=0;
    for(int j=0;j<count;++j) {
        const double *row=grid+4*j;
        double L[3]={(G-H-w[1]*row[0])/(2*w[0]),row[0],
                     (G+H-w[1]*row[0])/(2*w[2])};
        double A[3],B[3],first[3];
        if(skew) {
            double r=row[1]*min(w[0]*L[0]*L[0],w[2]*L[2]*L[2]);
            if(r<=0)continue;
            A[0]=row[2]*sqrt(max(0.,L[0]*L[0]-r/w[0]));
            A[1]=row[3]*sqrt(max(0.,L[1]*L[1]+2*r/w[1]));
            A[2]=sqrt(max(0.,L[2]*L[2]-r/w[2]));
            double a=0,b=0;
            for(int k=0;k<3;++k){a+=omega[k]*A[k];b+=theta[k]*A[k];}
            b-=a;
            if(abs(b)<.05) continue;
            for(int k=0;k<3;++k) {
                B[k]=(L[k]-a*A[k])/b;
                first[k]=(A[k]-a*L[k])/b;
            }
        } else {
            double s=0;
            for(int k=0;k<3;++k)s+=w[k]*L[k]*L[k];
            double C=(w[2]*L[2]*L[2]-w[0]*L[0]*L[0]-(w[2]-w[0])*s/p)/(2*d*J/p);
            double Q=(s-2*C*G)/p;
            if(Q<=0 || L[0]*L[0]-2*C*L[0]-Q<=0)continue;
            if(!conditional && v[3]*(1+8*abs(C)/Q+9*v[3]/Q)>1)continue;
            double N=sqrt(C*C+Q);
            for(int k=0;k<3;++k) {
                B[k]=(L[k]-C)/N;
                A[k]=(C*L[k]+Q)/N+B[k]*offset;
                first[k]=1;
                L[k]+=offset;
            }
        }
        bool good=true;
        for(int k=0;k<3 && good;++k) {
            int lo=static_cast<int>(info[13+2*k]);
            int hi=static_cast<int>(info[14+2*k]);
            if(each) {
                for(int size=hi;size>=lo;--size) {
                    if(!candidate(v,size,size,L[k],A[k],B[k],first[k])) {
                        good=false;
                        break;
                    }
                }
            } else if(!candidate(v,lo,hi,L[k],A[k],B[k],first[k]))good=false;
        }
        if(good)hits[used++]=j;
    }
    return used;
}
