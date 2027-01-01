// Integrate out both pair decays and absorb the four triple denominators.
#include <cmath>
#include <cstddef>
#include <algorithm>
using std::sqrt;
using std::log1p;
using std::expm1;

struct Leg {
    double f, c, t, r, weight;
};

static Leg emission(double u,double v,double a,double b,double cu,double z,double y) {
    double s=1-z*z, f=z*z/s;
    double lv=a+f*v, hv=b+f*(1-v), lu=a+f*u, hu=b+f*cu;
    double h=f*(u-v), total=a+b+f;
    double length=log1p(h*total/(lv*hu));
    double t=lv/h*(-expm1(-y*length))/(std::exp(-y*length)+lv/hv);
    double r=hu/h*(-expm1(-(1-y)*length))/(std::exp(-(1-y)*length)+hu/lu);
    return {f, u*t+v*r, t,r,2*z/(s*s)*length/total};
}

extern "C" void integrate(const double *p, size_t n, double *out) {
    long double sums[15]={};
    for(size_t j=0;j<n;j++,p+=7) {
        double u=1-p[0]*p[0], v=u*p[1]*p[1], a=u*v, b=p[0]*p[0]*(1-v);
        double jac=8*p[0]*p[1]*u;
        Leg l=emission(u,v,a,b,p[0]*p[0],p[2],p[4]), m=emission(u,v,a,b,p[0]*p[0],p[3],p[5]);
        double f=l.f, g=m.f;
        double z=l.t*m.r+l.r*m.t-2*sqrt(l.t*m.r*l.r*m.t)*std::cos(M_PI*p[6]);
        double c=f*g*z, Q=1+f+g+c;
        double U=a+f*l.c, J=a+g*m.c, S=U+J, T=2*b+f+g-f*l.c-g*m.c;
        double K=(f*l.c+g*m.c)/2, H=(f*l.c-g*m.c)/2;
        double V=(u+v)/2+K, delta=sqrt(std::max(0.,V*V-a*Q));
        double beta=delta/V;
        // L, L1, L2 average 1, cos(theta), cos^2(theta) divided by x1.
        double L=0, L1=0, L2=0;

        if(beta<0.002) {
            L2=(1./3+beta*beta*(1./5+beta*beta/7))/V;
            L1=beta*L2;
            L=1/V+beta*L1;
        } else {
            L=std::log((V+delta)/sqrt(a*Q))/delta;
            L1=(V*L-1)/delta;
            L2=V*L1/delta;
        }
        double parallel=delta ? (V*K-a*((f+g)/2+c))/delta : 0;
        double Y=K*L+parallel*L1;
        double W=H*L+(delta ? (V*H-a*(f-g)/2)/delta*L1 : 0);
        double YY=K*K*L+2*K*parallel*L1+parallel*parallel*L2
                 +(K*K-a*c-parallel*parallel)*(L-L2)/2;
        double R=16*((16*V*S+10*a*a-17*a*S-38*a*c-7*a*T-6*a*Q-7*S*S)*L
            -4*(U-J)*W+YY+(-14*V+7*a+6*S)*Y+3*K+14*V+10*a-11*S);
        double weight=1440*jac*l.weight*m.weight/(Q*Q*Q);
        // First the raw sum and its untagged part, then Kira's basis with X = -x1.
        double C=b+f*(1-l.c), D=b+g*(1-m.c);
        double obs[]={R,224*V-160*K+64*a,U*J*C*D/(Q*Q*Q),
                      C*D/Q,J*D/Q,-C*D*L,-J*D*L,-D*Q*L,-J*Q*L,Q,-V,-Q*Q*L,
                      -Q*(Y+W)/2,-Q*(Y-W)/2,-Q*f*(1-l.c)*L/2};
        static_assert(sizeof(obs)/sizeof(double)==15);
        for(unsigned k=0;k<15;++k) sums[k]+=weight*obs[k];
    }
    for(unsigned k=0;k<15;++k) out[k]=sums[k]/n;
}
