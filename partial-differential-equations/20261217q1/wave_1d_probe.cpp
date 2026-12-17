// Diagnostic only. No rigorous error enclosure and no blow-up test.
// g++ -std=c++17 -O3 -march=native -ffp-contract=off wave_1d_probe.cpp -o probe
// ./probe 8192 0.85 9.76 61
// Initial data 1+0.6*cos(pi*x), period 2, zero velocity.
// Exploit reflection symmetry on [0,1]. Grid M must be a multiple of 256.
// Arguments: M, time step factor, end time, numerator k of probe location k/256.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
    const int M = argc>1 ? std::atoi(argv[1]) : 4096;
    const double c = argc>2 ? std::atof(argv[2]) : .85;
    const double end = argc>3 ? std::atof(argv[3]) : 9.76;
    const int k = argc>4 ? std::atoi(argv[4]) : 61;
    if (M<256 || M%256 || M>1048576 || !(c>0 && c<=1.) ||
        !(end>0 && std::isfinite(end)) || k<0 || k>256) return 1;
    using Array=std::vector<double>;
    const int loc=(M/256)*k;
    const double dx=1./M, pi=std::acos(-1.);
    Array u0(M+9), p0(M+9), us(M+9), ps(M+9), da(M+9), db(M+9), u0buf(M+1), p0buf(M+1);
    double* u=u0.data()+4;
    double* p=p0.data()+4;
    for (int i=0;i<=M;++i) u[i]=1.+.6*std::cos(pi*(i*dx));
    double t=0., old_t=0., amp=1.6, dist=0., peak=1.6;
    int count=0;
    std::printf("# M=%d c=%g x=%d/256 T=%g\n",M,c,k,end);
    std::puts("# j,zero_time,interval_from_previous,velocity");
    while (t<end) {
        const double dt=std::min(c*dx/std::max(amp,1.e-14),end-t);
        if (!(dt>0 && t+dt>t)) return 2;
        const double scale=dt/(dx*dx);
        for (int stage=0;stage<4;++stage) {
            double* v=stage ? us.data()+4 : u;
            const double* w=stage ? ps.data()+4 : p;
            for (int j=1;j<=4;++j) {v[-j]=v[j]; v[M+j]=v[M-j];}
            const double fac=(stage==1 || stage==2) ? 1./3 : 1./6;
            const double mid=stage==2 ? 1. : .5;
            // Use separate sweep for stage updates, so stencil inputs remain fixed.
            for (int i=0;i<=M;++i) {
                const double a=v[i];
                const double stencil=-1./560*((v[i-4]-a)+(v[i+4]-a))
                     +8./315*((v[i-3]-a)+(v[i+3]-a))
                     -1./5*((v[i-2]-a)+(v[i+2]-a))
                     +8./5*((v[i-1]-a)+(v[i+1]-a));
                const double du=dt*w[i], dp=scale*a*a*stencil;
                da[i]=(stage ? da[i]:0.) +fac*du;
                db[i]=(stage ? db[i]:0.) +fac*dp;
                // Scratch space for the next stage.
                u0buf[i]=du; p0buf[i]=dp;
            }
            if (stage<3) for (int i=0;i<=M;++i) {
                us[i+4]=u[i]+mid*u0buf[i]; ps[i+4]=p[i]+mid*p0buf[i];
            }
        }
        if (u[loc]!=0. && (u[loc]+da[loc])*u[loc]<=0.) {
            const double s=-u[loc]/da[loc], hit=t+dt*s;
            std::printf("%d,%.11f,%.10f,%+.9f\n",++count,hit,hit-old_t,p[loc]+s*db[loc]);
            std::fflush(stdout);
            old_t=hit;
        }
        double amax=0.;
        for (int i=0;i<=M;++i) {
            u[i]+=da[i]; p[i]+=db[i];
            amax=std::max(amax,std::abs(u[i]));
        }
        if (!std::isfinite(amax) || amax>100000.) return 3;
        dist+=dt*(amp+amax)*.5;
        amp=amax; peak=std::max(peak,amp); t+=dt;
    }
    std::printf("# t=%.6f count=%d peak=%.8g integrated_speed=%.9g\n",t,count,peak,dist);
}
