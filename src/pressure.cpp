// A sparse smooth minimax solver for packs of freely moving unit vectors.
// Compile with g++ -std=c++17 -O3 -march=native -ffast-math -shared (-fPIC on Linux).
#include <algorithm>
#include <cmath>
#include <vector>
#include <numeric>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
using Vec = std::vector<double>;

static inline double inner(const Vec& x, const Vec& y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
}
static inline void add(Vec& x, double a, const Vec& y) {
    for (size_t k=0;k<x.size();++k) x[k] += a*y[k];
}

struct Edge { int i,j; };
struct History {
    Vec s,y;
    double inv,alpha;
    History(int n):s(n),y(n){}
};

template<int D> struct Solver {
    int n,l;
    int fixed_count=0;
    const double* fixed=nullptr;
    const double* offsets=nullptr;
#ifdef VARY_RADII
    const double* slack=nullptr;
#endif
    double base, gap;
    std::vector<Edge> pairs;
    Vec ref,dots,best;
#ifdef DUAL_UPDATE
    // Diagonal and lower triangle remain unused. Row-major indexing lets
    // the narrow neighbour list change without reindexing the multipliers.
    Vec weights;
    std::vector<int> positive;
    double max_multiplier=0.;
    void update(const Vec& x,double P) {
        Vec scratch(l);
        eval(x,P,scratch);
        for (int k:positive)weights[k]=0.;
        positive.clear();
        max_multiplier=0.;
        for(size_t e=0;e<pairs.size();++e) {
            if(dots[e]<=last_cut)continue;
            auto [i,j]=pairs[e];
            int k=(i/D)*n+(j/D);
            weights[k]=(dots[e]-last_cut)/P;
            positive.push_back(k);
            max_multiplier=std::max(max_multiplier,weights[k]);
        }
    }
#endif
#ifdef BLOCK_METRIC
    Vec inverse,work;
    double damping=.01;
    int refresh=72;
    // Local Gram of the active neighbours.  The curvature in directions
    // normal to the old span can be orders of magnitude smaller than that
    // within the span.  Invert each tangent block once per window.
    void metric(const Vec& x){
        inverse.assign(l*D,0.);
        const int n2=n*D;
        for(size_t e=0;e<pairs.size();e++){
            if(dots[e]<=last_cut)continue;
            auto [i,j]=pairs[e];
            for(int pass=0;pass<2;pass++){
                if(i<n2 && j<n2){
                    double* A=inverse.data()+i*D;
                    const double* z=x.data()+j;
                    for(int u=0;u<D;u++)
                        for(int v=0;v<=u;v++)A[u*D+v]+=z[u]*z[v];
                }
                std::swap(i,j);
            }
        }
        for(int i=0;i<l;i+=D){
            double *A=inverse.data()+i*D;
            double L[D*D]={},v[D]={};
            double trace=0.;
            for(int u=0;u<D;u++)trace+=A[u*D+u];
            for(int u=0;u<D;u++){
                A[u*D+u]+=damping*std::max(1.,trace/D);
                for(int j=0;j<=u;j++){
                    double w=A[u*D+j];
                    for(int a=0;a<j;a++)w-=L[u*D+a]*L[j*D+a];
                    L[u*D+j]=(j==u)?std::sqrt(w):w/L[j*D+j];
                }
            }
            // Invert L, then form (L^-1)^T L^-1 and remove the
            // normal direction exactly in that inverse metric.
            for(int u=0;u<D;u++){
                double f=1./L[u*D+u];
                for(int j=0;j<u;j++){
                    double w=0.;
                    for(int a=j;a<u;a++)w+=L[u*D+a]*L[a*D+j];
                    L[u*D+j]=-f*w;
                }
                L[u*D+u]=f;
            }
            for(int u=0;u<D;u++)for(int j=0;j<=u;j++){
                double w=0.;
                for(int a=u;a<D;a++)w+=L[a*D+u]*L[a*D+j];
                A[u*D+j]=A[j*D+u]=w;
            }
            double p=0.;
            for(int u=0;u<D;u++){
                for(int j=0;j<D;j++)v[u]+=A[u*D+j]*x[i+j];
                p+=v[u]*x[i+u];
            }
            for(int u=0;u<D;u++)
                for(int j=0;j<D;j++)A[u*D+j]-=v[u]*v[j]/p;
        }
    }
    void multiply(Vec& v) {
        for(int i=0;i<l;i+=D){
            double z[D]={};
            const double *A=inverse.data()+i*D;
            for(int u=0;u<D;u++)
                for(int j=0;j<D;j++)z[u]+=A[u*D+j]*v[i+j];
            for(int u=0;u<D;u++)v[i+u]=z[u];
        }
    }
#endif
    double skin2, floor_cos, last_cut, best_mu=2.;
    Solver(int n,double b):n(n),l(n*D),base(b),gap(1-b),best(l),last_cut(0.){}
    void normalize(Vec& x) {
        for (int i=0;i<l;i+=D) {
            double r=0.;
            for (int a=0;a<D;a++) r+=x[i+a]*x[i+a];
            r=1./std::sqrt(r);
            for (int a=0;a<D;a++) x[i+a]*=r;
        }
    }
    void tangent(const Vec& x, Vec& v) {
        for (int i=0;i<l;i+=D) {
            double r=0.;
            for (int a=0;a<D;a++) r+=x[i+a]*v[i+a];
            for (int a=0;a<D;a++) v[i+a]-=x[i+a]*r;
        }
    }
    inline double dot(const Vec& x,int i,int j) {
        const double* y=j>=l?fixed+(j-l):x.data()+j;
        double r=0.;
        for (int a=0;a<D;a++) r+=x[i+a]*y[a];
#ifdef VARY_RADII
        // The coordinates remain unit vectors. Add a temporary allowance
        // to the cosines of all contacts involving the growing vertices.
        if(slack)r-=slack[i/D]+slack[j/D];
#endif
        return offsets?r+offsets[(i/D)*n+j/D]:r;
    }
    void build(const Vec& x,double window) {
        // Omitted pairs are farther away than the cutoff radius plus two skins.
        ref=x; pairs.clear();
        floor_cos=base-window*gap;
        double skin=std::sqrt(2.*gap)*(D<=4?.08:(D<=9?.045:(D<=15?.022:.009)));
        skin2=skin*skin;
        double radius=std::sqrt(2.*(1.-floor_cos))+2*skin;
        double minimum=offsets?-10.:1.-0.5*radius*radius-1e-14;
#ifdef VARY_RADII
        // Build on geometric distances only. The slack is nonnegative
        // and may be decreased in subsequent stages without rebuilding.
        const double* prev=slack;slack=nullptr;
#endif
        for (int i=0;i<l;i+=D)
            for (int j=i+D;j<l+fixed_count*D;j+=D)
                if (dot(x,i,j)>minimum) pairs.push_back({i,j});
#ifdef VARY_RADII
        slack=prev;
#endif
        dots.resize(pairs.size());
    }
    bool stale(const Vec& x) {
        if(ref.empty()) return true;
        if(offsets) return false;
        for (int i=0;i<l;i+=D) {
            double r=0.;
            for (int a=0;a<D;a++) {double t=x[i+a]-ref[i+a];r+=t*t;}
            if (r>=skin2) return true;
        }
        return false;
    }
    // Minimize P*t + sum(max(0, dot-t)^2)/2 jointly in the points and t.
    // Solve for t exactly at every evaluation by projecting onto the simplex.
    double eval(const Vec& x, double P, Vec& g) {
        if (stale(x)) build(x,(D<=9?.07:(D<=15?.035:.012))+std::min(.3,2.*P/(n*gap)));
        double high=-2.,c=last_cut;
#ifdef DUAL_UPDATE
        double truth=-2.;
#endif
        for (int retry=0;;++retry) {
            high=-2.;
            for (size_t e=0;e<pairs.size();e++) {
                auto [i,j]=pairs[e];
#ifdef DUAL_UPDATE
                double t=dot(x,i,j)-base;
                truth=std::max(t,truth);
                dots[e]=t+P*weights[(i/D)*n+(j/D)];
                high=std::max(high,dots[e]);
#else
                dots[e]=dot(x,i,j)-base; high=std::max(high,dots[e]);
#endif
            }
            if (!pairs.empty()) {
                c=std::min(c,high);
                for(int it=0;it<50;it++) {
                    double mass=0.,active=0.;
                    for (double v:dots) {
                        mass+=std::max(v-c,0.);
                        active+=double(v>=c);
                    }
                    double next=c+(mass-P)/active;
                    if (std::abs(next-c)<1e-18+1e-14*std::abs(c)) {c=next;break;}
                    c=next;
                }
#ifdef DUAL_UPDATE
                if (c+base>floor_cos+1e-13+P*max_multiplier || pairs.size()==size_t(n)*(n-1)/2) break;
#else
                if (c+base>floor_cos+1e-13 || pairs.size()==size_t(n)*(n-1+2*fixed_count)/2) break;
#endif
            }
            build(x,retry?4./gap:std::max(.3, -c/gap+.1));
        }
        last_cut=c;
#ifdef DUAL_UPDATE
        high=truth;
#endif
        if (high+base<best_mu) {best_mu=high+base;best=x;}
        std::fill(g.begin(),g.end(),0.);
        double f=0.;
        for (size_t e=0;e<pairs.size();e++) {
            double w=dots[e]-c;
            if(w<=0.) continue;
            f+=w*w;
            auto [i,j]=pairs[e];
            if(j>=l){
                const double* y=fixed+(j-l);
                for(int a=0;a<D;a++)g[i+a]+=w*y[a];
            } else
                for (int a=0;a<D;a++) {
                    g[i+a]+=w*x[j+a];g[j+a]+=w*x[i+a];
                }
        }
        tangent(x,g);
        return P*c+.5*f;
    }
    void relax(Vec& x,double P,int steps) {
        constexpr int M=9;
        std::vector<History> mem(M,History(l));
        Vec z(l),g(l),h(l),v(l);
        double f=eval(x,P,g), scale=.23/gap;
        int depth=0,head=0;
        for (int it=0;it<steps;it++) {
#ifdef BLOCK_METRIC
            if(it%refresh==0)metric(x);
#endif
            v=g;
            for(int j=1;j<=depth;j++) {
                History& m=mem[(head+M-j)%M];
                m.alpha=m.inv*inner(m.s,v); add(v,-m.alpha,m.y);
            }
#ifdef BLOCK_METRIC
            tangent(x,v);
            multiply(v);
#endif
            for(double& t:v)t*=scale;
            for(int j=depth;j>=1;j--) {
                History& m=mem[(head+M-j)%M];
                double beta=m.inv*inner(m.y,v); add(v,m.alpha-beta,m.s);
            }
            tangent(x,v);
            double slope=inner(v,g);
            if(slope<1e-32*P)break;
            double step=1.,fz=0.;
            for(int ls=0;;ls++) {
                z=x; add(z,-step,v); normalize(z); fz=eval(z,P,h);
                if(fz<=f-1e-4*step*slope+P*2e-17) break;
                if(ls>=12) return;
                step*=std::clamp(.5*step*slope/(fz-f+step*slope),.1,.5);
            }
            History& m=mem[head];
            for(int k=0;k<l;k++){m.s[k]=z[k]-x[k];m.y[k]=h[k]-g[k];}
            double sy=inner(m.s,m.y), yy=inner(m.y,m.y);
#ifdef BLOCK_METRIC
            work=m.y;
            multiply(work);
            yy=std::max(1.e-8*yy,inner(work,m.y));
#endif
            if (sy>1e-12*yy && yy>1e-40) {
                m.inv=1./sy;
                scale=std::clamp(sy/yy,.01/gap,3./gap);
                head=(head+1)%M;depth=std::min(M,depth+1);
            } else if(depth==M) --depth;
            x.swap(z);g.swap(h);f=fz;
        }
    }
};
#if !defined(BLOCK_METRIC) && !defined(DUAL_UPDATE) && !defined(VARY_RADII)
template<int D> double run(double* data,int n,double base,int count,const double* pressures,const int* iters,double* curve,int nf=0,const double* fixed=nullptr,const double* offsets=nullptr){
    Solver<D> s(n,base);Vec x(data,data+n*D);s.normalize(x);
    s.fixed_count=nf;s.fixed=fixed;s.offsets=offsets;
    for(int i=0;i<count;i++){
        s.relax(x,pressures[i]*n*(D-1)*(1.-base),iters[i]);
        curve[i]=s.best_mu;
    }
    std::copy(s.best.begin(),s.best.end(),data);
    return s.best_mu;
}
EXPORT double anchored(double* data,int n,int d,double base,int count,const double* pressures,const int* iters,double* curve,int nf,const double* fixed){
    if(n<1 || n+nf<2 || count<1 || base>=1.)return 2.;
    switch(d){
#define CASE(D) case D: return run<D>(data,n,base,count,pressures,iters,curve,nf,fixed)
        CASE(3); CASE(4); CASE(5); CASE(6); CASE(7); CASE(8); CASE(9); CASE(10); CASE(11); CASE(12);
        CASE(13); CASE(14); CASE(15); CASE(16); CASE(17); CASE(18); CASE(19); CASE(20); CASE(21); CASE(22);
        CASE(23); CASE(24); CASE(25); CASE(26); CASE(27); CASE(28); CASE(29); CASE(30); CASE(31); CASE(32);
#undef CASE
        default: return 2.;
    }
}
EXPORT double pressure(double* data,int n,int d,double base,int count,const double* pressures,const int* iters,double* curve){
    return anchored(data,n,d,base,count,pressures,iters,curve,0,nullptr);
}
EXPORT double shifted(double* data,int n,int d,double base,int count,const double* pressures,const int* iters,double* curve,const double* offsets){
    if(n<2 || count<1 || base>=1.)return 2.;
    switch(d){
#define PICK(D) case D: return run<D>(data,n,base,count,pressures,iters,curve,0,nullptr,offsets)
        PICK(3); PICK(4); PICK(5); PICK(6); PICK(7); PICK(8); PICK(9); PICK(10); PICK(11); PICK(12);
        PICK(13); PICK(14); PICK(15); PICK(16); PICK(17); PICK(18); PICK(19); PICK(20); PICK(21); PICK(22);
        PICK(23); PICK(24); PICK(25); PICK(26); PICK(27); PICK(28); PICK(29); PICK(30); PICK(31); PICK(32);
#undef PICK
        default:return 2.;
    }
}
#endif
