// Inertial descent for the spherical packing epigraph. A moving neighbour
// list is filtered by a second, much thinner list during fine continuation.
// The cutoff is solved by a scalar Newton iteration on piecewise linear mass.
// No network access. The host still must verify the final bytes independently.
#include <cmath>
#include <algorithm>
#include <vector>
#include <numeric>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using V=std::vector<double>;
struct Edge {int i,j;};

template<int D> struct Engine {
    int n,l;
    double base,gap,skin,thin,lower,outer;
    V x,v,y,g,ref,outref,best,z;
    std::vector<Edge> wide,pairs;
    double best_mu=2.,cut=0.,high=2.;
    Engine(double* t,int n,int d,double b):n(n),l(n*D),base(b),gap(1.-b),
            x(l),v(l),y(l),g(l),best(l){
        for(int i=0;i<n;i++)
            for(int j=0;j<d;j++)x[i*D+j]=t[i*d+j];
        norm(x);
    }
    static inline double dot(const double* a,const double* b){
        double f=0.;
        for(int k=0;k<D;k++)f+=a[k]*b[k];
        return f;
    }
    inline void norm(V& a){
        for(int i=0;i<l;i+=D){
            double r=1./sqrt(dot(&a[i],&a[i]));
            for(int k=0;k<D;k++)a[i+k]*=r;
        }
    }
    bool outdated(const V& anchor,const V& a,double delta){
        if(anchor.empty())return true;
        double q=delta*delta;
        for(int i=0;i<l;i+=D){
            double sum=0.;
            for(int k=0;k<D;k++){double t=a[i+k]-anchor[i+k];sum+=t*t;}
            if(sum>=q)return true;
        }
        return false;
    }
    void build(const V& a,double p,double window){
        // A discarded edge cannot enter above 'lower' until a point has
        // moved at least 'thin' in chordal distance. The outer index is
        // only used to accelerate rebuilding the inner list.
        lower=base-gap*window;
        thin=sqrt(2.*gap)*std::clamp(0.17*sqrt(p),1.2e-6,1.e-3);
        double r=sqrt(2.*(1.-lower))+2.*thin;
        double lim=1.-.5*r*r-1.e-14;
        if(outref.empty() || outer>lim || outdated(outref,a,skin)){
            skin=sqrt(2.*gap)*(D<=8?.012:.0025);
            outer=std::min(lim,base-gap*(D<=8?.012:.003));
            double r2=sqrt(2.*(1.-outer))+2.*skin;
            double minimum=1.-.5*r2*r2-1.e-14;
            wide.clear();outref=a;
            for(int i=0;i<l;i+=D)
                for(int j=i+D;j<l;j+=D)
                    if(dot(&a[i],&a[j])>minimum)wide.push_back({i,j});
        }
        ref=a;pairs.clear();
        for(auto e:wide)if(dot(&a[e.i],&a[e.j])>lim)pairs.push_back(e);
        z.resize(pairs.size());
    }
    double gradient(const V& a,double p,double P){
        if(outdated(ref,a,thin))build(a,p,std::max(64.*p,3.e-6));
        double c=cut;
        for(int retry=0;;retry++){
            high=-4.;
            for(size_t e=0;e<pairs.size();e++){
                auto [i,j]=pairs[e];
                high=std::max(high,z[e]=dot(&a[i],&a[j])-base);
            }
            if(!pairs.empty()){
                c=std::min(c,high);
                for(int step=0;step<40;step++){
                    double mass=0.,num=0.;
                    for(auto u:z){
                        mass+=std::max(0.,u-c);
                        num+=double(u>=c);
                    }
                    double old=c;c+=(mass-P)/num;
                    if(std::abs(c-old)<4.e-19+4.e-15*std::abs(c))break;
                }
                if(c+base>lower+2.e-14 || pairs.size()==size_t(n)*(n-1)/2)break;
            }
            build(a,p,retry?4./gap:std::max(.002,-1.2*c/gap+.0002));
        }
        cut=c;
        if(high+base<best_mu){best_mu=base+high;best=a;}
        std::fill(g.begin(),g.end(),0.);
        double energy=0.;
        for(size_t e=0;e<pairs.size();e++){
            double w=z[e]-c;
            if(w<=0.)continue;
            auto [i,j]=pairs[e];
            energy+=w*w;
            for(int u=0;u<D;u++){
                g[i+u]+=w*a[j+u];
                g[j+u]+=w*a[i+u];
            }
        }
        return P*c+.5*energy;
    }
    struct Pair {
        // Step and change in gradient need only define a subspace. Keeping
        // them in single precision reduces bandwidth while forces, points
        // and line searches continue to use double precision.
        std::vector<float> s,u;
        double alpha=0.,inv=0.;
        Pair(int n):s(n),u(n){}
        double update(const V& step,const V& old,const V& diff,const V& g) {
            double sy=0.,yy=0.;
            for(size_t i=0;i<s.size();i++) {
                double a=step[i]-old[i],b=diff[i]-g[i];
                s[i]=float(a);u[i]=float(b);
                sy+=a*b;yy+=b*b;
            }
            if(sy>1e-12*yy && yy>1.e-45){
                inv=1./sy;return sy/yy;
            }
            inv=0.;return 0.;
        }
        void back(V& v) {
            double a=0.;
            for(size_t i=0;i<s.size();i++)a+=s[i]*v[i];
            alpha=inv*a;
            for(size_t i=0;i<s.size();i++)v[i]-=alpha*u[i];
        }
        void forward(V& v){
            double b=0.;
            for(size_t i=0;i<s.size();i++)b+=u[i]*v[i];
            double q=alpha-b*inv;
            for(size_t i=0;i<s.size();i++)v[i]+=q*s[i];
        }
    };
    void tangent(const V& a,V& grad){
        for(int i=0;i<l;i+=D){
            double w=dot(&a[i],&grad[i]);
            for(int k=0;k<D;k++)grad[i+k]-=w*a[i+k];
        }
    }
    void bfgs(int d,double p,int steps,int M,int span){
        if(!ref.empty()){
            base=best_mu;gap=1.-base;ref.clear();cut=0.;
        }
        double P=p*n*(d-1)*gap;
        V oldg(l),anchorX(l),anchorG(l);
        std::vector<Pair>mem(M,Pair(l));
        Pair coarse(l);
        int depth=0,head=0;
        double scale=.20/gap,f=gradient(x,p,P);
        tangent(x,g);
        for(int it=0;it<steps;it++){
            if(span && it%span==0){
                if(it)coarse.update(x,anchorX,g,anchorG);
                anchorX=x;anchorG=g;
            }
            v=g;
            for(int j=1;j<=depth;j++)mem[(head+M-j)%M].back(v);
            if(coarse.inv)coarse.back(v);
            for(auto& t:v)t*=scale;
            if(coarse.inv)coarse.forward(v);
            for(int j=depth;j>=1;j--)mem[(head+M-j)%M].forward(v);
            tangent(x,v);
            double slope=std::inner_product(g.begin(),g.end(),v.begin(),0.);
            if(slope<1e-32*P)break;
            double step=1.,fz=0.;
            oldg.swap(g);
            for(int ls=0;;ls++){
                for(int i=0;i<l;i+=D){
                    double temp[D];
                    for(int k=0;k<D;k++)temp[k]=x[i+k]-step*v[i+k];
                    double a=1./sqrt(dot(temp,temp));
                    for(int k=0;k<D;k++)y[i+k]=a*temp[k];
                }
                fz=gradient(y,p,P);
                if(fz<=f-1e-4*step*slope+P*2e-17)break;
                if(ls>=12)return;
                step*=std::clamp(.5*step*slope/(fz-f+step*slope),.1,.5);
            }
            tangent(y,g);
            double s=mem[head].update(y,x,g,oldg);
            if(s>0.){
                scale=std::clamp(s,.01/gap,3./gap);
                head=(head+1)%M;depth=std::min(M,depth+1);
            }else if(depth==M)--depth;
            x.swap(y);f=fz;
        }
    }
    // A FISTA-like position update damps fast modes. The small scales
    // of the last continuation steps benefit from high momentum.
    void run(int d,double p,int steps,double beta,double rate,double carry){
        double P=p*n*(d-1)*gap;
        if(!ref.empty()){
            base=best_mu;gap=1.-base;
            ref.clear();
        }
        for(auto& w:v)w*=carry;
        double dt=rate/gap;
        double f=gradient(x,p,P);
        int stable=0,restarts=0;
        for(int it=0;it<steps;it++){
            // Predict on the product of unit spheres.
            for(int i=0;i<l;i+=D){
                double temp[D];
                for(int k=0;k<D;k++)temp[k]=x[i+k]+beta*v[i+k];
                double r=1./sqrt(dot(temp,temp));
                for(int k=0;k<D;k++)y[i+k]=r*temp[k];
            }
            double trial=gradient(y,p,P);
            double slope=0.,motion=0.;
            // Trial blow-up is small at high accuracy but must still
            // trigger a smaller time step, hence scale it by P.
            if(trial>f+P*(std::max(2.e-16,1.0e-5*p*gap)+.05*std::abs(f/P-cut))){
                if(++restarts>=30)return;
                dt*=.62;stable=0;
                std::fill(v.begin(),v.end(),0.);
                continue;
            }
            f=trial;
            for(int i=0;i<l;i+=D){
                double rg=dot(&g[i],&y[i]);
                double zz[D];
                for(int k=0;k<D;k++){
                    double gg=g[i+k]-rg*y[i+k];
                    zz[k]=y[i+k]-dt*gg;
                    slope+=v[i+k]*gg;
                }
                double r=1./sqrt(dot(zz,zz));
                for(int k=0;k<D;k++){
                    v[i+k]=r*zz[k]-x[i+k];
                    x[i+k]=r*zz[k];
                    motion+=v[i+k]*v[i+k];
                }
            }
            if(slope>0. && stable>25){
                std::fill(v.begin(),v.end(),0.);
                stable=0;
            }
            if(++stable%460==0)dt=std::min(rate/gap,dt*1.13);
            if(motion<3e-34*n && it>20)break;
        }
        gradient(x,p,P);
    }
};

template<int D> double apply(double* arr,int n,int d,double b,int count,const double* opts,double* trace){
    Engine<D> s(arr,n,d,b);
    for(int i=0;i<count;i++){
        const double* p=opts+i*5;
        if(p[2]<0.)s.bfgs(d,p[0],int(p[1]),int(-p[2]),int(p[3]));
        else s.run(d,p[0],int(p[1]),p[2],p[3],p[4]);
        trace[i]=s.best_mu;
    }
    for(int i=0;i<n;i++)
        for(int j=0;j<d;j++)arr[i*d+j]=s.best[i*D+j];
    return s.best_mu;
}

API double inertia(double* arr,int n,int d,double b,int count,const double* opts,double* trace){
    if(n<2 || d<3 || d>32 || count<1 || b>=1.)return 2.;
    switch((d+3)/4){
#define CHOICE(K) case K: return apply<4*K>(arr,n,d,b,count,opts,trace)
        CHOICE(1);CHOICE(2);CHOICE(3);CHOICE(4);
        CHOICE(5);CHOICE(6);CHOICE(7);CHOICE(8);
#undef CHOICE
    }
    return 2.;
}
