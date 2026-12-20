// Augmented Lagrangian minimax search on a product of spheres.
// For fixed nonnegative contact forces lambda summing to one, eliminate
// the epigraph variable t before minimizing the penalized primal objective.
// Return and score the best actual cosine, even if the penalty is large.
#define DUAL_UPDATE
#include "pressure.cpp"

template<int D> double augmented(double* data,int n,double base,int count,
                              const double* p,const int* iters,double* curve) {
    Solver<D> s(n,base);
    Vec x(data,data+n*D);
    s.normalize(x);
    s.weights.assign(n*n,0.);
    for(int j=0;j<count;j++) {
        double P=p[j]*(n*(D-1))*(1.-base);
        if(iters[j]<0){
            for(int k:s.positive)s.weights[k]=0.;
            s.positive.clear();s.max_multiplier=0.;
        }
        s.relax(x,P,std::abs(iters[j]));
        s.update(x,P);
        curve[j]=s.best_mu;
    }
    std::copy(s.best.begin(),s.best.end(),data);
    return s.best_mu;
}

EXPORT double dual(double* data,int n,int d,double base,int count,const double* p,
                   const int* iters,double* curve) {
    if(n<2 || n>1024 || count<1 || base>=1.)return 2.;
    switch(d) {
#define TRY_ONE(D) case D: return augmented<D>(data,n,base,count,p,iters,curve)
        TRY_ONE(3); TRY_ONE(4); TRY_ONE(5); TRY_ONE(6); TRY_ONE(7); TRY_ONE(8);
        TRY_ONE(9); TRY_ONE(10); TRY_ONE(11); TRY_ONE(12); TRY_ONE(13); TRY_ONE(14);
        TRY_ONE(15); TRY_ONE(16); TRY_ONE(17); TRY_ONE(18); TRY_ONE(19); TRY_ONE(20);
        TRY_ONE(21); TRY_ONE(22); TRY_ONE(23); TRY_ONE(24); TRY_ONE(25); TRY_ONE(26);
        TRY_ONE(27); TRY_ONE(28); TRY_ONE(29); TRY_ONE(30); TRY_ONE(31); TRY_ONE(32);
#undef TRY_ONE
        default:return 2.;
    }
}
