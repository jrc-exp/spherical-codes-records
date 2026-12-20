// OpenCL variant of the sparse anchored solver in cuda_search.py.
// Each group owns one code. Even step counts return the result in delta.
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#define PRECOND 1
#define ENTRIES (D*(D+1)/2)
#define LOWER(a,b) ((a)*((a)+1)/2+(b))
__kernel void contacts(__global const double* x,__global const int* sizes,__global const double* mu,
        __global int* lengths,__global int* adj,__global float* gap,int pitch,int deg,double window) {
    int i=get_global_id(0), b=get_global_id(1),n=sizes[b];
    if(i>=n)return;
    x+=b*pitch*D;
    double a[D];
    for(int u=0;u<D;u++)a[u]=x[i*D+u];
    double base=mu[b],inv=1./(1.-base);
    int count=0;
    for(int j=0;j<n;j++){
        double v=0.;
        for(int u=0;u<D;u++)v=fma(a[u],x[j*D+u],v);
        double rel=(v-base)*inv;
        if(i!=j && rel>=-window){
            if(count<deg){
                int ix=(b*deg+count)*pitch+i;
                adj[ix]=j;
                gap[ix]=(float)rel;
            }
            count++;
        }
    }
    lengths[b*pitch+i]=count;
}
__kernel void inverse_blocks(
    __global const float* base, __global const int* sizes,__global const int* lengths,
    __global const int* neighbours,__global const float *param,__global float *result,
    int pitch,int deg,float damping) {
    int b=get_global_id(1),i=get_global_id(0);
    if(i>=sizes[b])return;
    base+=b*pitch*D;
    neighbours+=b*pitch*deg;
    result+=b*pitch*ENTRIES;
    int count=lengths[b*pitch+i];
    float inv=1.f/param[3*b];
    float x[D],P[ENTRIES]={};
    #pragma unroll
    for(int a=0;a<D;a++) {
        x[a]=base[i*D+a];
        P[LOWER(a,a)]=1.f/damping;
    }
    for(int e=0;e<count;e++){
        int j=neighbours[e*pitch+i];
        float z[D],q[D]={},dot=0.f;
        #pragma unroll
        for(int a=0;a<D;a++){
            z[a]=base[j*D+a];
            dot=fma(x[a],z[a],dot);
        }
        #pragma unroll
        for(int a=0;a<D;a++)z[a]=(z[a]-dot*x[a])*inv;
        #pragma unroll
        for(int a=0;a<D;a++){
            #pragma unroll
            for(int k=0;k<=a;k++){
                float m=P[LOWER(a,k)];
                q[a]=fma(m,z[k],q[a]);
                if(k!=a)q[k]=fma(m,z[a],q[k]);
            }
        }
        float r=1.f;
        #pragma unroll
        for(int a=0;a<D;a++)r=fma(q[a],z[a],r);
        r=1.f/r;
        #pragma unroll
        for(int a=0;a<D;a++){
            #pragma unroll
            for(int k=0;k<=a;k++)
                P[LOWER(a,k)]=fma(-r*q[a],q[k],P[LOWER(a,k)]);
        }
    }
    #pragma unroll
    for(int a=0;a<D;a++){
        #pragma unroll
        for(int k=0;k<=a;k++)
            result[LOWER(a,k)*pitch+i]=P[LOWER(a,k)]-x[a]*x[k]/damping;
    }
}

__kernel void anchored_wide(
    __global const float* base, __global float* delta, __global const int* sizes,
    __global const int* lengths, __global const int* neighbours, __global const float* initial,
    __global const float* param, __global float* cvec, int pitch, int deg,
    float pressure, float beta, float eta, int iterations, int exact,
    __global float* scratch
#ifdef PRECOND
    ,__global const float *metric
#endif
    ) {
    int b=get_group_id(0),id=get_local_id(0);
    int n=sizes[b];
    base+=b*pitch*D;
    delta+=b*pitch*D;
    lengths+=b*pitch;
    neighbours+=b*pitch*deg;
    initial+=b*pitch*deg;
    __global float *alt=scratch+2*b*pitch*D,*velocity=alt+pitch*D;
    float scale=param[3*b],inv=1.f/scale;
    eta*=param[3*b+1];
    float c=cvec[b];
    bool previous=iterations<0;
    if(previous)iterations=-iterations;
    __local float2 sums[256];
    __local float cut;
    for(int it=0;it<iterations;it++){
        float sum=0.f,active=0.f;
        __global const float *src=(it&1)?alt:delta;
        __global float *dst=(it&1)?delta:alt;
        for(int i=id;i<n;i+=256){
            float x[D],du[D],f[D]={};
            #pragma unroll
            for(int a=0;a<D;a++){
                x[a]=base[i*D+a];
                du[a]=src[i*D+a];
            }
            int nn=lengths[i];
            for(int e=0;e<nn;e++){
                int off=e*pitch+i;
                int j=neighbours[off];
                float q=initial[off]-c;
                float curr[D];
                #pragma unroll
                for(int a=0;a<D;a++){
                    float dx=(x[a]-base[D*j+a])*inv;
                    float change=du[a]-src[D*j+a];
                    q=fma(-change,dx+.5f*change,q);
                    curr[a]=dx+change;
                }
                q=fmax(0.f,q);
                sum+=q;active+=q>0.f;
                #pragma unroll
                for(int a=0;a<D;a++)f[a]=fma(q,curr[a],f[a]);
            }
#ifdef PRECOND
            float h[D]={};
            #pragma unroll
            for(int a=0;a<D;a++){
                #pragma unroll
                for(int k=0;k<=a;k++){
                    int ix=(b*D*(D+1)/2+a*(a+1)/2+k)*pitch+i;
                    float q=metric[ix];
                    h[a]=fma(q,f[k],h[a]);
                    if(k!=a)h[k]=fma(q,f[a],h[k]);
                }
            }
            #pragma unroll
            for(int a=0;a<D;a++)f[a]=h[a];
#endif
            float radial=0.f,l2=0.f,v[D];
            #pragma unroll
            for(int a=0;a<D;a++){
                float prev=(it||previous)?velocity[i*D+a]:0.f;
                v[a]=beta*prev+eta*f[a];
                radial+=v[a]*(x[a]+scale*du[a]);
            }
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]-=radial*(x[a]+scale*du[a]);
                l2+=v[a]*v[a];
            }
            float step=fmin(1.f,1.e-4f*rsqrt(l2+1.e-35f));
            float err=0.f;
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]*=step;velocity[i*D+a]=v[a];du[a]+=v[a];
                err+=du[a]*(x[a]+.5f*scale*du[a]);
            }
            #pragma unroll
            for(int a=0;a<D;a++)dst[i*D+a]=du[a]-err*(x[a]+scale*du[a]);
        }
        sums[id]=(float2)(sum,active);
        barrier(CLK_LOCAL_MEM_FENCE | CLK_GLOBAL_MEM_FENCE);
        if(id<32){
            float2 partial=(float2)(0.f,0.f);
            for(int j=id;j<256;j+=32)partial+=sums[j];
            sums[id]=partial;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        if(id==0){
            float2 v=(float2)(0.f,0.f);
            for(int j=0;j<32;j++)v+=sums[j];
            float mass=2.f*n*(D-1);
            cut=c+.82f*(v.x-pressure*mass)/fmax(v.y,.6f*mass);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        c=cut;
    }
    if(id==0)cvec[b]=c;
}
