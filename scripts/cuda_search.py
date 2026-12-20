"""Sparse, preconditioned GPU search for spherical codes using the CUDA driver and NVRTC.

Evaluate the contact graph in double precision. Advance a float32 displacement
from the anchor, then reconstruct and score the points in double precision.
Use a separate CPU pass for final verification.
"""

import ctypes
import ctypes as ct
import glob
import math
import os
from pathlib import Path
import sys
import time
import numpy as np


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def nvrtc_library():
    if os.name == "nt":
        dlls = ["nvrtc64_120_0.dll", "nvrtc64_130_0.dll", "nvrtc64_112_0.dll"]
        folders = [
            os.environ.get("CUDA_NVRTC_DIR", ""),
            str(Path(os.environ["CUDA_PATH"]) / "bin") if os.environ.get("CUDA_PATH") else "",
        ]
        folders.extend(str(Path(p) / "nvidia/cuda_nvrtc/bin") for p in sys.path if p)
        for folder in folders:
            if folder and os.path.isdir(folder):
                for dll in dlls:
                    if (Path(folder) / dll).is_file():
                        library = ct.CDLL(str(Path(folder) / dll))
                        # NVRTC loads its companion DLL lazily, including in Python wheels.
                        major, minor = ct.c_int(), ct.c_int()
                        if library.nvrtcVersion(ct.byref(major), ct.byref(minor)) == 0:
                            version = f"{major.value}{minor.value}"
                            builtins = Path(folder) / f"nvrtc-builtins64_{version}.dll"
                            if builtins.is_file():
                                library.builtins = ct.CDLL(str(builtins))
                        return library
        names = dlls
    else:
        names = ["libnvrtc.so", "libnvrtc.so.12", "libnvrtc.so.13", "libnvrtc.so.11.2"]
        for pat in (
            "/usr/local/cuda/lib64/libnvrtc.so*",
            "/usr/local/cuda*/targets/*/lib/libnvrtc.so*",
        ):
            names.extend(sorted(glob.glob(pat), reverse=True))
        for p in sys.path:
            if p:
                for suffix in (
                    "nvidia/cuda_nvrtc/lib/libnvrtc.so*",
                    "nvidia/cu13/lib/libnvrtc.so*",
                ):
                    names.extend(sorted(glob.glob(str(Path(p) / suffix)), reverse=True))
    for name in names:
        try:
            return ct.CDLL(name)
        except OSError:
            continue
    raise RuntimeError("Cannot load the CUDA NVRTC library")


class CudaError(RuntimeError):
    pass


class Driver:
    def __init__(self, device_id=0):
        self.cu = ctypes.WinDLL("nvcuda.dll") if os.name == "nt" else ctypes.CDLL("libcuda.so.1")
        self.nvrtc = nvrtc_library()
        self._bind()

        self._chk_cu(self.cu.cuInit(0), "cuInit")
        dev = ctypes.c_int()
        self._chk_cu(self.cu.cuDeviceGet(ctypes.byref(dev), device_id), "cuDeviceGet")
        self.device = dev.value

        name_buf = ctypes.create_string_buffer(256)
        self._chk_cu(self.cu.cuDeviceGetName(name_buf, 256, self.device), "cuDeviceGetName")
        self.name = name_buf.value.decode("utf-8", errors="replace")

        maj, mino, sms = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        self.cu.cuDeviceGetAttribute(ctypes.byref(maj), 75, self.device)  # COMPUTE_CAPABILITY_MAJOR
        self.cu.cuDeviceGetAttribute(
            ctypes.byref(mino), 76, self.device
        )  # COMPUTE_CAPABILITY_MINOR
        self.cu.cuDeviceGetAttribute(ctypes.byref(sms), 16, self.device)  # MULTIPROCESSOR_COUNT
        self.cc = (maj.value, mino.value)
        self.sm_count = sms.value
        cap = ct.c_int()
        self.cu.cuDeviceGetAttribute(ct.byref(cap), 97, self.device)
        self.shared_limit = max(49152, cap.value)

        ctx = ctypes.c_void_p()
        # Use primary context so everything plays cleanly with other CUDA apps
        self._chk_cu(
            self.cu.cuDevicePrimaryCtxRetain(ctypes.byref(ctx), self.device),
            "cuDevicePrimaryCtxRetain",
        )
        self._chk_cu(self.cu.cuCtxSetCurrent(ctx), "cuCtxSetCurrent")
        self.ctx = ctx

    def _bind(self):
        vp = ctypes.c_void_p
        cp = ctypes.c_char_p
        sz = ctypes.c_size_t
        ci = ctypes.c_int
        cui = ctypes.c_uint
        u64 = ctypes.c_uint64

        self.cu.cuInit.argtypes = [cui]
        self.cu.cuDeviceGet.argtypes = [ctypes.POINTER(ci), ci]
        self.cu.cuDeviceGetName.argtypes = [cp, ci, ci]
        self.cu.cuDeviceGetAttribute.argtypes = [ctypes.POINTER(ci), ci, ci]
        self.cu.cuDevicePrimaryCtxRetain.argtypes = [ctypes.POINTER(vp), ci]
        self.cu.cuCtxSetCurrent.argtypes = [vp]
        self.cu.cuCtxSynchronize.argtypes = []
        self.cu.cuMemAlloc_v2.argtypes = [ctypes.POINTER(u64), sz]
        self.cu.cuMemFree_v2.argtypes = [u64]
        self.cu.cuMemcpyHtoD_v2.argtypes = [u64, vp, sz]
        self.cu.cuMemcpyDtoH_v2.argtypes = [vp, u64, sz]
        self.cu.cuModuleLoadDataEx.argtypes = [ctypes.POINTER(vp), vp, cui, vp, vp]
        self.cu.cuModuleGetFunction.argtypes = [ctypes.POINTER(vp), vp, cp]
        self.cu.cuFuncSetAttribute.argtypes = [vp, ci, ci]
        self.cu.cuLaunchKernel.argtypes = [
            vp,
            cui,
            cui,
            cui,
            cui,
            cui,
            cui,
            cui,
            vp,
            ctypes.POINTER(vp),
            vp,
        ]

        self.nvrtc.nvrtcCreateProgram.argtypes = [
            ctypes.POINTER(vp),
            cp,
            cp,
            ci,
            ctypes.POINTER(cp),
            ctypes.POINTER(cp),
        ]
        self.nvrtc.nvrtcCompileProgram.argtypes = [vp, ci, ctypes.POINTER(cp)]
        self.nvrtc.nvrtcGetProgramLogSize.argtypes = [vp, ctypes.POINTER(sz)]
        self.nvrtc.nvrtcGetProgramLog.argtypes = [vp, cp]
        self.nvrtc.nvrtcGetPTXSize.argtypes = [vp, ctypes.POINTER(sz)]
        self.nvrtc.nvrtcGetPTX.argtypes = [vp, cp]
        self.nvrtc.nvrtcDestroyProgram.argtypes = [ctypes.POINTER(vp)]

    def _chk_cu(self, res: int, fn: str):
        if res != 0:
            raise CudaError(f"{fn} failed with CUresult={res}")

    def compile_code(self, src, native=True):
        target = 10 * self.cc[0] + self.cc[1]
        if not native and hasattr(self.nvrtc, "nvrtcGetNumSupportedArchs"):
            count = ct.c_int()
            if self.nvrtc.nvrtcGetNumSupportedArchs(ct.byref(count)) == 0 and count.value > 0:
                ids = (ct.c_int * count.value)()
                if self.nvrtc.nvrtcGetSupportedArchs(ids) == 0:
                    target = max(a for a in ids if a <= target)
        arch = ("sm_" if native else "compute_") + str(target)
        prog = ctypes.c_void_p()
        res = self.nvrtc.nvrtcCreateProgram(
            ctypes.byref(prog), src.encode("utf-8"), b"kernel.cu", 0, None, None
        )
        if res != 0:
            raise CudaError(f"nvrtcCreateProgram failed: {res}")

        opts_list = [f"--gpu-architecture={arch}".encode("utf-8"), b"--use_fast_math"]
        opts = (ctypes.c_char_p * len(opts_list))(*opts_list)
        cres = self.nvrtc.nvrtcCompileProgram(prog, len(opts_list), opts)

        log_sz = ctypes.c_size_t()
        self.nvrtc.nvrtcGetProgramLogSize(prog, ctypes.byref(log_sz))
        log = ""
        if log_sz.value > 1:
            buf = ctypes.create_string_buffer(log_sz.value)
            self.nvrtc.nvrtcGetProgramLog(prog, buf)
            log = buf.value.decode("utf-8", errors="replace")
        if cres != 0:
            self.nvrtc.nvrtcDestroyProgram(ctypes.byref(prog))
            raise CudaError(f"NVRTC compile failed ({cres}):\n{log}")

        size = ct.c_size_t()
        get_size = self.nvrtc.nvrtcGetCUBINSize if native else self.nvrtc.nvrtcGetPTXSize
        get_code = self.nvrtc.nvrtcGetCUBIN if native else self.nvrtc.nvrtcGetPTX
        try:
            if get_size(prog, ct.byref(size)) or not size.value:
                raise CudaError("NVRTC produced no kernel")
            buf = ct.create_string_buffer(size.value)
            if get_code(prog, buf):
                raise CudaError("NVRTC output retrieval failed")
            return buf.raw
        finally:
            self.nvrtc.nvrtcDestroyProgram(ct.byref(prog))

    def load_kernel(
        self, src: str, func_name: str, max_dynamic_smem: int = 0
    ) -> tuple[ctypes.c_void_p, ctypes.c_void_p]:
        try:
            ptx = self.compile_code(src, hasattr(self.nvrtc, "nvrtcGetCUBIN"))
        except CudaError:
            ptx = self.compile_code(src, False)
        mod = ctypes.c_void_p()
        self._chk_cu(
            self.cu.cuModuleLoadDataEx(ctypes.byref(mod), ptx, 0, None, None), "cuModuleLoadDataEx"
        )
        fn = ctypes.c_void_p()
        self._chk_cu(
            self.cu.cuModuleGetFunction(ctypes.byref(fn), mod, func_name.encode("utf-8")),
            "cuModuleGetFunction",
        )
        if max_dynamic_smem > 48 * 1024:
            # CU_FUNC_ATTRIBUTE_MAX_DYNAMIC_SHARED_SIZE_BYTES = 8
            self._chk_cu(self.cu.cuFuncSetAttribute(fn, 8, max_dynamic_smem), "cuFuncSetAttribute")
        return mod, fn

    def alloc(self, nbytes: int) -> int:
        ptr = ctypes.c_uint64(0)
        self._chk_cu(
            self.cu.cuMemAlloc_v2(ctypes.byref(ptr), max(16, int(nbytes))), "cuMemAlloc_v2"
        )
        return ptr.value

    def free(self, ptr: int) -> None:
        if ptr:
            self.cu.cuMemFree_v2(ctypes.c_uint64(ptr))

    def htod(self, dst_ptr: int, arr: np.ndarray) -> None:
        arr = np.ascontiguousarray(arr)
        self._chk_cu(
            self.cu.cuMemcpyHtoD_v2(ctypes.c_uint64(dst_ptr), arr.ctypes.data, arr.nbytes),
            "cuMemcpyHtoD_v2",
        )

    def dtoh(self, arr: np.ndarray, src_ptr: int) -> None:
        assert arr.flags["C_CONTIGUOUS"]
        self._chk_cu(
            self.cu.cuMemcpyDtoH_v2(arr.ctypes.data, ctypes.c_uint64(src_ptr), arr.nbytes),
            "cuMemcpyDtoH_v2",
        )

    def launch(
        self,
        fn: ctypes.c_void_p,
        grid: tuple[int, int, int],
        block: tuple[int, int, int],
        args: list,
        smem_bytes: int = 0,
    ) -> None:
        ptrs = (ctypes.c_void_p * len(args))(
            *[ctypes.cast(ctypes.byref(a), ctypes.c_void_p) for a in args]
        )
        self._chk_cu(
            self.cu.cuLaunchKernel(
                fn,
                grid[0],
                grid[1],
                grid[2],
                block[0],
                block[1],
                block[2],
                int(smem_bytes),
                None,
                ptrs,
                None,
            ),
            "cuLaunchKernel",
        )

    def sync(self) -> None:
        self._chk_cu(self.cu.cuCtxSynchronize(), "cuCtxSynchronize")


ANCHOR = r"""
// CUDA preparation of the local tangent system. Each warp is responsible
// for one site in one code. The complete dot and its offset are evaluated
// in FP64 before casting the small difference to FP32.
extern "C" __global__ void anchor(
    const double* points, const int* sizes, double* peaks, const double* mu,
    int* lengths, int* neighbours, float* initial, int pitch, int deg, int d,
    double window, int measure) {
    int b=blockIdx.y;
    int i=blockIdx.x*(blockDim.x/32)+threadIdx.x/32;
    int lane=threadIdx.x%32;
    int n=sizes[b];
    if(i>=n)return;
    points+=b*pitch*d;
    double local=-2.;
    double target=measure?0.:mu[b],inv=1./(1.-target);
    int count=0;
    for(int base=0;base<n;base+=32){
        int j=base+lane;
        double dot=0.;
        for(int a=0;a<d;a++){
            dot+=points[a*pitch+i]*points[a*pitch+j];
        }
        if(j>=n||j==i)dot=-2.;
        if(measure){
            local=fmax(local,dot);
        }else{
            double rel=(dot-target)*inv;
            bool active=rel>=-window;
            unsigned group=__ballot_sync(0xffffffff,active);
            int rank=count+__popc(group&((1u<<lane)-1u));
            if(active&&rank<deg){
                int off=(b*deg+rank)*pitch+i;
                neighbours[off]=j;
                initial[off]=(float)rel;
            }
            count+=__popc(group);
        }
    }
    if(measure){
        for(int s=16;s;s>>=1)local=fmax(local,__shfl_down_sync(0xffffffff,local,s));
        if(!lane)peaks[b*pitch+i]=local;
    }else if(!lane)lengths[b*pitch+i]=count;
}
"""

DUAL = r"""
// Transfer projected contact multipliers across FP64 reanchoring steps.
// Mode 0 gathers the prior weights at the new sparse contacts. Mode 1
// evaluates new weights against final positions and resets inactive edges.
extern "C" __global__ void multipliers(
    const double* points,const int* sizes,const int* lengths,const int* neighbours,
    float* initial,const double* mu,const float* cut,float* weights,const int* keep,
    int pitch,int deg,int d,int mode,int valid,double pressure,float retention) {
    int b=blockIdx.y;
    int i=blockIdx.x*(blockDim.x/32)+threadIdx.x/32;
    int lane=threadIdx.x%32,n=sizes[b];
    if(i>=n)return;
    weights+=(b*pitch+i)*pitch;
    if(!mode){
        int count=lengths[b*pitch+i];
        if(!valid)return;
        for(int e=lane;e<count;e+=32){
            int offset=(b*deg+e)*pitch+i;
            initial[offset]+=(float)pressure*weights[neighbours[offset]];
        }
        return;
    }
    if(!keep[b]){
        for(int j=lane;j<n;j+=32)weights[j]=0.f;
        return;
    }
    points+=b*pitch*d;
    double base=mu[b],inv=1./(1.-base);
    for(int j=lane;j<n;j+=32){
        double dot=0.;
        for(int a=0;a<d;a++)dot+=points[a*pitch+i]*points[a*pitch+j];
        double bias=valid?weights[j]:0.;
        double w=bias+((dot-base)*inv-cut[b])/pressure;
        weights[j]=i==j?0.f:retention*(float)fmin(256.,fmax(0.,w));
    }
}
"""

RESIDUAL = r"""
// Sparse contact relaxation in local coordinates.
// Anchor dots were formed in float64. Only the change in a dot is
// evaluated in float32, using the squared chord formula. One block per
// code, one thread per site. Signed displacements are normalized by the
// square root of the initial gap. Every block is reanchored by the host.
__device__ __forceinline__ float total(float x){
    for(int j=16;j;j>>=1)x+=__shfl_down_sync(0xffffffff,x,j);
    return x;
}
extern "C" __global__ void __launch_bounds__(1024) residual(
    const float* base, float* delta, const int* sizes,
    const int* lengths, const int* neighbours, const float* initial,
    const float* param, float* cvec, int pitch, int deg,
    float pressure, float beta, float eta, int iterations, int exact
#ifdef CARRY
    ,float *momentum
#endif
#ifdef PRECOND
    ,const float *metric
#endif
    ) {
    int b=blockIdx.x, i=threadIdx.x,lane=i%32,w=i/32;
    int n=sizes[b],stride=pitch|1;
    base+=b*pitch*D;
    delta+=b*pitch*D;
    lengths+=b*pitch;
    neighbours+=b*pitch*deg;
    initial+=b*pitch*deg;
    int nn=i<n ? lengths[i] : 0;
    float scale=param[3*b],inv=1.f/scale;
    eta*=param[3*b+1];
    float c=cvec[b];
#ifdef CARRY
    momentum+=b*pitch*D;
    bool previous=iterations<0;
    if(previous)iterations=-iterations;
#endif
    float x[D],du[D],v[D];
    #pragma unroll
    for(int a=0;a<D;a++){
        x[a]=i<n ? base[i*D+a] : 0.f;
        du[a]=i<n ? delta[i*D+a] : 0.f;
#ifdef CARRY
        v[a]=(previous&&i<n)?momentum[i*D+a]:0.f;
#else
        v[a]=0.f;
#endif
    }
    extern __shared__ float tmp[];
#ifdef GLOBAL_DELTA
    float *acc=tmp;
    #define POS(i,a) delta[D*(i)+(a)]
#else
    float *acc=tmp+stride*D;
    #define POS(i,a) tmp[(a)*stride+(i)]
#endif
#ifdef CACHE
    float *cached=acc+66;
    if(i<n){
        #pragma unroll
        for(int a=0;a<D;a++)cached[a*stride+i]=x[a];
    }
#endif
    for(int it=0;it<iterations;it++){
        if(i<n){
            #pragma unroll
            for(int a=0;a<D;a++)POS(i,a)=du[a];
        }
        __syncthreads();
        float f[D]={},sum=0.f,active=0.f;
        for(int e=0;e<nn;e++){
            int off=e*pitch+i;
            int j=neighbours[off];
            float q=initial[off]-c;
            float curr[D];
            #pragma unroll
            for(int a=0;a<D;a++){
#ifdef CACHE
                float dx=(x[a]-cached[a*stride+j])*inv;
#else
                float dx=(x[a]-base[D*j+a])*inv;
#endif
                float change=du[a]-POS(j,a);
                q=fmaf(-change,dx+.5f*change,q);
                curr[a]=dx+change;
            }
            q=fmaxf(0.f,q);
            sum+=q;
            active+=q>0.f;
            #pragma unroll
            for(int a=0;a<D;a++)f[a]=fmaf(q,curr[a],f[a]);
        }
        sum=total(sum);active=total(active);
        if(lane==0){acc[w]=sum;acc[32+w]=active;}
        __syncthreads();
        if(i==0){
            float charge=0.f,count=0.f;
            for(int j=0;j<blockDim.x/32;j++){charge+=acc[j];count+=acc[32+j];}
            float free=2.f*n*(D-1);
            acc[64]=exact ? param[3*b+2] : c+.82f*(charge-pressure*free)/fmaxf(count,.6f*free);
        }
        __syncthreads();
        c=acc[64];
        if(i<n){
#ifdef PRECOND
            float h[D]={};
            #pragma unroll
            for(int a=0;a<D;a++){
                #pragma unroll
                for(int k=0;k<=a;k++){
                    int ix=(b*D*(D+1)/2+a*(a+1)/2+k)*pitch+i;
                    float q=metric[ix];
                    h[a]=fmaf(q,f[k],h[a]);
                    if(k!=a)h[k]=fmaf(q,f[a],h[k]);
                }
            }
            #pragma unroll
            for(int a=0;a<D;a++)f[a]=h[a];
#endif
            float radial=0.f,l2=0.f;
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]=beta*v[a]+eta*f[a];
                radial+=v[a]*(x[a]+scale*du[a]);
            }
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]-=radial*(x[a]+scale*du[a]);
                l2+=v[a]*v[a];
            }
            float step=fminf(1.f,1.e-4f*rsqrtf(l2+1.e-35f));
            float err=0.f;
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]*=step;
                du[a]+=v[a];
                err+=du[a]*(x[a]+.5f*scale*du[a]);
            }
            #pragma unroll
            for(int a=0;a<D;a++)du[a]-=err*(x[a]+scale*du[a]);
        }
    }
    if(i==0)cvec[b]=c;
    if(i<n){
        #pragma unroll
        for(int a=0;a<D;a++){
            delta[i*D+a]=du[a];
#ifdef CARRY
            momentum[i*D+a]=v[a];
#endif
        }
    }
}
"""

WIDE = r"""
// A smaller thread block keeps enough registers for the complete
// high-dimensional force vector. Positions use alternating L2-resident
// arrays. Each thread updates up to four sites before the next barrier.
__device__ __forceinline__ float reduction(float x) {
    for(int s=16;s;s>>=1)x+=__shfl_down_sync(0xffffffff,x,s);
    return x;
}

extern "C" __global__ void __launch_bounds__(256) anchored_wide(
    const float* base, float* delta, const int* sizes,
    const int* lengths, const int* neighbours, const float* initial,
    const float* param, float* cvec, int pitch, int deg,
    float pressure, float beta, float eta, int iterations, int exact,
    float* scratch
#ifdef PRECOND
    ,const float *metric
#endif
    ) {
    int b=blockIdx.x, id=threadIdx.x,lane=id%32,w=id/32;
    int n=sizes[b];
    base+=b*pitch*D;
    delta+=b*pitch*D;
    lengths+=b*pitch;
    neighbours+=b*pitch*deg;
    initial+=b*pitch*deg;
    float *alt=scratch+2*b*pitch*D,*velocity=alt+pitch*D;
    float scale=param[3*b],inv=1.f/scale;
    eta*=param[3*b+1];
    float c=cvec[b];
    bool previous=iterations<0;
    if(previous)iterations=-iterations;
    __shared__ float acc[17];
    for(int it=0;it<iterations;it++){
        float sum=0.f,active=0.f;
        const float *src=(it&1)?alt:delta;
        float *dst=(it&1)?delta:alt;
        for(int i=id;i<n;i+=blockDim.x){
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
                    q=fmaf(-change,dx+.5f*change,q);
                    curr[a]=dx+change;
                }
                q=fmaxf(0.f,q);
                sum+=q;active+=q>0.f;
                #pragma unroll
                for(int a=0;a<D;a++)f[a]=fmaf(q,curr[a],f[a]);
            }
#ifdef PRECOND
            float h[D]={};
            #pragma unroll
            for(int a=0;a<D;a++){
                #pragma unroll
                for(int k=0;k<=a;k++){
                    int ix=(b*D*(D+1)/2+a*(a+1)/2+k)*pitch+i;
                    float q=metric[ix];
                    h[a]=fmaf(q,f[k],h[a]);
                    if(k!=a)h[k]=fmaf(q,f[a],h[k]);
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
            float step=fminf(1.f,1.e-4f*rsqrtf(l2+1.e-35f));
            float err=0.f;
            #pragma unroll
            for(int a=0;a<D;a++){
                v[a]*=step;velocity[i*D+a]=v[a];du[a]+=v[a];
                err+=du[a]*(x[a]+.5f*scale*du[a]);
            }
            #pragma unroll
            for(int a=0;a<D;a++)dst[i*D+a]=du[a]-err*(x[a]+scale*du[a]);
        }
        sum=reduction(sum);active=reduction(active);
        if(lane==0){acc[w]=sum;acc[8+w]=active;}
        __syncthreads();
        if(id==0){
            float charge=0.f,count=0.f;
            #pragma unroll
            for(int j=0;j<8;j++){charge+=acc[j];count+=acc[8+j];}
            float free=2.f*n*(D-1);
            acc[16]=exact ? param[3*b+2] : c+.82f*(charge-pressure*free)/fmaxf(count,.6f*free);
        }
        __syncthreads();
        c=acc[16];
    }
    if(id==0)cvec[b]=c;
    if(iterations&1){
        for(int i=id;i<n*D;i+=blockDim.x)delta[i]=alt[i];
    }
}
"""

BLOCK = r"""
// One block Jacobi inverse for each site. Use the same sparse neighbors
// as the trajectory. The rank-one updates invert a regularized tangent
// Gram matrix by Sherman-Morrison. Save only its lower triangle.
#define LOWER(a,b) (((a)*((a)+1))/2+(b))
#define ENTRIES (D*(D+1)/2)

extern "C" __global__ void inverse_blocks(
    const float* base, const int* sizes,const int* lengths,
    const int* neighbours,const float *param,float *result,
    int pitch,int deg,float damping) {
    int b=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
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
            dot=fmaf(x[a],z[a],dot);
        }
        #pragma unroll
        for(int a=0;a<D;a++)z[a]=(z[a]-dot*x[a])*inv;
        #pragma unroll
        for(int a=0;a<D;a++){
            #pragma unroll
            for(int k=0;k<=a;k++){
                float m=P[LOWER(a,k)];
                q[a]=fmaf(m,z[k],q[a]);
                if(k!=a)q[k]=fmaf(m,z[a],q[k]);
            }
        }
        float r=1.f;
        #pragma unroll
        for(int a=0;a<D;a++)r=fmaf(q[a],z[a],r);
        r=1.f/r;
        #pragma unroll
        for(int a=0;a<D;a++){
            #pragma unroll
            for(int k=0;k<=a;k++)
                P[LOWER(a,k)]=fmaf(-r*q[a],q[k],P[LOWER(a,k)]);
        }
    }
    #pragma unroll
    for(int a=0;a<D;a++){
        #pragma unroll
        for(int k=0;k<=a;k++)
            result[LOWER(a,k)*pitch+i]=P[LOWER(a,k)]-x[a]*x[k]/damping;
    }
}
"""

WARP = r"""
// One warp per site. Each lane stores one full row of the tangent inverse.
// This version avoids spilling an O(D^2) array per thread in D17--32.
__device__ __forceinline__ float sum_lanes(float x) {
    #pragma unroll
    for(int offset=16;offset;offset>>=1)x+=__shfl_xor_sync(0xffffffff,x,offset);
    return x;
}

extern "C" __global__ void inverse_blocks(
    const float* base, const int* sizes,const int* lengths,
    const int* neighbours,const float *param,float *result,
    int pitch,int deg,float damping) {
    int b=blockIdx.y,i=blockIdx.x*(blockDim.x/32)+threadIdx.x/32;
    if(i>=sizes[b])return;
    int lane=threadIdx.x%32;
    base+=b*pitch*D;
    neighbours+=b*pitch*deg;
    result+=b*pitch*(D*(D+1)/2);
    int count=lengths[b*pitch+i];
    float inv=1.f/param[3*b];
    float x=lane<D?base[i*D+lane]:0.f;
    float row[D];
    #pragma unroll
    for(int k=0;k<D;k++)row[k]=(k==lane)?1.f/damping:0.f;
    for(int e=0;e<count;e++){
        int j=neighbours[e*pitch+i];
        float z=lane<D?base[j*D+lane]:0.f;
        z=(z-sum_lanes(z*x)*x)*inv;
        float q=0.f;
        #pragma unroll
        for(int k=0;k<D;k++)q=fmaf(row[k],__shfl_sync(0xffffffff,z,k),q);
        float fac=-q/(1.f+sum_lanes(q*z));
        #pragma unroll
        for(int k=0;k<D;k++)row[k]=fmaf(fac,__shfl_sync(0xffffffff,q,k),row[k]);
    }
    #pragma unroll
    for(int k=0;k<D;k++) {
        float z=__shfl_sync(0xffffffff,x,k);
        if(lane<D && k<=lane)
            result[(lane*(lane+1)/2+k)*pitch+i]=row[k]-x*z/damping;
    }
}
"""


class Anchored:
    def __init__(self, device=0, wide=17, block=0.25, adapt=True):
        self.gpu = Driver(device)
        self.wide = wide
        self.block = block
        self.adapt = adapt
        self.coefficients = None
        self.kernels = {}
        self.retention = 0.0
        self.storage = None
        self.update = self.gpu.load_kernel(DUAL, "multipliers")[1]
        self.anchor = self.gpu.load_kernel(ANCHOR, "anchor")[1]

    def restart(self):
        self.coefficients = None
        if self.storage is not None:
            self.gpu.free(self.storage)
            self.storage = None

    def solve(self, codes, schedule, window=0.00075, cuts=None):
        tick = time.perf_counter()
        B = len(codes)
        sizes = np.array(list(map(len, codes)), np.int32)
        D = codes[0].shape[1]
        pitch = (max(map(len, codes)) + 31) // 32 * 32
        shared = 4 * ((pitch | 1) * D + 66)
        assert pitch <= 1024
        wide = D >= self.wide or shared > self.gpu.shared_limit
        cache = not wide and 4 * ((pitch | 1) * 2 * D + 66) <= self.gpu.shared_limit
        if cache:
            shared = 4 * ((pitch | 1) * 2 * D + 66)
        key = D, wide, cache
        if key not in self.kernels:
            src = (
                ("#define CACHE\n" if cache else "")
                + ("#define PRECOND\n" if self.block else "")
                + f"#define D {D}\n#define CARRY\n"
                + (WIDE if wide else RESIDUAL)
            )
            name = "anchored_wide" if wide else "residual"
            self.kernels[key] = self.gpu.load_kernel(
                src, name, 0 if wide else self.gpu.shared_limit
            )
        fn = self.kernels[key][1]
        if wide:
            shared = 0
        lengths = np.zeros((B, pitch), np.int32)
        params = np.ones((B, 3), np.float32)
        anchor = np.zeros((B, D, pitch), np.float64)
        peaks = np.full((B, pitch), -2.0, np.float64)
        for i, x in enumerate(codes):
            anchor[i, :, : len(x)] = x.T
        base = np.ascontiguousarray(anchor.transpose(0, 2, 1), np.float32)
        deltas = np.zeros_like(base)
        cut = np.zeros(B, np.float32)
        dev = []

        def alloc(a=None, n=0):
            addr = self.gpu.alloc(a.nbytes if a is not None else n)
            dev.append(addr)
            if a is not None:
                self.gpu.htod(addr, a)
            return addr

        def fast(ptrs):
            return [ct.c_uint64(p) for p in ptrs]

        try:
            g = self.gpu
            raw = alloc(anchor)
            ns = alloc(sizes)
            scores = alloc(peaks)
            length = alloc(lengths)

            def metric(measure, bound=0, cap=0, adj=0, res=0):
                args = fast([raw, ns, scores, bound, length, adj, res])
                args.extend(
                    [
                        ct.c_int(pitch),
                        ct.c_int(cap),
                        ct.c_int(D),
                        ct.c_double(window),
                        ct.c_int(measure),
                    ]
                )
                g.launch(self.anchor, (pitch // 8, B, 1), (256, 1, 1), args, 0)
                g.sync()

            metric(1)
            g.dtoh(peaks, scores)
            mu = peaks.max(1)
            self.initial_mu = mu
            assert np.all((mu > -1.0) & (mu < 1.0))
            scale = np.sqrt(1.0 - mu)
            bounds = alloc(mu)
            cap = min(pitch, 7 * D + 10)
            for _ in range(2):
                adj = alloc(n=B * cap * pitch * 4)
                res = alloc(n=B * cap * pitch * 4)
                metric(0, bounds, cap, adj, res)
                g.dtoh(lengths, length)
                max_degree = lengths.max(1)
                if max_degree.max() <= cap:
                    break
                cap = int(max_degree.max())
            assert max_degree.max() <= cap
            params[:, 0] = scale
            params[:, 1] = np.clip((D - 1) * 2.5 / np.maximum(1, max_degree), 0.058, 1.0)
            params[:, 2] = (np.asarray(cuts) - mu) / (1.0 - mu) if cuts is not None else -1.0e-10
            delta = alloc(deltas)
            energy = alloc(cut)
            active_dual = self.retention > 0.0
            if active_dual:
                assert len(schedule) == 1
                p0 = schedule[0][0]
                valid = self.storage is not None
                if not valid:
                    self.storage = g.alloc(B * pitch * pitch * 4)
                    self.signature = tuple(sizes)
                assert tuple(sizes) == self.signature

                def apply_weights(mode, mask=0):
                    values = fast([raw, ns, length, adj, res, bounds, energy, self.storage, mask])
                    values.extend(ct.c_int(v) for v in (pitch, cap, D, mode, int(valid)))
                    values.extend([ct.c_double(p0), ct.c_float(self.retention)])
                    g.launch(self.update, (pitch // 8, B, 1), (256, 1, 1), values, 0)
                    g.sync()

                if valid:
                    apply_weights(0)
            if self.block:
                params[:, 1] = 1.0
            if self.adapt:
                if self.coefficients is None:
                    self.coefficients = np.ones(B, np.float32)
                params[:, 1] *= self.coefficients
            baseptr = alloc(base)
            parptr = alloc(params)
            args = fast([baseptr, delta, ns, length, adj, res, parptr, energy])

            args.extend([ct.c_int(pitch), ct.c_int(cap)])
            scratch = fast([alloc(n=2 * deltas.nbytes)]) if wide else []
            threads = 256 if scratch else pitch
            if not scratch:
                scratch = fast([alloc(n=deltas.nbytes)])
            if self.block:
                op = (D, "inverse_blocks")
                if op not in self.kernels:
                    source = f"#define D {D}\n" + (WARP if D > 16 else BLOCK)
                    self.kernels[op] = g.load_kernel(source, "inverse_blocks")
                matrix = alloc(n=B * pitch * D * (D + 1) * 2)
                setup = fast([baseptr, ns, length, adj, parptr, matrix])
                setup.extend([ct.c_int(pitch), ct.c_int(cap), ct.c_float(self.block)])
                groups, setup_threads = (pitch // 8, 256) if D > 16 else ((pitch + 63) // 64, 64)
                g.launch(self.kernels[op][1], (groups, B, 1), (setup_threads, 1, 1), setup, 0)
                g.sync()
                scratch.extend(fast([matrix]))
            assert threads == (256 if wide else pitch)
            start = time.perf_counter()
            for p, beta, eta, steps in schedule:
                previous = False
                while steps > 0:
                    span = min(720 if D <= 18 else 370, steps)
                    steps -= span
                    tail = [ct.c_float(z) for z in (p, beta, eta)] + [
                        ct.c_int(-span if previous else span),
                        ct.c_int(p == 0.0),
                    ]
                    previous = True
                    g.launch(fn, (B, 1, 1), (threads, 1, 1), args + tail + scratch, shared)
                    g.sync()
            g.dtoh(deltas, delta)
            g.dtoh(cut, energy)
            out = []
            for i, x in enumerate(codes):
                change = deltas[i, : len(x)].astype(np.float64)
                y = unit(x + change * scale[i])
                if not np.isfinite(y).all():
                    y = x
                out.append(y)
                anchor[i, :, : len(x)] = y.T
            g.htod(raw, anchor)
            metric(1)
            g.dtoh(peaks, scores)
            self.final_mu = peaks.max(1)
            stable = (self.final_mu - mu) < window * 0.065 * (1.0 - mu)
            if self.adapt:
                self.coefficients *= np.where(stable, 1.039, 0.59)
                np.clip(self.coefficients, 0.068, 1.0, out=self.coefficients)
            if active_dual:
                apply_weights(1, alloc(stable.astype(np.int32)))
        finally:
            for p in dev:
                self.gpu.free(p)
        self.times = (
            round(start - tick, 3),
            round(time.perf_counter() - start, 3),
            int(max_degree.max()),
        )
        return out, cut


def search(codes, scale=0.66, temperature=1.0, device=0):
    """Relax a batch of normalized codes in one dimension using the glide schedule."""
    if not codes or not 0 < scale <= 4 or not 0.1 <= temperature <= 5:
        raise ValueError("Invalid batch or schedule")
    d = codes[0].shape[1]
    if not all(
        3 <= d <= 32
        and x.ndim == 2
        and x.shape[1] == d
        and 2 * d < len(x) <= 1024
        and np.isfinite(x).all()
        for x in codes
    ):
        raise ValueError("Inconsistent or unsupported batch")
    engine = Anchored(device=device)
    pressures = [
        2.4e-6,
        6.0e-7,
        1.2e-7,
        2.3e-8,
        3.0e-9,
        4.0e-10,
        4.0e-11,
        2.0e-12,
        1.0e-13,
        5.0e-15,
        1.0e-16,
    ]
    momenta = [0.996, 0.998, 0.998, 0.9985, 0.9985, 0.9985, 0.999, 0.998, 0.996, 0.994, 0.982]
    lengths = [5300, 6800, 6700, 6000, 5700, 5400, 5200, 5000, 3900, 2800, 1300]
    windows = [
        0.013,
        0.008,
        0.003,
        0.0014,
        0.0004,
        0.00013,
        0.000023,
        0.000004,
        0.0000005,
        0.00000008,
        0.00000001,
    ]
    states = [unit(x) for x in codes]
    best = list(states)
    peaks = np.full(len(states), 2.0)
    try:
        for index, (window, p, beta, steps) in enumerate(zip(windows, pressures, momenta, lengths)):
            factor = temperature ** max(0.0, 1.0 - index / 5.0)
            p *= factor
            window *= math.sqrt(factor)
            count = max(1, round(steps * scale))
            chunks = math.ceil(count / (3650 if p > 8e-11 else 7300))
            for j in range(chunks):
                span = (j + 1) * count // chunks - j * count // chunks
                points, _ = engine.solve(states, [(p, beta, 1.12, span)], window)
                valid = (engine.final_mu - engine.initial_mu) < window * 0.065 * (
                    1.0 - engine.initial_mu
                )
                for i, y in enumerate(points):
                    if engine.final_mu[i] < peaks[i]:
                        peaks[i] = engine.final_mu[i]
                        best[i] = y
                    if valid[i]:
                        states[i] = y
        return best
    finally:
        engine.restart()
