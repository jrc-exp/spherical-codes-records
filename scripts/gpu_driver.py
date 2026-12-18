"""Minimal zero-dependency CUDA Driver (nvcuda.dll) + NVRTC (nvrtc64_120_0.dll) wrapper for Blackwell sm_120."""
from __future__ import annotations

import ctypes
import os
from pathlib import Path
import numpy as np

import sys as _sys

def _discover_nvrtc_dirs() -> list[str]:
    cands = []
    if os.environ.get("CUDA_NVRTC_DIR"):
        cands.append(os.environ["CUDA_NVRTC_DIR"])
    if os.environ.get("CUDA_PATH"):
        cands.append(os.path.join(os.environ["CUDA_PATH"], "bin"))
    for base in (_sys.prefix, _sys.base_prefix):
        cands.append(os.path.join(base, "Lib", "site-packages", "nvidia", "cuda_nvrtc", "bin"))
    for entry in os.environ.get("PATH", "").split(os.pathsep):
        if entry and os.path.isfile(os.path.join(entry, "nvrtc64_120_0.dll")):
            cands.append(entry)
    return [c for c in cands if c and os.path.isdir(c)]

NVRTC_DIRS = _discover_nvrtc_dirs()

for d in NVRTC_DIRS:
    if os.path.isdir(d):
        if d not in os.environ.get("PATH", ""):
            os.environ["PATH"] = d + os.pathsep + os.environ.get("PATH", "")
        try:
            os.add_dll_directory(d)
        except OSError:
            pass


class CudaError(RuntimeError):
    pass


class BlackwellCuda:
    """Thin ctypes interface to nvcuda.dll + nvrtc64_120_0.dll (supports native sm_120 PTX/SASS JIT)."""

    def __init__(self, device_id: int = 0):
        self.cu = ctypes.WinDLL("nvcuda.dll")
        nvrtc_path = Path(NVRTC_DIRS[0]) / "nvrtc64_120_0.dll" if NVRTC_DIRS else Path("nvrtc64_120_0.dll")
        self.nvrtc = ctypes.CDLL(str(nvrtc_path))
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
        self.cu.cuDeviceGetAttribute(ctypes.byref(mino), 76, self.device)  # COMPUTE_CAPABILITY_MINOR
        self.cu.cuDeviceGetAttribute(ctypes.byref(sms), 16, self.device)  # MULTIPROCESSOR_COUNT
        self.cc = (maj.value, mino.value)
        self.sm_count = sms.value

        ctx = ctypes.c_void_p()
        # Use primary context so everything plays cleanly with other CUDA apps
        self._chk_cu(self.cu.cuDevicePrimaryCtxRetain(ctypes.byref(ctx), self.device), "cuDevicePrimaryCtxRetain")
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
            vp, cui, cui, cui, cui, cui, cui, cui, vp, ctypes.POINTER(vp), vp
        ]

        self.nvrtc.nvrtcCreateProgram.argtypes = [
            ctypes.POINTER(vp), cp, cp, ci, ctypes.POINTER(cp), ctypes.POINTER(cp)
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

    def compile_ptx(self, src: str, arch: str | None = None) -> bytes:
        if arch is None:
            # Compile PTX for compute_90 or compute_120 (use compute_100/120 if supported by NVRTC 12.9)
            arch = f"compute_{self.cc[0]}{self.cc[1]}"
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

        ptx_sz = ctypes.c_size_t()
        self.nvrtc.nvrtcGetPTXSize(prog, ctypes.byref(ptx_sz))
        ptx_buf = ctypes.create_string_buffer(ptx_sz.value)
        self.nvrtc.nvrtcGetPTX(prog, ptx_buf)
        self.nvrtc.nvrtcDestroyProgram(ctypes.byref(prog))
        return ptx_buf.raw

    def load_kernel(self, src: str, func_name: str, max_dynamic_smem: int = 0) -> tuple[ctypes.c_void_p, ctypes.c_void_p]:
        ptx = self.compile_ptx(src)
        mod = ctypes.c_void_p()
        self._chk_cu(self.cu.cuModuleLoadDataEx(ctypes.byref(mod), ptx, 0, None, None), "cuModuleLoadDataEx")
        fn = ctypes.c_void_p()
        self._chk_cu(self.cu.cuModuleGetFunction(ctypes.byref(fn), mod, func_name.encode("utf-8")), "cuModuleGetFunction")
        if max_dynamic_smem > 48 * 1024:
            # CU_FUNC_ATTRIBUTE_MAX_DYNAMIC_SHARED_SIZE_BYTES = 8
            self._chk_cu(self.cu.cuFuncSetAttribute(fn, 8, max_dynamic_smem), "cuFuncSetAttribute")
        return mod, fn

    def alloc(self, nbytes: int) -> int:
        ptr = ctypes.c_uint64(0)
        self._chk_cu(self.cu.cuMemAlloc_v2(ctypes.byref(ptr), max(16, int(nbytes))), "cuMemAlloc_v2")
        return ptr.value

    def free(self, ptr: int) -> None:
        if ptr:
            self.cu.cuMemFree_v2(ctypes.c_uint64(ptr))

    def htod(self, dst_ptr: int, arr: np.ndarray) -> None:
        arr = np.ascontiguousarray(arr)
        self._chk_cu(self.cu.cuMemcpyHtoD_v2(ctypes.c_uint64(dst_ptr), arr.ctypes.data, arr.nbytes), "cuMemcpyHtoD_v2")

    def dtoh(self, arr: np.ndarray, src_ptr: int) -> None:
        assert arr.flags["C_CONTIGUOUS"]
        self._chk_cu(self.cu.cuMemcpyDtoH_v2(arr.ctypes.data, ctypes.c_uint64(src_ptr), arr.nbytes), "cuMemcpyDtoH_v2")

    def launch(
        self,
        fn: ctypes.c_void_p,
        grid: tuple[int, int, int],
        block: tuple[int, int, int],
        args: list,
        smem_bytes: int = 0,
    ) -> None:
        ptrs = (ctypes.c_void_p * len(args))(*[ctypes.cast(ctypes.byref(a), ctypes.c_void_p) for a in args])
        self._chk_cu(
            self.cu.cuLaunchKernel(
                fn,
                grid[0], grid[1], grid[2],
                block[0], block[1], block[2],
                int(smem_bytes), None, ptrs, None,
            ),
            "cuLaunchKernel",
        )

    def sync(self) -> None:
        self._chk_cu(self.cu.cuCtxSynchronize(), "cuCtxSynchronize")
