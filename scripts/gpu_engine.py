"""Blackwell RTX 5070 Ti GPU Spherical-Code Engine (NVRTC sm_120 + adaptive duty-cycling).

Supports:
  - mode=0: Unconstrained S^{D-1} (any D in [4, 16], K = N)
  - mode=1: Antipodal C_i on S^{D-1} (even N, K = N/2, Grassmannian max |<x_i, x_j>|)
  - mode=2: Free-Cyclic Block-Rotation C_m on S^{D-1} (even D, m | N, K = N/m)

Safety:
  - Uses < 80 MiB VRAM total (safe alongside sidelobe_hunter's ~3 GB on 16.3 GB 5070 Ti).
  - Chunked kernel launches (< 250 ms each) prevent Windows WDDM TDR timeouts.
  - Auto-detects whether `blackwell_v19_lookahead_hunter.exe` is alive:
      * Alive: polite 50% duty cycle (sleep = kernel_dt) + moderate batch B
      * Exited: full 100% Blackwell overdrive (0 ms sleep + 2x-4x batch B)!
"""
from __future__ import annotations

import ctypes
import math
import subprocess
import time
from pathlib import Path
import numpy as np

from gpu_driver import BlackwellCuda

CU_PATH = Path(__file__).resolve().parent.parent / "src" / "tammes_blackwell.cu"


def is_sidelobe_hunter_running() -> bool:
    """Fast check whether sidelobe_hunter is currently using the GPU (handles long image names!)."""
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-compute-apps=process_name", "--format=csv,noheader"],
            text=True,
            timeout=2.0,
            stderr=subprocess.DEVNULL,
        )
        return "blackwell_v19" in out.lower() or "sidelobe_hunter" in out.lower()
    except Exception:
        return True  # Be conservative if check fails


def build_cyclic_rot_table(D: int, m: int, qs: list[int]) -> tuple[np.ndarray, list[np.ndarray]]:
    """Build packed (m, D) float32 rotation table AND exact float64 D x D group matrices.

    - Even D: free cyclic Lens-Space action L(m; q_1, ..., q_{D/2})
    - Odd D (even m): free generalized rotoreflection S_m(q_1, ..., q_{(D-1)/2}) with x_{D-1} -> (-1)^g x_{D-1}
    """
    n_planes = D // 2
    assert len(qs) == n_planes
    if D % 2 == 1:
        assert m % 2 == 0, "Odd-D rotoreflection S_m requires even m"
    rot_f32 = np.zeros((m, D), dtype=np.float32)
    G_mats = []
    for g in range(m):
        M = np.zeros((D, D), dtype=np.float64)
        for p, q in enumerate(qs):
            ang = 2.0 * math.pi * (g * q) / m
            c, s = math.cos(ang), math.sin(ang)
            rot_f32[g, 2 * p] = np.float32(c)
            rot_f32[g, 2 * p + 1] = np.float32(s)
            M[2 * p, 2 * p] = c
            M[2 * p, 2 * p + 1] = -s
            M[2 * p + 1, 2 * p] = s
            M[2 * p + 1, 2 * p + 1] = c
        if D % 2 == 1:
            sgn = 1.0 if (g % 2 == 0) else -1.0
            rot_f32[g, D - 1] = np.float32(sgn)
            M[D - 1, D - 1] = sgn
        G_mats.append(M)
    return rot_f32, G_mats


def expand_gpu_reps(reps_f32: np.ndarray, mode: int, G_mats: list[np.ndarray] | None = None) -> np.ndarray:
    """Expand GPU representative coordinates (K, D) into exact normalized FP64 (N, D) full point cloud."""
    R = np.asarray(reps_f32, dtype=np.float64)
    R /= np.linalg.norm(R, axis=1, keepdims=True)
    if mode == 0:
        return R
    if mode == 1:
        return np.vstack([R, -R])
    assert G_mats is not None
    parts = [R @ g.T for g in G_mats]
    X = np.vstack(parts)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    return X


class BlackwellTammesEngine:
    def __init__(self, device_id: int = 0):
        self.gpu = BlackwellCuda(device_id=device_id)
        self._base_src = CU_PATH.read_text(encoding="utf-8")
        self._kernels: dict[int, tuple] = {}

    def get_kernel(self, D: int):
        if D not in self._kernels:
            src = f"#define DIM {D}\n" + self._base_src
            mod, fn = self.gpu.load_kernel(src, "tammes_blackwell_step", max_dynamic_smem=65536)
            self._kernels[D] = (mod, fn)
        return self._kernels[D][1]

    def run_memetic_gpu(
        self,
        D: int,
        K: int,
        B: int = 192,
        mode: int = 0,
        rot_f32: np.ndarray | None = None,
        n_waves: int = 2,
        seed: int = 12345,
        duty_sleep_ratio: float = 0.0,
        init_reps: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray, float]:
        """Run multi-wave fused Blackwell GPU memetic optimization (Hertzian FIRE -> LSE FIRE -> Bisection).

        Returns (best_reps_sorted (E, K, D) float64, best_mus_sorted (E,), total_gpu_kernel_s).
        """
        fn = self.get_kernel(D)
        rng = np.random.default_rng(seed)

        M_rot = int(rot_f32.shape[0]) if (mode in (2, 3) and rot_f32 is not None) else 0
        rot_floats = (M_rot * D) if mode == 2 else ((M_rot * D * D) if mode == 3 else 0)
        smem_bytes = (K * D + rot_floats + 16) * 4
        if smem_bytes > 65536:
            raise ValueError(f"SMEM too large ({smem_bytes} bytes) for K={K}, D={D}")

        if init_reps is not None:
            X0 = np.ascontiguousarray(init_reps, dtype=np.float32)
            B = X0.shape[0]
        else:
            X0 = rng.normal(size=(B, K, D)).astype(np.float32)
            X0 /= np.linalg.norm(X0, axis=2, keepdims=True)
            X0 = np.ascontiguousarray(X0)

        V0 = np.zeros_like(X0)
        BestX = X0.copy()
        BestMu = np.full(B, 2.0, dtype=np.float32)
        State = np.zeros((B, 4), dtype=np.float32)
        State[:, 0] = 0.06   # dt
        State[:, 1] = 0.25   # fire_alpha
        State[:, 2] = 0.0    # n_pos
        State[:, 3] = 0.2    # initial c_target

        d_X = self.gpu.alloc(X0.nbytes)
        d_V = self.gpu.alloc(V0.nbytes)
        d_BestX = self.gpu.alloc(BestX.nbytes)
        d_BestMu = self.gpu.alloc(BestMu.nbytes)
        d_State = self.gpu.alloc(State.nbytes)
        d_Rot = self.gpu.alloc(rot_f32.nbytes if M_rot > 0 else 16)

        gpu_time = 0.0
        try:
            self.gpu.htod(d_X, X0)
            self.gpu.htod(d_V, V0)
            self.gpu.htod(d_BestX, BestX)
            self.gpu.htod(d_BestMu, BestMu)
            self.gpu.htod(d_State, State)
            if M_rot > 0:
                self.gpu.htod(d_Rot, np.ascontiguousarray(rot_f32, dtype=np.float32))

            block_threads = 256 if K >= 128 else (128 if K >= 64 else 64)

            def launch_chunk(obj_type: int, param: float, steps: int):
                nonlocal gpu_time
                t0 = time.perf_counter()
                self.gpu.launch(
                    fn,
                    (B, 1, 1),
                    (block_threads, 1, 1),
                    [
                        ctypes.c_uint64(d_X),
                        ctypes.c_uint64(d_V),
                        ctypes.c_uint64(d_BestX),
                        ctypes.c_uint64(d_BestMu),
                        ctypes.c_uint64(d_State),
                        ctypes.c_uint64(d_Rot),
                        ctypes.c_int(B),
                        ctypes.c_int(K),
                        ctypes.c_int(mode),
                        ctypes.c_int(M_rot),
                        ctypes.c_int(obj_type),
                        ctypes.c_float(param),
                        ctypes.c_int(steps),
                    ],
                    smem_bytes=smem_bytes,
                )
                self.gpu.sync()
                dt_k = time.perf_counter() - t0
                gpu_time += dt_k
                if duty_sleep_ratio > 0.0:
                    time.sleep(min(0.6, dt_k * duty_sleep_ratio))

            # Scale steps/chunk so every kernel stays well under ~200 ms (zero TDR risk!)
            work_per_step = K * K * max(1, M_rot)
            chunk_steps = 300 if work_per_step <= 45000 else (180 if work_per_step <= 140000 else 90)

            for wave in range(n_waves):
                # Phase A: Smooth-to-Sharp Shifted-LSE Continuation (long-range ordering -> sharp minimax!)
                # Wave 0 starts smooth (beta ~ 3/gap) to eliminate high-D voids; later waves start sharper from elites!
                if wave == 0:
                    # Initial smooth relaxation at fixed low beta to estimate gap cleanly
                    launch_chunk(0, 6.0, chunk_steps)
                    launch_chunk(0, 14.0, chunk_steps)
                self.gpu.dtoh(BestMu, d_BestMu)
                mu_med = float(np.percentile(BestMu, 15))
                gap = max(1e-3, 1.0 - min(0.999, mu_med))

                mults = (8.0, 22.0, 60.0, 170.0, 480.0) if wave == 0 else (28.0, 85.0, 250.0, 650.0)
                for mult in mults:
                    beta = min(4500.0, mult / gap)
                    # Reset dt gently at each beta jump so FIRE adapts smoothly
                    launch_chunk(0, beta, chunk_steps)
                    launch_chunk(0, beta, chunk_steps)

                # Phase B: Exact Bracketed Hertzian Minimax Bisection (pushes to ~1e-5..1e-6 right on GPU!)
                self.gpu.dtoh(State, d_State)
                self.gpu.dtoh(BestX, d_BestX)
                self.gpu.dtoh(BestMu, d_BestMu)
                mu_med = float(np.percentile(BestMu, 15))
                gap = max(1e-3, 1.0 - min(0.999, mu_med))
                self.gpu.htod(d_X, BestX)
                self.gpu.htod(d_V, V0)
                State[:, 0] = 0.06
                State[:, 1] = 0.22
                State[:, 2] = 0.0
                State[:, 3] = np.float32(0.012 * gap)
                self.gpu.htod(d_State, State)
                for _ in range(3):
                    launch_chunk(1, 0.0, chunk_steps)

                # Memetic Wave Cloning + Perturbation between waves!
                if wave + 1 < n_waves:
                    self.gpu.dtoh(BestMu, d_BestMu)
                    self.gpu.dtoh(BestX, d_BestX)
                    order = np.argsort(BestMu)
                    n_keep = max(8, B // 8)
                    elites = BestX[order[:n_keep]].copy()
                    X_next = np.empty_like(BestX)
                    X_next[:n_keep] = elites
                    n_mut = (3 * (B - n_keep)) // 4
                    for idx in range(n_keep, n_keep + n_mut):
                        src = elites[idx % n_keep].copy()
                        amp = float(0.06 + 0.22 * rng.random()) * math.sqrt(gap)
                        if idx % 2 == 0:
                            mask = rng.random(K) < 0.30
                            src[mask] += amp * rng.normal(size=(int(mask.sum()), D)).astype(np.float32)
                        else:
                            src += (0.45 * amp) * rng.normal(size=(K, D)).astype(np.float32)
                        src /= np.linalg.norm(src, axis=1, keepdims=True)
                        X_next[idx] = src
                    n_fresh = B - (n_keep + n_mut)
                    if n_fresh > 0:
                        xf = rng.normal(size=(n_fresh, K, D)).astype(np.float32)
                        xf /= np.linalg.norm(xf, axis=2, keepdims=True)
                        X_next[n_keep + n_mut:] = xf
                    BestX_next = X_next.copy()
                    BestMu_next = np.full(B, 2.0, dtype=np.float32)
                    BestMu_next[:n_keep] = BestMu[order[:n_keep]]
                    State[:, 0] = 0.06
                    State[:, 1] = 0.25
                    State[:, 2] = 0.0
                    State[:, 3] = np.float32(0.01 * gap)
                    self.gpu.htod(d_X, np.ascontiguousarray(X_next))
                    self.gpu.htod(d_V, V0)
                    self.gpu.htod(d_BestX, np.ascontiguousarray(BestX_next))
                    self.gpu.htod(d_BestMu, BestMu_next)
                    self.gpu.htod(d_State, State)

            self.gpu.dtoh(BestMu, d_BestMu)
            self.gpu.dtoh(BestX, d_BestX)
            order = np.argsort(BestMu)
            return BestX[order].astype(np.float64), BestMu[order].astype(np.float64), gpu_time
        finally:
            self.gpu.free(d_X)
            self.gpu.free(d_V)
            self.gpu.free(d_BestX)
            self.gpu.free(d_BestMu)
            self.gpu.free(d_State)
            self.gpu.free(d_Rot)
