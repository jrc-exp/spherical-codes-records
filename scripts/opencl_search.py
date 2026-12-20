"""Batched OpenCL candidate search. Requires double precision and 256-thread work groups."""

from pathlib import Path
import numpy as np
import pyopencl as cl


def score(x):
    y = x @ x.T
    np.fill_diagonal(y, -2)
    return y.max()


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def search(codes, scale=0.66, temperature=1.0, device=0):
    """Use a local context and kernels so different batches share no state."""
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
    devices = [
        dev
        for platform in cl.get_platforms()
        for dev in platform.get_devices()
        if dev.type & cl.device_type.GPU
        and dev.max_work_group_size >= 256
        and "cl_khr_fp64" in dev.extensions.split()
    ]
    if not 0 <= device < len(devices):
        raise ValueError("No matching OpenCL GPU")
    context = cl.Context([devices[device]])
    queue = cl.CommandQueue(context)
    src = Path(__file__).resolve().parents[1] / "src" / "spherical.cl"
    program = cl.Program(context, src.read_text(encoding="utf8")).build(
        options=[f"-DD={d}", "-cl-std=CL1.2"]
    )
    contacts, inverse, advance = program.contacts, program.inverse_blocks, program.anchored_wide

    def alloc(a):
        return cl.Buffer(context, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=a)

    def buf(size):
        return cl.Buffer(context, cl.mem_flags.READ_WRITE, int(size))

    def stage(states, p, steps, window, rate):
        B = len(states)
        D = states[0].shape[1]
        sizes = np.array([len(x) for x in states], np.int32)
        pitch = (int(max(sizes)) + 63) // 64 * 64
        base = np.zeros((B, pitch, D), np.float64)
        for b, x in enumerate(states):
            base[b, : len(x)] = x
        mu = np.array([score(x) for x in states], np.float64)
        assert (mu < 1).all()
        scales = np.sqrt(1.0 - mu)
        params = np.ones((B, 3), np.float32)
        params[:, 0] = scales
        params[:, 1] = rate
        delta = np.zeros_like(base, np.float32)
        ns = alloc(sizes)
        x = alloc(base)
        mus = alloc(mu)
        par = alloc(params)
        lengths = np.zeros((B, pitch), np.int32)
        ln = alloc(lengths)
        deg = min(pitch, D * 6 + 16)
        while True:
            adj = buf(B * pitch * deg * 4)
            gap = buf(B * pitch * deg * 4)
            contacts(
                queue,
                (pitch, B),
                (64, 1),
                x,
                ns,
                mus,
                ln,
                adj,
                gap,
                np.int32(pitch),
                np.int32(deg),
                np.float64(window),
            )
            cl.enqueue_copy(queue, lengths, ln).wait()
            if lengths.max() <= deg:
                break
            deg = int(lengths.max())
            assert deg <= pitch
        a = alloc(base.astype(np.float32))
        z = alloc(delta)
        energy = alloc(np.zeros(B, np.float32))
        scratch = buf(delta.nbytes * 2)
        metric = buf(B * pitch * (D * (D + 1) // 2) * 4)
        inverse(
            queue,
            (pitch, B),
            (64, 1),
            a,
            ns,
            ln,
            adj,
            par,
            metric,
            np.int32(pitch),
            np.int32(deg),
            np.float32(0.25),
        )
        for i in range(0, steps, 128):
            count = min(128, steps - i)
            advance(
                queue,
                (256 * B,),
                (256,),
                a,
                z,
                ns,
                ln,
                adj,
                gap,
                par,
                energy,
                np.int32(pitch),
                np.int32(deg),
                np.float32(p),
                np.float32(0.996 if p > 1.0e-13 else 0.986),
                np.float32(0.93),
                np.int32(-count if i else count),
                np.int32(0),
                scratch,
                metric,
            )
        cl.enqueue_copy(queue, delta, z).wait()
        result = []
        for b, x in enumerate(states):
            y = unit(x + delta[b, : len(x)].astype(np.float64) * scales[b])
            v = score(y)
            if np.isfinite(v) and v - mu[b] < window * 0.07 * (1.0 - mu[b]):
                result.append(y)
                rate[b] = min(1.0, rate[b] * 1.04)
            else:
                result.append(x)
                rate[b] = max(0.08, rate[b] * 0.56)
        return result

    states = [unit(x) for x in codes]
    rate = np.ones(len(states), np.float32)
    best = list(states)
    peaks = np.array([score(x) for x in states])
    schedule = [
        (3.1e-6, 4200, 0.014),
        (6.0e-7, 5000, 0.007),
        (8.0e-8, 5300, 0.0025),
        (8.0e-9, 4100, 0.0006),
        (7.0e-10, 4000, 0.00018),
        (5.0e-11, 3200, 0.00003),
        (2.0e-12, 2750, 4.0e-6),
        (7.0e-14, 2400, 4.0e-7),
        (2.0e-15, 1900, 6.0e-8),
        (6.0e-17, 1100, 1.0e-8),
    ]
    for i, (p, steps, window) in enumerate(schedule):
        factor = temperature ** max(0.0, 1 - i / 5)
        states = stage(
            states, p * factor, max(2, 2 * round(steps * scale / 2)), window * factor**0.5, rate
        )
        scores = np.array([score(x) for x in states])
        for b in np.flatnonzero(scores < peaks):
            best[b] = states[b]
            peaks[b] = scores[b]
    return best
