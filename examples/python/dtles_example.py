"""Run with python3 examples/python/dtles_example.py /path/to/libsabra.dylib or .so."""

import ctypes as ct
import sys
from pathlib import Path

import numpy as np


class Params(ct.Structure):
    _fields_ = [
        ("N", ct.c_int), ("nreg", ct.c_int), ("recompute_dt1", ct.c_int),
        ("eps", ct.c_double), ("T", ct.c_double), ("D", ct.c_double), ("C", ct.c_double),
        ("bm1_re", ct.c_double), ("bm1_im", ct.c_double),
        ("b0_re", ct.c_double), ("b0_im", ct.c_double),
        ("blowup_energy", ct.c_double), ("max_steps", ct.c_int64),
    ]


def main(library):
    lib = ct.CDLL(str(Path(library).resolve()))
    lib.sabra_dtles_abi_version.argtypes = []
    lib.sabra_dtles_abi_version.restype = ct.c_int
    if lib.sabra_dtles_abi_version() != 1:
        raise RuntimeError("Expected DT-LES ABI 1")

    array = np.ctypeslib.ndpointer
    complex_buffer = array(dtype=np.complex128, flags="C_CONTIGUOUS")
    run = lib.sabra_dtles_run
    run.argtypes = [
        ct.POINTER(Params), complex_buffer, ct.c_uint64, ct.c_int64, ct.c_int64,
        ct.c_int, ct.c_int, complex_buffer, array(dtype=np.int64, flags="C_CONTIGUOUS"),
        array(dtype=np.intc, flags="C_CONTIGUOUS"), ct.c_char_p, ct.c_size_t,
    ]
    run.restype = ct.c_int

    p = Params(N=8, nreg=2, recompute_dt1=1, eps=0.1, T=0.5, D=1, C=0.5,
               bm1_re=1, b0_re=1, blowup_energy=1e8, max_steps=100000)
    members, recorded = 4, 2
    initial = np.zeros(p.N, dtype=np.complex128)
    initial[0] = 1
    out = np.empty((members, recorded), dtype=np.complex128)
    steps = np.empty(members, dtype=np.int64)
    status = np.empty(members, dtype=np.intc)
    error = ct.create_string_buffer(256)
    code = run(ct.byref(p), initial, 0, 0, members, recorded, 0,
               out, steps, status, error, len(error))
    if code:
        raise RuntimeError(error.value.decode())
    if status.any():
        raise RuntimeError(f"Incomplete members: {status}")
    print(out)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {sys.argv[0]} PATH_TO_LIBSABRA")
    main(sys.argv[1])
