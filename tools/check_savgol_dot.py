#!/usr/bin/env python3
"""Checks the dot product of --macs3-legacy-summits against NumPy, bit for bit.

MACS computes its smoothed slope as numpy.convolve(weights[::-1], signal,
'valid'), which calls the dot product of the linear algebra library NumPy runs
on. tools/savgol_dot_emul.cc adds in the order of OpenBLAS's Haswell kernel, as
RapidMACS does. This script compiles it and compares the two on three kinds of
pileup for every odd window from 3 to the given top (default 2001). Run it with
the Python of the MACS3 installation, on a processor for which OpenBLAS selects
the Haswell kernels (or with OPENBLAS_CORETYPE=Haswell):

  CXX=g++ /path/to/macs3-env/bin/python tools/check_savgol_dot.py [top]
"""
import ctypes
import os
import subprocess
import sys
import tempfile

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
top = int(sys.argv[1]) if len(sys.argv) > 1 else 2001
with tempfile.TemporaryDirectory() as tmp:
    lib = os.path.join(tmp, 'savgol_dot_emul.so')
    subprocess.check_call([os.environ.get('CXX', 'c++'), '-O2', '-ffp-contract=off', '-shared', '-fPIC', '-o', lib,
                           os.path.join(here, 'savgol_dot_emul.cc')])
    emul = ctypes.CDLL(lib).savgol_slopes
    emul.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]
    rng = np.random.RandomState(11)
    differ = []
    for w in range(3, top + 1, 2):
        half = (w - 1) // 2
        b = np.array([[1, k, k**2] for k in range(-half, half + 1)], dtype='i8')
        m = np.ascontiguousarray(np.linalg.pinv(b)[1])
        n = w + 300
        for kind in range(3):
            if kind == 0:
                signal = rng.poisson(30, n).astype('f4')
            elif kind == 1:
                signal = (rng.poisson(8, n) * np.float32(0.7312)).astype('f4')
            else:
                signal = np.repeat(rng.poisson(50, n // 7 + 1), 7)[:n].astype('f4')
            x = np.ascontiguousarray(signal.astype('f8'))
            ref = np.convolve(m[::-1], x, mode='valid')
            out = np.empty(len(ref))
            emul(n, x.ctypes.data, w, m.ctypes.data, out.ctypes.data)
            if not np.array_equal(out.view('i8'), ref.view('i8')):
                differ.append(w)
                break
try:
    from threadpoolctl import threadpool_info
    library = '; '.join('%s %s, %s kernels' % (i.get('internal_api'), i.get('version'), i.get('architecture'))
                        for i in threadpool_info())
except ImportError:
    library = 'library not recorded (threadpoolctl is not installed)'
print('NumPy %s; %s' % (np.__version__, library))
print('odd windows 3 to %d: %d of %d differ from numpy.convolve%s' % (top, len(differ), (top - 1) // 2,
                                                                    ': ' + ', '.join(map(str, differ[:20])) if differ else ''))
sys.exit(1 if differ else 0)
