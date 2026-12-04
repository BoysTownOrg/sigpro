import ctypes
import numpy as np
import os

# Try to find the shared library
_repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_env_lib = os.environ.get("SIGPRO_LIB_PATH")
_lib_candidates = ([_env_lib] if _env_lib else []) + [
    os.path.join(_repo_root, "libsigpro.so"),
    os.path.join(_repo_root, "libsigpro.dylib"),
    os.path.join(_repo_root, "sigpro.dll"),
    os.path.join(_repo_root, "build", "libsigpro.so"),
    os.path.join(_repo_root, "build", "libsigpro.dylib"),
    os.path.join(_repo_root, "build", "sigpro.dll"),
    os.path.join(_repo_root, "build", "Release", "sigpro.dll"),
    "libsigpro.so",
    "libsigpro.dylib",
    "sigpro.dll",
]
lib_path = next((p for p in _lib_candidates if p and os.path.exists(p)), "libsigpro.so")

try:
    libsigpro = ctypes.CDLL(lib_path)
except OSError:
    raise RuntimeError(
        f"Could not load SIGPRO shared library from {lib_path}. "
        "Please build it first using CMake ('cmake -B build && cmake --build build') "
        "or 'make libsigpro.so', or set SIGPRO_LIB_PATH."
    )

# -------------------------------------------------------------------------
# sp_version
# -------------------------------------------------------------------------
libsigpro.sp_version.restype = ctypes.c_char_p

def version():
    """Returns the SIGPRO library version."""
    return libsigpro.sp_version().decode('utf-8')

# -------------------------------------------------------------------------
# sp_butter
# -------------------------------------------------------------------------
libsigpro.sp_butter.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int,
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]

libsigpro.sp_butter.restype = None

def butter(n, wn, btype='lowpass'):
    """
    Butterworth filter design.
    Returns (b, a) coefficients of length n + 1 for lowpass/highpass
    and 2*n + 1 for bandpass/bandstop.
    btype must be one of 'lowpass', 'highpass', 'bandpass', 'bandstop'.
    """
    if n < 1:
        raise ValueError(f"Filter order n must be >= 1, got {n}")

    ft_map = {'lowpass': 0, 'highpass': 1, 'bandpass': 2, 'bandstop': 3}
    key = btype.lower()
    if key not in ft_map:
        raise ValueError(
            f"Invalid btype '{btype}'. Expected one of {tuple(ft_map.keys())}"
        )
    ft = ft_map[key]

    wn_arr = np.ascontiguousarray(np.atleast_1d(wn), dtype=np.float32)
    expected_wn = 2 if ft >= 2 else 1
    if wn_arr.size != expected_wn:
        raise ValueError(
            f"btype='{key}' requires {expected_wn} cutoff frequency value(s), "
            f"got {wn_arr.size}"
        )
    if np.any((wn_arr <= 0.0) | (wn_arr >= 1.0)):
        raise ValueError("Cutoff frequencies wn must lie strictly in (0, 1)")
    if expected_wn == 2 and wn_arr[0] >= wn_arr[1]:
        raise ValueError("Bandpass/bandstop cutoffs must satisfy wn[0] < wn[1]")

    nc = (2 * n + 1) if ft >= 2 else (n + 1)
    b = np.zeros(nc, dtype=np.float32)
    a = np.zeros(nc, dtype=np.float32)

    libsigpro.sp_butter(b, a, n, wn_arr, ft)
    return b, a

# -------------------------------------------------------------------------
# sp_fft / sp_ifft
# -------------------------------------------------------------------------
libsigpro.sp_fft.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]
libsigpro.sp_ifft.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]

libsigpro.sp_fft.restype = ctypes.c_int
libsigpro.sp_ifft.restype = ctypes.c_int

def fft(x, inverse=False):
    """
    Complex-to-complex FFT or iFFT in place.
    x must be a 1D complex array (interleaved real, imag) of size 2*N where N is power of 2.
    Returns the transformed array (which is modified in-place).
    """
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    if len(x_c) == 0 or len(x_c) % 2 != 0:
        raise ValueError("Input array length must be a positive even integer (2*N)")
    n = len(x_c) // 2
    if inverse:
        err = libsigpro.sp_ifft(x_c, n)
    else:
        err = libsigpro.sp_fft(x_c, n)
    if err != 0:
        raise ValueError(f"FFT returned error code {err}")
    return x_c

# -------------------------------------------------------------------------
# sp_chirp
# -------------------------------------------------------------------------
libsigpro.sp_chirp.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]

def chirp(n):
    """Generates a frequency sweep signal of length n."""
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_chirp(x, n)
    return x

# -------------------------------------------------------------------------
# sp_filter
# -------------------------------------------------------------------------
libsigpro.sp_filter.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int,
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int,
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]

def filter(b, a, x):
    """
    IIR filter.
    Returns the filtered signal y.
    """
    b_c = np.ascontiguousarray(b, dtype=np.float32)
    a_c = np.ascontiguousarray(a, dtype=np.float32)
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    y_c = np.zeros_like(x_c)
    
    err = libsigpro.sp_filter(b_c, len(b_c), a_c, len(a_c), x_c, y_c, len(x_c))
    if err != 0:
        raise ValueError(f"sp_filter returned error code {err}")
    return y_c

# -------------------------------------------------------------------------
# sp_rand
# -------------------------------------------------------------------------
libsigpro.sp_rand.argtypes = [
    np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS'),
    ctypes.c_int
]

def rand(n):
    """Generates uniform random values of length n."""
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_rand(x, n)
    return x
