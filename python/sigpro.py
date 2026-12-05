import ctypes
import os
import numpy as np

# Window type constants (matching sigpro.h)
WT_RECT = 0
WT_BARTLET = 1
WT_HANNING = 2
WT_HAMMING = 3
WT_BLACKMAN = 4
WT_NUTTALL = 5

_WINDOW_MAP = {
    "rect": WT_RECT,
    "bartlet": WT_BARTLET,
    "bartlett": WT_BARTLET,
    "hanning": WT_HANNING,
    "hann": WT_HANNING,
    "hamming": WT_HAMMING,
    "blackman": WT_BLACKMAN,
    "nuttall": WT_NUTTALL,
}

_FT_MAP = {
    "lowpass": 0,
    "highpass": 1,
    "bandpass": 2,
    "bandstop": 3,
}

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

_F32_PTR = np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS")


def _as_interleaved_f32(x):
    """Accept complex64/complex128 (len N) or interleaved float32 (len 2*N)."""
    arr = np.asarray(x)
    if np.iscomplexobj(arr):
        c64 = np.ascontiguousarray(arr, dtype=np.complex64)
        return c64.view(np.float32), c64.size, True
    f32 = np.ascontiguousarray(arr, dtype=np.float32)
    if f32.ndim != 1 or f32.size == 0 or f32.size % 2 != 0:
        raise ValueError("Complex input as float array must be 1D with positive even length (2*N)")
    return f32, f32.size // 2, False


def _validate_iir_design(n, wn, btype, max_order=None):
    if n < 1:
        raise ValueError(f"Filter order n must be >= 1, got {n}")
    if max_order is not None and n > max_order:
        raise ValueError(f"Filter order n must be <= {max_order}, got {n}")

    key = btype.lower()
    if key not in _FT_MAP:
        raise ValueError(
            f"Invalid btype '{btype}'. Expected one of {tuple(_FT_MAP.keys())}"
        )
    ft = _FT_MAP[key]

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
    return ft, wn_arr, nc


# -------------------------------------------------------------------------
# C function signatures
# -------------------------------------------------------------------------
libsigpro.sp_version.argtypes = []
libsigpro.sp_version.restype = ctypes.c_char_p

libsigpro.sp_butter.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int]
libsigpro.sp_butter.restype = None

libsigpro.sp_bessel.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int]
libsigpro.sp_bessel.restype = None

libsigpro.sp_cheby.argtypes = [
    _F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int, ctypes.c_double
]
libsigpro.sp_cheby.restype = None

libsigpro.sp_nxtpow2.argtypes = [ctypes.c_int]
libsigpro.sp_nxtpow2.restype = ctypes.c_int

libsigpro.sp_fft.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_fft.restype = ctypes.c_int

libsigpro.sp_ifft.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_ifft.restype = ctypes.c_int

libsigpro.sp_rcfft.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_rcfft.restype = ctypes.c_int

libsigpro.sp_crfft.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_crfft.restype = ctypes.c_int

libsigpro.sp_chirp.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_chirp.restype = None

libsigpro.sp_filter.argtypes = [
    _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int, _F32_PTR, _F32_PTR, ctypes.c_int
]
libsigpro.sp_filter.restype = ctypes.c_int

libsigpro.sp_filterz.argtypes = [
    _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int, _F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR
]
libsigpro.sp_filterz.restype = ctypes.c_int

libsigpro.sp_fftfilt.argtypes = [
    _F32_PTR, ctypes.c_int, _F32_PTR, _F32_PTR, ctypes.c_int, ctypes.c_int
]
libsigpro.sp_fftfilt.restype = ctypes.c_int

libsigpro.sp_freqz.argtypes = [
    _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int,
    _F32_PTR, _F32_PTR, ctypes.c_int, ctypes.c_double
]
libsigpro.sp_freqz.restype = ctypes.c_int

libsigpro.sp_transfer.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR]
libsigpro.sp_transfer.restype = ctypes.c_int

libsigpro.sp_firdb.argtypes = [
    _F32_PTR, ctypes.c_int, ctypes.c_double, _F32_PTR, _F32_PTR, ctypes.c_int
]
libsigpro.sp_firdb.restype = ctypes.c_int

libsigpro.sp_freqshape.argtypes = [
    _F32_PTR, _F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR, _F32_PTR, ctypes.c_int
]
libsigpro.sp_freqshape.restype = ctypes.c_int

libsigpro.sp_frqshp.argtypes = [
    _F32_PTR, _F32_PTR, ctypes.c_int, ctypes.c_int, ctypes.c_double,
    _F32_PTR, _F32_PTR, ctypes.c_int, ctypes.c_int
]
libsigpro.sp_frqshp.restype = ctypes.c_int

libsigpro.sp_cdb.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int]
libsigpro.sp_cdb.restype = None

libsigpro.sp_cph.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int]
libsigpro.sp_cph.restype = None

libsigpro.sp_cgd.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int, ctypes.c_double]
libsigpro.sp_cgd.restype = None

libsigpro.sp_cmagsq.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int]
libsigpro.sp_cmagsq.restype = None

libsigpro.sp_unwrap.argtypes = [_F32_PTR, _F32_PTR, ctypes.c_int]
libsigpro.sp_unwrap.restype = None

libsigpro.sp_rand.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_rand.restype = None

libsigpro.sp_randn.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_randn.restype = None

libsigpro.sp_randflat.argtypes = [_F32_PTR, ctypes.c_int]
libsigpro.sp_randflat.restype = ctypes.c_int

libsigpro.sp_randseed.argtypes = [ctypes.c_uint32]
libsigpro.sp_randseed.restype = None

libsigpro.sp_linspace.argtypes = [_F32_PTR, ctypes.c_int, ctypes.c_double, ctypes.c_double]
libsigpro.sp_linspace.restype = None

libsigpro.sp_window.argtypes = [_F32_PTR, ctypes.c_int, ctypes.c_int]
libsigpro.sp_window.restype = ctypes.c_int

libsigpro.sp_convert.argtypes = [
    _F32_PTR, ctypes.c_int, _F32_PTR, ctypes.c_int, ctypes.c_double, ctypes.c_int
]
libsigpro.sp_convert.restype = ctypes.c_int

libsigpro.sp_interp.argtypes = [
    _F32_PTR, _F32_PTR, ctypes.c_int, _F32_PTR, _F32_PTR, ctypes.c_int
]
libsigpro.sp_interp.restype = ctypes.c_int


# -------------------------------------------------------------------------
# Public Python API
# -------------------------------------------------------------------------
def version():
    """Returns the SIGPRO library version."""
    return libsigpro.sp_version().decode("utf-8")


def nxtpow2(n):
    """Returns the smallest power of 2 greater than or equal to n."""
    return int(libsigpro.sp_nxtpow2(int(n)))


def butter(n, wn, btype="lowpass"):
    """
    Butterworth IIR filter design.
    Returns (b, a) coefficients of length n + 1 for lowpass/highpass
    and 2*n + 1 for bandpass/bandstop.
    """
    ft, wn_arr, nc = _validate_iir_design(n, wn, btype)
    b = np.zeros(nc, dtype=np.float32)
    a = np.zeros(nc, dtype=np.float32)
    libsigpro.sp_butter(b, a, n, wn_arr, ft)
    return b, a


def bessel(n, wn, btype="lowpass"):
    """
    Bessel IIR filter design (order 1 <= n <= 16).
    Returns (b, a) coefficients of length n + 1 for lowpass/highpass
    and 2*n + 1 for bandpass/bandstop.
    """
    ft, wn_arr, nc = _validate_iir_design(n, wn, btype, max_order=16)
    b = np.zeros(nc, dtype=np.float32)
    a = np.zeros(nc, dtype=np.float32)
    libsigpro.sp_bessel(b, a, n, wn_arr, ft)
    return b, a


def cheby(n, wn, btype="lowpass", ripple=0.5):
    """
    Chebyshev Type I IIR filter design with passband ripple in dB.
    Returns (b, a) coefficients of length n + 1 for lowpass/highpass
    and 2*n + 1 for bandpass/bandstop.
    """
    if ripple <= 0.0:
        raise ValueError(f"Passband ripple must be > 0 dB, got {ripple}")
    ft, wn_arr, nc = _validate_iir_design(n, wn, btype)
    b = np.zeros(nc, dtype=np.float32)
    a = np.zeros(nc, dtype=np.float32)
    libsigpro.sp_cheby(b, a, n, wn_arr, ft, float(ripple))
    return b, a


def fft(x, inverse=False):
    """
    Complex-to-complex FFT or inverse FFT.
    Accepts either a 1D complex array of power-of-2 length N (returns complex64)
    or an interleaved float32 array of length 2*N (returns float32 copy).
    Note: sp_fft uses the +j*2*pi*k*n/N sign convention (equivalent to N * np.fft.ifft).
    """
    f32, n, was_complex = _as_interleaved_f32(x)
    buf = np.array(f32, dtype=np.float32, copy=True)
    err = libsigpro.sp_ifft(buf, n) if inverse else libsigpro.sp_fft(buf, n)
    if err != 0:
        raise ValueError(f"FFT returned error code {err}")
    return buf.view(np.complex64) if was_complex else buf


def rcfft(x):
    """
    Real-to-complex FFT for a real 1D array of power-of-2 length N.
    Returns a complex64 array of length N//2 + 1.
    """
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    n = x_c.size
    if n < 2 or (n & (n - 1)) != 0:
        raise ValueError(f"Input length must be a power of 2 >= 2, got {n}")
    buf = np.zeros(n + 2, dtype=np.float32)
    buf[:n] = x_c
    err = libsigpro.sp_rcfft(buf, n)
    if err != 0:
        raise ValueError(f"sp_rcfft returned error code {err}")
    return buf.view(np.complex64)


def crfft(X, n=None):
    """
    Complex-to-real inverse FFT.
    Takes a complex64 array of length N//2 + 1 (or interleaved float32 of length N + 2)
    and returns a real float32 array of length N.
    """
    f32, n_bins, _ = _as_interleaved_f32(X)
    if n is None:
        n = (n_bins - 1) * 2
    if n < 2 or (n & (n - 1)) != 0 or n_bins != n // 2 + 1:
        raise ValueError(f"Expected {n // 2 + 1} complex frequency bins for power-of-2 n={n}, got {n_bins}")
    buf = np.array(f32, dtype=np.float32, copy=True)
    err = libsigpro.sp_crfft(buf, n)
    if err != 0:
        raise ValueError(f"sp_crfft returned error code {err}")
    return buf[:n].copy()


def chirp(n):
    """Generates a frequency sweep signal of length n."""
    if n < 1:
        raise ValueError(f"Length n must be >= 1, got {n}")
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_chirp(x, n)
    return x


def filter(b, a, x):
    """
    IIR/FIR filter.
    Returns the filtered signal y (does not mutate b or a).
    """
    b_c = np.array(b, dtype=np.float32, copy=True)
    a_c = np.array(a, dtype=np.float32, copy=True)
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    y_c = np.zeros_like(x_c)

    err = libsigpro.sp_filter(b_c, b_c.size, a_c, a_c.size, x_c, y_c, x_c.size)
    if err != 0:
        raise ValueError(f"sp_filter returned error code {err}")
    return y_c


def filterz(b, a, x, z=None):
    """
    IIR/FIR filter with explicit delay-line state z for streaming/chunked filtering.
    Returns (y, z_out).
    """
    b_c = np.array(b, dtype=np.float32, copy=True)
    a_c = np.array(a, dtype=np.float32, copy=True)
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    y_c = np.zeros_like(x_c)
    nz = max(b_c.size, a_c.size) - 1
    if z is None:
        z_c = np.zeros(max(nz, 1), dtype=np.float32)
    else:
        z_c = np.array(z, dtype=np.float32, copy=True)
        if z_c.size < nz:
            raise ValueError(f"State array z must have length >= {nz}, got {z_c.size}")
        if z_c.size == 0:
            z_c = np.zeros(1, dtype=np.float32)

    err = libsigpro.sp_filterz(b_c, b_c.size, a_c, a_c.size, x_c, y_c, x_c.size, z_c)
    if err != 0:
        raise ValueError(f"sp_filterz returned error code {err}")
    return y_c, z_c[:nz]


def fftfilt(b, x, wrap=False):
    """FIR filter using overlap-add FFT convolution."""
    b_c = np.ascontiguousarray(b, dtype=np.float32)
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    y_c = np.zeros_like(x_c)
    err = libsigpro.sp_fftfilt(b_c, b_c.size, x_c, y_c, x_c.size, int(bool(wrap)))
    if err != 0:
        raise ValueError(f"sp_fftfilt returned error code {err}")
    return y_c


def freqz(b, a, f, fs):
    """
    Compute complex IIR/FIR filter frequency response H(f) at frequencies f (Hz)
    for sample rate fs (Hz). Returns a complex64 array of length len(f).
    """
    b_c = np.ascontiguousarray(b, dtype=np.float32)
    a_c = np.ascontiguousarray(a, dtype=np.float32)
    f_c = np.ascontiguousarray(f, dtype=np.float32)
    h_buf = np.zeros(f_c.size * 2, dtype=np.float32)
    err = libsigpro.sp_freqz(b_c, b_c.size, a_c, a_c.size, f_c, h_buf, f_c.size, float(fs))
    if err != 0:
        raise ValueError(f"sp_freqz returned error code {err}")
    return h_buf.view(np.complex64)


def transfer(stimulus, response):
    """
    Compute complex transfer function H = FFT(response) / FFT(stimulus)
    for equal-length power-of-2 real signals. Returns complex64 of length N//2 + 1.
    """
    x_c = np.ascontiguousarray(stimulus, dtype=np.float32)
    y_c = np.ascontiguousarray(response, dtype=np.float32)
    if x_c.size != y_c.size:
        raise ValueError("stimulus and response must have equal length")
    n = x_c.size
    if n < 2 or (n & (n - 1)) != 0:
        raise ValueError(f"Signal length must be a power of 2 >= 2, got {n}")
    h_buf = np.zeros(n + 2, dtype=np.float32)
    err = libsigpro.sp_transfer(x_c, y_c, n, h_buf)
    if err != 0:
        raise ValueError(f"sp_transfer returned error code {err}")
    return h_buf.view(np.complex64)


def firdb(nb, fs, freq_table, atten_db):
    """
    Design a zero-phase-shifted FIR filter of length nb from a frequency/attenuation (dB) table.
    """
    fr_c = np.ascontiguousarray(freq_table, dtype=np.float32)
    at_c = np.ascontiguousarray(atten_db, dtype=np.float32)
    if fr_c.size != at_c.size:
        raise ValueError("freq_table and atten_db must have equal length")
    b = np.zeros(nb, dtype=np.float32)
    err = libsigpro.sp_firdb(b, int(nb), float(fs), fr_c, at_c, fr_c.size)
    if err != 0:
        raise ValueError(f"sp_firdb returned error code {err}")
    return b


def freqshape(f, x, freq_table, atten_db):
    """Frequency-domain shaping of power-of-2 signal x given bin frequencies f and attenuation table."""
    f_c = np.ascontiguousarray(f, dtype=np.float32)
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    fr_c = np.ascontiguousarray(freq_table, dtype=np.float32)
    at_c = np.ascontiguousarray(atten_db, dtype=np.float32)
    n = x_c.size
    if n < 2 or (n & (n - 1)) != 0:
        raise ValueError(f"Signal length must be a power of 2 >= 2, got {n}")
    if f_c.size != n // 2 + 1:
        raise ValueError(f"Expected f of length {n // 2 + 1}, got {f_c.size}")
    if fr_c.size != at_c.size:
        raise ValueError("freq_table and atten_db must have equal length")
    y_buf = np.zeros(n + 2, dtype=np.float32)
    err = libsigpro.sp_freqshape(f_c, x_c, y_buf, n, fr_c, at_c, fr_c.size)
    if err != 0:
        raise ValueError(f"sp_freqshape returned error code {err}")
    return y_buf[:n].copy()


def frqshp(x, nb, fs, freq_table, atten_db, wrap=False):
    """Frequency shaping via FIR design + FFT filtering."""
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    fr_c = np.ascontiguousarray(freq_table, dtype=np.float32)
    at_c = np.ascontiguousarray(atten_db, dtype=np.float32)
    if fr_c.size != at_c.size:
        raise ValueError("freq_table and atten_db must have equal length")
    y_buf = np.zeros(x_c.size + 2, dtype=np.float32)
    err = libsigpro.sp_frqshp(
        x_c, y_buf, x_c.size, int(nb), float(fs), fr_c, at_c, fr_c.size, int(bool(wrap))
    )
    if err != 0:
        raise ValueError(f"sp_frqshp returned error code {err}")
    return y_buf[:x_c.size].copy()


def cdb(x):
    """Complex magnitude in decibels (20*log10(|x|))."""
    f32, n, _ = _as_interleaved_f32(x)
    y = np.zeros(n, dtype=np.float32)
    libsigpro.sp_cdb(f32, y, n)
    return y


def cph(x):
    """Complex phase in cycles (atan2(im, re) / (2*pi))."""
    f32, n, _ = _as_interleaved_f32(x)
    y = np.zeros(n, dtype=np.float32)
    libsigpro.sp_cph(f32, y, n)
    return y


def cgd(x, df):
    """Complex group delay in seconds for frequency spacing df (Hz)."""
    f32, n, _ = _as_interleaved_f32(x)
    y = np.zeros(n, dtype=np.float32)
    libsigpro.sp_cgd(f32, y, n, float(df))
    return y


def cmagsq(x):
    """Complex magnitude squared (|x|^2) as real float32 array of length N."""
    f32, n, _ = _as_interleaved_f32(x)
    y_buf = np.zeros(n * 2, dtype=np.float32)
    libsigpro.sp_cmagsq(f32, y_buf, n)
    return y_buf[0::2].copy()


def unwrap(phase_cycles):
    """Unwrap phase given in cycles."""
    x_c = np.ascontiguousarray(phase_cycles, dtype=np.float32)
    y = np.zeros_like(x_c)
    libsigpro.sp_unwrap(x_c, y, x_c.size)
    return y


def randseed(seed):
    """Set the SIGPRO random number generator seed."""
    libsigpro.sp_randseed(ctypes.c_uint32(int(seed)))


def rand(n):
    """Generates uniform random values in [0, 1) of length n."""
    if n < 1:
        raise ValueError(f"Length n must be >= 1, got {n}")
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_rand(x, n)
    return x


def randn(n):
    """Generates standard normal random values of length n."""
    if n < 1:
        raise ValueError(f"Length n must be >= 1, got {n}")
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_randn(x, n)
    return x


def randflat(n):
    """Generates random waveform of power-of-2 length n with flat magnitude spectrum."""
    if n < 2 or (n & (n - 1)) != 0:
        raise ValueError(f"Length n must be a power of 2 >= 2, got {n}")
    x = np.zeros(n, dtype=np.float32)
    err = libsigpro.sp_randflat(x, n)
    if err != 0:
        raise ValueError(f"sp_randflat returned error code {err}")
    return x


def linspace(start, stop, n):
    """Generates n linearly spaced float32 values from start to stop."""
    if n < 1:
        raise ValueError(f"Length n must be >= 1, got {n}")
    x = np.zeros(n, dtype=np.float32)
    libsigpro.sp_linspace(x, n, float(start), float(stop))
    return x


def window(n, wtype="hamming"):
    """
    Generate a window function of length n.
    wtype may be an integer WT_* constant or name:
    'rect', 'bartlet'/'bartlett', 'hanning'/'hann', 'hamming', 'blackman', 'nuttall'.
    """
    if n < 1:
        raise ValueError(f"Length n must be >= 1, got {n}")
    if isinstance(wtype, str):
        key = wtype.lower()
        if key not in _WINDOW_MAP:
            raise ValueError(
                f"Invalid window type '{wtype}'. Expected one of {tuple(_WINDOW_MAP.keys())}"
            )
        wt = _WINDOW_MAP[key]
    else:
        wt = int(wtype)
    y = np.zeros(n, dtype=np.float32)
    err = libsigpro.sp_window(y, n, wt)
    if err != 0:
        raise ValueError(f"sp_window returned error code {err}")
    return y


def convert(x, n_out, ratio=0.0, wrap=False):
    """
    Convert sample rate of 1D signal x to output length n_out.
    If ratio == 0.0, uses n_out / len(x).
    """
    x_c = np.ascontiguousarray(x, dtype=np.float32)
    if n_out < 1:
        raise ValueError(f"Output length n_out must be >= 1, got {n_out}")
    y = np.zeros(n_out, dtype=np.float32)
    err = libsigpro.sp_convert(x_c, x_c.size, y, int(n_out), float(ratio), int(bool(wrap)))
    if err != 0:
        raise ValueError(f"sp_convert returned error code {err}")
    return y


def interp(x_table, y_table, x_query):
    """
    Piecewise-linear table interpolation matching sp_interp.
    x_table must be monotonically non-decreasing; all x_query values must lie in
    [x_table[0], x_table[-1]].
    """
    x1 = np.ascontiguousarray(x_table, dtype=np.float32)
    y1 = np.ascontiguousarray(y_table, dtype=np.float32)
    x2 = np.ascontiguousarray(x_query, dtype=np.float32)
    if x1.size != y1.size:
        raise ValueError("x_table and y_table must have equal length")
    y2 = np.zeros(x2.size, dtype=np.float32)
    err = libsigpro.sp_interp(x1, y1, x1.size, x2, y2, x2.size)
    if err != 0:
        raise ValueError(f"sp_interp returned error code {err}")
    return y2
