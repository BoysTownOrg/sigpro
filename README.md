SIGPRO

Synopsis

SIGPRO is a library of signal-processing functions designed to assist in the development of auditory research software. Current functions include random number generators, fft, inverse fft, frequency shaping (filtering), and sample rate conversion. Limited support is provided for loading and saving MATLAB (version 4) binary (MAT) files. 

Code Example

    // Butterworth filter
    sp_butter(b, a, no, wn, ft);        // filter coefficients
    sp_filter(b, nc, a, nc, x, y, np);  // impulse response

Motivation

To provide C programs with basic signal-processing functions available in MATLAB.

Installation

Download the repo from https://github.com/BoysTownOrg/sigpro.

CMake (recommended, cross-platform for macOS, Linux, and Windows):

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

Makefiles (`Makefile`, `makefile.mac`, `makefile.lnx`) and Visual Studio solutions (`VS18`, legacy `VS16`/`VS9`) are also provided:

    # Build static library and run C tests (macOS)
    make -f makefile.mac test

    # Build shared library and run Python tests
    make -f makefile.mac libsigpro.so
    python3 python/test_sigpro.py

Python Bindings

A zero-dependency `ctypes` + NumPy wrapper is provided in `python/sigpro.py` covering filter design (`butter`, `bessel`, `cheby`), filtering (`filter`, `filterz`, `fftfilt`, `freqz`, `firdb`, `freqshape`, `frqshp`), FFT/spectral tools (`fft`, `rcfft`, `crfft`, `transfer`, `cdb`, `cph`, `cgd`, `cmagsq`, `unwrap`, `nxtpow2`), and signal utilities (`chirp`, `rand`, `randn`, `randflat`, `randseed`, `linspace`, `window`, `convert`):

    import sys
    sys.path.insert(0, "python")
    import sigpro

    b, a = sigpro.butter(4, 0.25, "lowpass")
    y = sigpro.filter(b, a, sigpro.rand(500))
    X = sigpro.rcfft(sigpro.chirp(256))

API Reference

The API is described in the User Manual at https://github.com/BoysTownOrg/sigpro/blob/master/sigpro.pdf.

Tests

Test programs are provided to demonstrate several features of functions included in the library:

    tst_afd - test analog-filter design
    tst_cpx - test writing & reading complex data in MAT files
    tst_fft - test real & complex FFT and inverse FFT
    tst_mat - test MAT file save & load
    tst_min - test fmins function
    tst_shp - test frequency-shaping functions
    tst_src - test sampling-rate conversion
    tst_tb  - test tone-burst waveform calculation
    tst_wav - test WAV file read & write
    tst_xfr - test transfer-function computation

Contributors

Report bugs to Stephen.Neely@boystown.org.

License

Distributed under a creative commons license (BY-NC-SA).

