import os
import tempfile
import unittest
import numpy as np
import sigpro


class TestSigpro(unittest.TestCase):
    def test_version(self):
        v = sigpro.version()
        self.assertIsInstance(v, str)
        self.assertTrue(len(v) > 0)
        print("SIGPRO Version:", v)

    def test_nxtpow2(self):
        self.assertEqual(sigpro.nxtpow2(1), 1)
        self.assertEqual(sigpro.nxtpow2(5), 8)
        self.assertEqual(sigpro.nxtpow2(16), 16)
        self.assertEqual(sigpro.nxtpow2(1000), 1024)

    def test_rand_and_seed(self):
        sigpro.randseed(12345)
        x1 = sigpro.rand(200)
        sigpro.randseed(12345)
        x2 = sigpro.rand(200)
        np.testing.assert_array_equal(x1, x2)
        self.assertTrue(np.all((x1 >= 0.0) & (x1 <= 1.0)))

    def test_randn_distribution(self):
        sigpro.randseed(42)
        x = sigpro.randn(20000)
        self.assertEqual(len(x), 20000)
        self.assertAlmostEqual(float(np.mean(x)), 0.0, delta=0.05)
        self.assertAlmostEqual(float(np.std(x)), 1.0, delta=0.05)

    def test_randflat_spectrum(self):
        sigpro.randseed(7)
        x = sigpro.randflat(256)
        spec = sigpro.rcfft(x)
        mags = np.abs(spec)
        # All frequency bins should have identical magnitude (~1.0)
        np.testing.assert_allclose(mags, np.ones_like(mags), atol=1e-4)

    def test_chirp_and_linspace(self):
        x = sigpro.chirp(1024)
        self.assertEqual(len(x), 1024)
        self.assertFalse(np.all(x == 0.0))

        lin = sigpro.linspace(0.0, 10.0, 11)
        np.testing.assert_allclose(lin, np.linspace(0.0, 10.0, 11, dtype=np.float32), atol=1e-6)

    def test_windows(self):
        for name in ("rect", "bartlet", "hanning", "hamming", "blackman", "nuttall"):
            w = sigpro.window(64, name)
            self.assertEqual(len(w), 64)
            self.assertTrue(np.all(np.isfinite(w)))
            # Center sample should be near 1.0 for all standard windows
            self.assertAlmostEqual(float(w[32]), 1.0, places=4)
        np.testing.assert_allclose(sigpro.window(16, sigpro.WT_RECT), np.ones(16, dtype=np.float32))
        with self.assertRaises(ValueError):
            sigpro.window(16, "unknown")

    def test_fft_matches_numpy(self):
        rng = np.random.default_rng(0)
        N = 64
        z = (rng.standard_normal(N) + 1j * rng.standard_normal(N)).astype(np.complex64)

        # Complex array API (sp_fft uses +j*2*pi*k*n/N convention -> N * np.fft.ifft)
        Y = sigpro.fft(z)
        np.testing.assert_allclose(Y, (N * np.fft.ifft(z)).astype(np.complex64), rtol=1e-4, atol=1e-4)

        z_rec = sigpro.fft(Y, inverse=True)
        np.testing.assert_allclose(z_rec, z, rtol=1e-4, atol=1e-4)

        # Backward-compatible interleaved float32 API
        interleaved = z.view(np.float32)
        Y_f32 = sigpro.fft(interleaved)
        np.testing.assert_allclose(Y_f32.view(np.complex64), Y, rtol=1e-5, atol=1e-5)

        # Non-power-of-2 DFT fallback (regression test for cdft in fft.c)
        for n_dft in (12, 15):
            zn = (rng.standard_normal(n_dft) + 1j * rng.standard_normal(n_dft)).astype(np.complex64)
            Yn = sigpro.fft(zn)
            np.testing.assert_allclose(Yn, (n_dft * np.fft.ifft(zn)).astype(np.complex64), rtol=1e-4, atol=1e-4)
            zn_rec = sigpro.fft(Yn, inverse=True)
            np.testing.assert_allclose(zn_rec, zn, rtol=1e-4, atol=1e-4)

    def test_rcfft_crfft_matches_numpy(self):
        rng = np.random.default_rng(1)
        N = 128
        x = rng.standard_normal(N).astype(np.float32)

        X = sigpro.rcfft(x)
        self.assertEqual(len(X), N // 2 + 1)
        np.testing.assert_allclose(X, np.fft.rfft(x).astype(np.complex64), rtol=1e-4, atol=1e-4)

        x_rec = sigpro.crfft(X, N)
        np.testing.assert_allclose(x_rec, x, rtol=1e-4, atol=1e-4)

    def test_butter_bessel_cheby_responses(self):
        fs = 1000.0
        f = np.array([0.0, 100.0, 250.0, 450.0], dtype=np.float32)

        # Butterworth lowpass: unity at DC, -3 dB at cutoff (wn=0.2 -> 100 Hz), strong attenuation at 450 Hz
        b, a = sigpro.butter(4, 0.2, "lowpass")
        H = sigpro.freqz(b, a, f, fs)
        db = sigpro.cdb(H)
        self.assertAlmostEqual(float(db[0]), 0.0, delta=0.05)
        self.assertAlmostEqual(float(db[1]), -3.01, delta=0.1)
        self.assertLess(float(db[3]), -40.0)

        # Butterworth highpass: attenuated at DC, unity near Nyquist
        b_hp, a_hp = sigpro.butter(4, 0.5, "highpass")
        db_hp = sigpro.cdb(sigpro.freqz(b_hp, a_hp, np.array([1.0, 250.0, 490.0], dtype=np.float32), fs))
        self.assertLess(float(db_hp[0]), -40.0)
        self.assertAlmostEqual(float(db_hp[1]), -3.01, delta=0.1)
        self.assertAlmostEqual(float(db_hp[2]), 0.0, delta=0.05)

        # Odd-order bandpass & bandstop (regression test for anafilt.c odd-order gain bug)
        for n_order in (3, 4):
            b_bp, a_bp = sigpro.butter(n_order, [0.2, 0.5], "bandpass")
            self.assertEqual(len(b_bp), 2 * n_order + 1)
            self.assertEqual(len(a_bp), 2 * n_order + 1)
            center_f = np.sqrt(0.2 * 0.5) * (fs / 2.0)
            db_bp = sigpro.cdb(sigpro.freqz(b_bp, a_bp, np.array([0.0, center_f, 499.0], dtype=np.float32), fs))
            self.assertLess(float(db_bp[0]), -40.0)
            self.assertAlmostEqual(float(db_bp[1]), 0.0, delta=0.2)
            self.assertLess(float(db_bp[2]), -40.0)

            b_bs, a_bs = sigpro.butter(n_order, [0.2, 0.5], "bandstop")
            self.assertEqual(len(b_bs), 2 * n_order + 1)
            self.assertEqual(len(a_bs), 2 * n_order + 1)
            self.assertAlmostEqual(float(np.sum(b_bs) / np.sum(a_bs)), 1.0, places=4)

        # Bessel lowpass
        b_bes, a_bes = sigpro.bessel(4, 0.25, "lowpass")
        db_bes = sigpro.cdb(sigpro.freqz(b_bes, a_bes, np.array([0.0, 450.0], dtype=np.float32), fs))
        self.assertAlmostEqual(float(db_bes[0]), 0.0, delta=0.05)
        self.assertLess(float(db_bes[1]), -20.0)

        # Chebyshev Type I lowpass (both odd and even orders, 1 dB passband ripple)
        passband_f = np.linspace(0.0, 125.0, 251, dtype=np.float32)
        for n_order, expected_dc_db in ((3, 0.0), (4, -1.0)):
            b_ch, a_ch = sigpro.cheby(n_order, 0.25, "lowpass", ripple=1.0)
            db_pb = sigpro.cdb(sigpro.freqz(b_ch, a_ch, passband_f, fs))
            self.assertAlmostEqual(float(db_pb[0]), expected_dc_db, delta=0.05)
            self.assertAlmostEqual(float(np.max(db_pb)), 0.0, delta=0.05)
            self.assertAlmostEqual(float(np.min(db_pb)), -1.0, delta=0.05)
            self.assertAlmostEqual(float(db_pb[-1]), -1.0, delta=0.05)
            db_sb = sigpro.cdb(sigpro.freqz(b_ch, a_ch, np.array([450.0], dtype=np.float32), fs))
            self.assertLess(float(db_sb[0]), -40.0)

    def test_filter_and_streaming_filterz(self):
        b, a = sigpro.butter(4, 0.25, "lowpass")
        sigpro.randseed(99)
        x = sigpro.rand(256)

        # Full filtering
        y_full = sigpro.filter(b, a, x)

        # Streaming chunked filtering must match full filtering exactly
        y1, z = sigpro.filterz(b, a, x[:100])
        y2, _ = sigpro.filterz(b, a, x[100:], z)
        np.testing.assert_allclose(np.concatenate([y1, y2]), y_full, rtol=1e-5, atol=1e-5)

        # Length-1 scalar gain filter (regression test for nz==0 in filter.c)
        y_gain = sigpro.filter([2.5], [1.0], x)
        np.testing.assert_allclose(y_gain, 2.5 * x, rtol=1e-5, atol=1e-5)

    def test_fftfilt_matches_fir_filter(self):
        b = sigpro.window(31, "hamming")
        b = b / np.sum(b)
        sigpro.randseed(123)
        x = sigpro.rand(256)

        y_direct = sigpro.filter(b, [1.0], x)
        y_fft = sigpro.fftfilt(b, x, wrap=False)
        np.testing.assert_allclose(y_fft, y_direct, rtol=1e-4, atol=1e-4)

    def test_firdb_and_freqshape(self):
        fs = 1000.0
        fr = [0.0, 200.0, 250.0, 500.0]
        at = [0.0, 0.0, 40.0, 40.0]  # 0 dB passband, 40 dB stopband attenuation
        b = sigpro.firdb(64, fs, fr, at)
        H = sigpro.freqz(b, [1.0], np.array([50.0, 400.0], dtype=np.float32), fs)
        db = sigpro.cdb(H)
        self.assertAlmostEqual(float(db[0]), 0.0, delta=0.5)
        self.assertLess(float(db[1]), -30.0)

        # Direct frequency-domain shaping
        n = 256
        bins = sigpro.linspace(0.0, fs / 2.0, n // 2 + 1)
        t = np.arange(n, dtype=np.float32) / fs
        sig = np.sin(2 * np.pi * 62.5 * t) + np.sin(2 * np.pi * 375.0 * t)
        shaped = sigpro.freqshape(bins, sig, fr, at)
        spec_in = sigpro.cdb(sigpro.rcfft(sig))
        spec_out = sigpro.cdb(sigpro.rcfft(shaped))
        # Bin 16 = 62.5 Hz (0 dB attenuation), Bin 96 = 375 Hz (-40 dB attenuation)
        self.assertAlmostEqual(float(spec_out[16] - spec_in[16]), 0.0, delta=0.2)
        self.assertAlmostEqual(float(spec_out[96] - spec_in[96]), -40.0, delta=0.5)

    def test_spectral_helpers_and_transfer(self):
        z = np.array([1.0 + 0.0j, 0.0 + 1.0j, -1.0 + 0.0j, 0.0 - 1.0j], dtype=np.complex64)
        np.testing.assert_allclose(sigpro.cmagsq(z), np.ones(4, dtype=np.float32), atol=1e-6)
        np.testing.assert_allclose(sigpro.cdb(z), np.zeros(4, dtype=np.float32), atol=1e-5)
        ph = sigpro.cph(z)
        np.testing.assert_allclose(ph, np.array([0.0, 0.25, 0.5, -0.25], dtype=np.float32), atol=1e-5)
        unwrapped = sigpro.unwrap(ph)
        np.testing.assert_allclose(unwrapped, np.array([0.0, 0.25, 0.5, 0.75], dtype=np.float32), atol=1e-5)

        # Transfer function of a 2x scaled signal should equal 2 + 0j across all bins
        x = sigpro.randflat(64)
        H = sigpro.transfer(x, 2.0 * x)
        np.testing.assert_allclose(H, np.full(33, 2.0 + 0.0j, dtype=np.complex64), atol=1e-4)

    def test_sample_rate_convert(self):
        # Upsample a 10 Hz sine wave by 2x (from 256 samples to 512 samples, periodic wrap)
        n1, n2 = 256, 512
        t1 = np.arange(n1, dtype=np.float32) / n1
        x1 = np.sin(2 * np.pi * 10.0 * t1)
        x2 = sigpro.convert(x1, n2, ratio=2.0, wrap=True)
        t2 = np.arange(n2, dtype=np.float32) / n2
        expected = np.sin(2 * np.pi * 10.0 * t2)
        np.testing.assert_allclose(x2, expected, atol=1e-3)

        # Non-wrapped output longer than n1 * ratio must zero-pad safely (regression test for convert.c)
        x_long = sigpro.convert(x1, n_out=600, ratio=2.0, wrap=False)
        self.assertEqual(len(x_long), 600)
        self.assertTrue(np.all(np.isfinite(x_long)))
        np.testing.assert_allclose(x_long[560:], np.zeros(40, dtype=np.float32), atol=1e-6)

    def test_wav_read_write_roundtrip(self):
        # Read bundled test WAV file
        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        grab_wav = os.path.join(repo_root, "test", "grab.wav")
        nf, nc, fs = sigpro.wav_info(grab_wav)
        self.assertGreater(nf, 0)
        self.assertGreater(nc, 0)
        self.assertGreater(fs, 0.0)
        samples, fs_read = sigpro.wav_read(grab_wav)
        self.assertEqual(fs, fs_read)
        self.assertEqual(samples.shape[0], nf)

        # Round-trip 16-bit, 24-bit (signed negative + positive), and 32-bit mono & stereo WAV
        t = np.arange(256, dtype=np.float32) / 16000.0
        stereo = np.column_stack([
            0.75 * np.sin(2 * np.pi * 440.0 * t),
            -0.5 * np.cos(2 * np.pi * 880.0 * t),
        ]).astype(np.float32)

        with tempfile.TemporaryDirectory() as tmpdir:
            for nbits, tol in ((16, 2e-4), (24, 1e-6), (32, 1e-6)):
                wav_path = os.path.join(tmpdir, f"test_{nbits}.wav")
                sigpro.wav_write(wav_path, stereo, 16000.0, nbits=nbits)
                nf_out, nc_out, fs_out = sigpro.wav_info(wav_path)
                self.assertEqual((nf_out, nc_out, fs_out), (256, 2, 16000.0))
                rec, fs_rec = sigpro.wav_read(wav_path)
                self.assertEqual(fs_rec, 16000.0)
                self.assertEqual(rec.shape, stereo.shape)
                np.testing.assert_allclose(rec, stereo, atol=tol)

            # Overwrite longer WAV with shorter WAV (regression test for O_TRUNC)
            trunc_path = os.path.join(tmpdir, "trunc.wav")
            sigpro.wav_write(trunc_path, stereo, 16000.0, nbits=16)
            size_long = os.path.getsize(trunc_path)
            sigpro.wav_write(trunc_path, stereo[:32, 0], 16000.0, nbits=16)
            size_short = os.path.getsize(trunc_path)
            self.assertLess(size_short, size_long)
            rec_short, _ = sigpro.wav_read(trunc_path)
            self.assertEqual(rec_short.shape, (32,))

            # uint16 input array write (regression test for uint16_t* u2 fix)
            u2_path = os.path.join(tmpdir, "u2.wav")
            u2_data = np.array([0, 32768, 65535, 16384], dtype=np.uint16)
            sigpro.wav_write(u2_path, u2_data, 8000.0, nbits=16)
            rec_u2, _ = sigpro.wav_read(u2_path)
            self.assertEqual(rec_u2.shape, (4,))
            self.assertAlmostEqual(float(rec_u2[1]), 0.0, delta=1e-4)
            self.assertAlmostEqual(float(rec_u2[2]), 1.0, delta=1e-4)
            self.assertLess(float(rec_u2[0]), -0.99)

            with self.assertRaises(OSError):
                sigpro.wav_read(os.path.join(tmpdir, "nonexistent.wav"))

    def test_interp_matches_numpy(self):
        # n2 > n1 (upsampling a small table — previously read out of bounds!)
        x_tab = np.array([0.0, 1.0, 3.0, 10.0], dtype=np.float32)
        y_tab = np.array([0.0, 2.0, 6.0, 20.0], dtype=np.float32)
        x_dense = np.linspace(0.0, 10.0, 41, dtype=np.float32)
        np.testing.assert_allclose(sigpro.interp(x_tab, y_tab, x_dense), np.interp(x_dense, x_tab, y_tab), atol=1e-5)

        # n2 < n1 (evaluating fewer points than table size)
        x_big = np.linspace(0.0, 10.0, 51, dtype=np.float32)
        y_big = np.sin(x_big).astype(np.float32)
        x_few = np.array([0.0, 2.5, 7.3, 10.0], dtype=np.float32)
        np.testing.assert_allclose(sigpro.interp(x_big, y_big, x_few), np.interp(x_few, x_big, y_big), atol=1e-5)

        # Unsorted query points
        x_unsorted = np.array([9.5, 0.5, 5.0, 2.25], dtype=np.float32)
        np.testing.assert_allclose(sigpro.interp(x_big, y_big, x_unsorted), np.interp(x_unsorted, x_big, y_big), atol=1e-5)

        # Out-of-range query raises ValueError
        with self.assertRaises(ValueError):
            sigpro.interp(x_tab, y_tab, [-1.0, 5.0])

    def test_validation(self):
        with self.assertRaises(ValueError):
            sigpro.butter(4, 0.25, "invalid")
        with self.assertRaises(ValueError):
            sigpro.butter(4, 0.25, "bandpass")
        with self.assertRaises(ValueError):
            sigpro.butter(4, [0.5, 0.2], "bandpass")
        with self.assertRaises(ValueError):
            sigpro.butter(0, 0.25, "lowpass")
        with self.assertRaises(ValueError):
            sigpro.bessel(17, 0.25, "lowpass")
        with self.assertRaises(ValueError):
            sigpro.cheby(4, 0.25, "lowpass", ripple=0.0)


if __name__ == "__main__":
    unittest.main()
