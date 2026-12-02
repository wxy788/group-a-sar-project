"""src/sidelobe V0.1 独立测试（不依赖 run_v01.py 的产物）。

运行：
    <venv>/Scripts/python.exe -m unittest discover -s tests -v
或：
    <venv>/Scripts/python.exe tests/test_sidelobe_v01.py
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sidelobe import (  # noqa: E402
    __version__, sva_1d, sva_2d, sva_oversampled, oversample_image,
    window_1d, apply_spectral_window, make_spectrum, image_from_spectrum,
    profile_metrics, analyze_image,
)

N, Q = 256, 4
SUPPORT = (N // Q, N // Q)
TARGET = [{"r": N / 2, "a": N / 2, "amp": 1.0, "phase": 0.0}]


def rect_image():
    return image_from_spectrum(make_spectrum((N, N), SUPPORT, TARGET))


class TestClassicSVA(unittest.TestCase):
    def setUp(self):
        self.img = rect_image()
        self.center = N // 2

    def test_00_version(self):
        self.assertEqual(__version__, "0.1.0")

    def test_01_rect_theory(self):
        """未加窗 sinc 的理论 PSLR / -3dB 宽度，验证指标口径自洽。"""
        m = profile_metrics(self.img[:, self.center])
        self.assertAlmostEqual(m["pslr_db"], -13.26, delta=0.4)
        self.assertAlmostEqual(m["islr_db"], -9.68, delta=0.6)
        self.assertAlmostEqual(m["width_3db_px"], 0.886 * Q, delta=0.25)
        self.assertTrue(m["valid"])

    def test_02_sva_suppresses_without_broadening(self):
        m0 = profile_metrics(self.img[:, self.center])
        y = sva_2d(self.img, Q)
        m1 = profile_metrics(y[:, self.center])
        # N=256 小图下 -3dB 交点受 1/16 px 插值量化影响，容差与 run_v01 验收一致 (5%)
        self.assertLessEqual(abs(m1["width_3db_px"] / m0["width_3db_px"] - 1), 0.05)
        self.assertGreaterEqual(m0["pslr_db"] - m1["pslr_db"], 15.0)
        self.assertGreaterEqual(m1["peak_amp"] / m0["peak_amp"], 0.98)
        self.assertLess(m1["islr_db"], m0["islr_db"] - 15.0)

    def test_03_alpha_is_spatially_variant(self):
        _, alphas = sva_2d(self.img, Q, return_alpha=True)
        for a in alphas:
            self.assertGreaterEqual(float(a.min()), 0.0)
            self.assertLessEqual(float(a.max()), 0.5 + 1e-12)
            self.assertLess(float(a[self.center, self.center]), 0.05)   # 主瓣：退化到矩形窗
        # 方位向第一旁瓣区应接近 Hann (alpha=0.5)
        sidelobe = alphas[1][self.center, self.center + 2 * Q]
        self.assertGreater(float(sidelobe), 0.35)

    def test_03b_null_guard_is_optional(self):
        """关掉分母守卫后，主瓣峰值点 alpha 会被截到 wmax（官方实现的行为）。"""
        _, alphas = sva_2d(self.img, Q, return_alpha=True, null_guard=0.0)
        self.assertAlmostEqual(float(alphas[1][self.center, self.center]), 0.5, delta=1e-6)
        _, guarded = sva_2d(self.img, Q, return_alpha=True, null_guard=0.05)
        self.assertAlmostEqual(float(guarded[1][self.center, self.center]), 0.0, delta=1e-9)

    def test_04_wmax_zero_is_identity(self):
        y = sva_2d(self.img, Q, wmax=0.0)
        self.assertLess(float(np.abs(y - self.img).max()), 1e-12)
        z = sva_oversampled(self.img[::Q, ::Q], 4, wmax=0.0)
        self.assertLess(float(np.abs(z - self.img[::Q, ::Q]).max()), 1e-10)

    def test_05_tap_step_must_match_oversampling(self):
        """L=Q 时抑制最好；L 不匹配会明显退化（SVA 的过采样前提）。"""
        good = profile_metrics(sva_2d(self.img, Q)[:, self.center])["pslr_db"]
        bad = profile_metrics(sva_2d(self.img, 1)[:, self.center])["pslr_db"]
        self.assertLess(good, bad - 5.0)

    def test_06_1d_and_2d_consistent(self):
        row = sva_1d(self.img[:, self.center], Q)
        col = sva_2d(self.img, (Q, 1))[:, self.center]
        self.assertLess(float(np.abs(row - col).max()), 1e-12)

    def test_07_complex_vs_svnn_split(self):
        a = profile_metrics(sva_2d(self.img, Q, mode="complex")[:, self.center])
        b = profile_metrics(sva_2d(self.img, Q, mode="split",
                                   null_guard=0)[:, self.center])
        self.assertLess(abs(a["pslr_db"] - b["pslr_db"]), 3.0)
        self.assertLess(abs(a["width_3db_px"] - b["width_3db_px"]) / a["width_3db_px"], 0.05)

    def test_08_oversampled_entry_keeps_effect(self):
        full = image_from_spectrum(make_spectrum((64, 64), (64, 64),
                                                [{"r": 32, "a": 32, "amp": 1.0}]))
        out = sva_oversampled(full, 4, decimate=False)
        m = profile_metrics(out[:, 128])
        self.assertLess(m["pslr_db"], -25.0)
        self.assertAlmostEqual(m["peak_amp"], 1.0, delta=0.05)


class TestFixedWindows(unittest.TestCase):
    def setUp(self):
        self.S = make_spectrum((N, N), SUPPORT, TARGET)
        self.ref = profile_metrics(rect_image()[:, N // 2])

    def test_01_theoretical_pslr_and_broadening(self):
        expect = {"hamming": (-42.7, 1.45), "hann": (-31.5, 1.62),
                  "blackman": (-58.1, 1.83)}
        for name, (pslr, ratio) in expect.items():
            img = image_from_spectrum(apply_spectral_window(self.S, SUPPORT, name))
            m = profile_metrics(img[:, N // 2])
            self.assertAlmostEqual(m["pslr_db"], pslr, delta=1.0, msg=name)
            self.assertAlmostEqual(m["width_3db_px"] / self.ref["width_3db_px"],
                                   ratio, delta=0.08, msg=name)

    def test_02_hann_is_sva_upper_bound(self):
        u = np.linspace(-0.5, 0.5, 101)
        self.assertTrue(np.allclose(window_1d("hann", u),
                                    0.5 * window_1d("sva_hann", u)))

    def test_03_strength_zero_is_rect(self):
        for name in ("hamming", "hann", "blackman"):
            img = image_from_spectrum(apply_spectral_window(self.S, SUPPORT, name,
                                                            strength=0.0))
            m = profile_metrics(img[:, N // 2])
            self.assertAlmostEqual(m["pslr_db"], self.ref["pslr_db"], delta=0.05)
            self.assertAlmostEqual(m["width_3db_px"], self.ref["width_3db_px"], delta=0.05)

    def test_04_bandwidth_compensation_narrows_mainlobe(self):
        """额外带宽 beta 能把固定窗主瓣拉回原生尺度（同尺度对照的机制）。"""
        img1 = image_from_spectrum(apply_spectral_window(self.S, SUPPORT, "hann"))
        S2 = make_spectrum((N, N), SUPPORT, TARGET, bandwidth_scale=1.6)
        img2 = image_from_spectrum(apply_spectral_window(S2, SUPPORT, "hann",
                                                         bandwidth_scale=1.6))
        w1 = profile_metrics(img1[:, N // 2])["width_3db_px"]
        w2 = profile_metrics(img2[:, N // 2])["width_3db_px"]
        self.assertLess(w2, w1 * 0.75)

    def test_05_2d_metrics_symmetric(self):
        a = analyze_image(image_from_spectrum(apply_spectral_window(self.S, SUPPORT, "hann")))
        self.assertAlmostEqual(a["range"]["pslr_db"], a["azimuth"]["pslr_db"], delta=0.1)
        self.assertAlmostEqual(a["range"]["width_3db_px"],
                               a["azimuth"]["width_3db_px"], delta=0.1)


class TestEdgeCases(unittest.TestCase):
    def test_01_all_zero(self):
        z = np.zeros((64, 64), dtype=complex)
        y = sva_2d(z, 2)
        self.assertTrue(np.all(y == 0))
        self.assertTrue(np.all(np.isfinite(y)))

    def test_02_very_weak_signal(self):
        img = image_from_spectrum(make_spectrum((64, 64), (16, 16),
                                               [{"r": 32, "a": 32, "amp": 1e-9}]))
        y = sva_2d(img, 4)
        self.assertTrue(np.all(np.isfinite(y)))
        self.assertLess(float(np.abs(y).max()), 1e-7)

    def test_03_near_boundary(self):
        img = image_from_spectrum(make_spectrum((64, 64), (16, 16),
                                               [{"r": 3, "a": 3, "amp": 1.0}]))
        y = sva_2d(img, 4)
        self.assertTrue(np.all(np.isfinite(y)))
        self.assertGreater(float(np.abs(y).max()), 0.5)

    def test_04_invalid_profile_marked(self):
        m = profile_metrics(np.zeros(64))
        self.assertFalse(m["valid"])
        self.assertTrue(np.isnan(m["pslr_db"]))

    def test_05_interpolation_preserves_amplitude(self):
        img = rect_image()
        up = oversample_image(img, 2)
        self.assertAlmostEqual(float(np.abs(up).max()), float(np.abs(img).max()), delta=1e-3)


class TestRealDataContract(unittest.TestCase):
    def test_01_slc_roi_is_complex(self):
        p = ROOT / "data" / "processed" / "slc" / "slc_VV_2048x2048.npy"
        if not p.exists():
            self.skipTest("真实 SM SLC 数据未就位（data 目录被 .gitignore 排除）")
        a = np.load(p, mmap_mode="r")
        self.assertTrue(np.iscomplexobj(a))
        self.assertEqual(a.ndim, 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
