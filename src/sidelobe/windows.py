"""固定窗（传统加窗）与频域变迹。

与 sva.py 使用**同一个窗族坐标系**：u = f / B ∈ [-0.5, 0.5]，
B 为当前频谱支撑宽度。因此固定窗与 SVA 的 alpha 上界（Hann）可以直接对上：

    Hann(u) = 0.5 * [1 + cos(2*pi*u)] = 0.5 * w_SVA(u; alpha=0.5)

固定窗 = 全图同一个 alpha（或余弦系数）；SVA = 逐像素变化的 alpha。

``strength`` (lambda) 参数用于「同尺度对照」：
    W_lambda(u) = (1-lambda) * 1 + lambda * W(u)
lambda=0 退化为矩形窗（主瓣最窄），lambda=1 为完整固定窗。
扫描 lambda 可得到 PSLR ~ 主瓣宽度的 Pareto 权衡曲线。
"""

from __future__ import annotations

import numpy as np

WINDOW_NAMES = ("rect", "hamming", "hann", "blackman", "sva_hann")

_LABELS = {
    "rect": "矩形窗（不加窗）",
    "hamming": "Hamming",
    "hann": "Hann",
    "blackman": "Blackman",
    "sva_hann": "SVA 上界窗 (alpha=0.5)",
}


def label(name: str) -> str:
    return _LABELS.get(name, name)


def window_1d(name: str, u: np.ndarray, strength: float = 1.0) -> np.ndarray:
    """一维固定窗，u 为归一化频率 k/M（支撑内约 [-0.5, 0.5]）。

    strength=0 -> 矩形窗；strength=1 -> 完整固定窗。
    """
    name = name.lower()
    u = np.asarray(u, dtype=float)
    c = np.cos(2 * np.pi * u)
    if name == "rect":
        w = np.ones_like(u)
    elif name == "hamming":
        w = 0.54 + 0.46 * c
    elif name == "hann":
        w = 0.5 + 0.5 * c
    elif name == "blackman":
        w = 0.42 + 0.5 * c + 0.08 * np.cos(4 * np.pi * u)
    elif name == "sva_hann":
        # SVA 窗族 alpha=0.5，仅差常数增益 2；用于核对 SVA 上界
        w = 1.0 + c
    else:
        raise ValueError(f"未知窗型: {name}（可选 {WINDOW_NAMES}）")
    if not 0.0 <= strength <= 1.0:
        raise ValueError("strength 必须在 [0, 1]")
    return (1.0 - strength) + strength * w


def spectral_window_2d(
    shape: tuple[int, int],
    support: tuple[int, int],
    name: str = "hamming",
    strength: float = 1.0,
    bandwidth_scale: float = 1.0,
) -> np.ndarray:
    """构造二维可分离频谱窗（自然 FFT 顺序，与 numpy.fft2 直接相乘）。

    Parameters
    ----------
    shape : (H, W) 图像/FFT 尺寸
    support : (M_r, M_a) 原始频谱支撑宽度（距离向/方位向）
    bandwidth_scale : float
        带宽补偿系数 beta：支撑扩大到 beta*M 时，窗的归一化坐标相应改变。
        beta=1 为原生带宽；beta>1 表示「额外给固定窗 beta 倍带宽」，
        这是把固定窗结果拉回同一主瓣宽度尺度的另一种等价代价。
    """
    H, W = shape
    Mr, Ma = support
    Mr_eff = min(Mr * bandwidth_scale, H)
    Ma_eff = min(Ma * bandwidth_scale, W)
    kr = np.fft.fftfreq(H) * H
    ka = np.fft.fftfreq(W) * W
    wr = window_1d(name, kr / Mr_eff, strength) * (np.abs(kr) <= Mr_eff / 2)
    wa = window_1d(name, ka / Ma_eff, strength) * (np.abs(ka) <= Ma_eff / 2)
    return wr[:, None] * wa[None, :]


def apply_spectral_window(
    spectrum: np.ndarray,
    support: tuple[int, int],
    name: str = "hamming",
    strength: float = 1.0,
    bandwidth_scale: float = 1.0,
    return_window: bool = False,
):
    """对复数频谱做二维固定加窗。

    spectrum : (H, W) complex，自然 FFT 顺序，非零区为 |k| <= M/2。
    """
    S = np.asarray(spectrum)
    win = spectral_window_2d(S.shape, support, name, strength, bandwidth_scale)
    out = S * win
    return (out, win) if return_window else out


def support_mask(shape: tuple[int, int], support: tuple[int, int],
                 bandwidth_scale: float = 1.0) -> np.ndarray:
    """返回指定支撑的二维矩形频谱掩膜（自然 FFT 顺序）。"""
    H, W = shape
    Mr, Ma = support
    kr = np.fft.fftfreq(H) * H
    ka = np.fft.fftfreq(W) * W
    mr = np.abs(kr) <= min(Mr * bandwidth_scale, H) / 2
    ma = np.abs(ka) <= min(Ma * bandwidth_scale, W) / 2
    return mr[:, None] * ma[None, :]
