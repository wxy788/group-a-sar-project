"""点目标复数图像仿真（频域合成）与项目已有数据的读取辅助。

合成方式与 src/imaging/week3_imaging.m 的 T3 一致思路：
在距离/方位频谱上放一个矩形支撑，每个散射点用线性相位斜坡定位，
再做 ifft2 得到带 sinc 旁瓣的复数图像。支撑只占 FFT 带宽的 1/Q，
即 Q 倍过采样 —— 这是经典 SVA 的必要条件。

坐标约定：rows = 距离向(range)，cols = 方位向(azimuth)。
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


def freq_axis(n: int) -> np.ndarray:
    """自然 FFT 顺序的频率索引 [-n/2 .. n/2-1]（可直接与 fft2/ifft2 相乘）。"""
    return np.fft.fftfreq(n) * n


def make_spectrum(
    shape: tuple[int, int],
    support: tuple[int, int],
    targets,
    bandwidth_scale: float = 1.0,
    normalize: bool = True,
    seed: int = 0,
    noise_std: float = 0.0,
) -> np.ndarray:
    """构造点目标复数频谱。

    Parameters
    ----------
    shape : (H, W) 输出图像尺寸
    support : (M_r, M_a) 原始频谱支撑宽度
    targets : 可迭代的 dict，字段 r / a / amp / phase（缺省 phase=0, amp=1）
    bandwidth_scale : beta，支撑放大倍数（用于等主瓣宽度的带宽补偿对照）
    normalize : 把 amp=1 的孤立点峰值归一到 1
    noise_std : 复高斯噪声标准差（相对峰值 1），施加在图像域
    """
    H, W = shape
    Mr, Ma = support
    Mre = min(Mr * bandwidth_scale, H)
    Mae = min(Ma * bandwidth_scale, W)

    kr = freq_axis(H)
    ka = freq_axis(W)
    mask = (np.abs(kr) <= Mre / 2)[:, None] * (np.abs(ka) <= Mae / 2)[None, :]

    S = np.zeros((H, W), dtype=complex)
    for t in targets:
        r0 = float(t.get("r", H / 2))
        a0 = float(t.get("a", W / 2))
        amp = float(t.get("amp", 1.0))
        phase = float(t.get("phase", 0.0))
        ramp = np.exp(-1j * 2 * np.pi * (kr[:, None] * r0 / H + ka[None, :] * a0 / W))
        S += amp * np.exp(1j * phase) * mask * ramp

    if normalize:
        S *= (H * W) / (Mre * Mae)
    if noise_std > 0:
        rng = np.random.default_rng(seed)
        n = (rng.standard_normal(S.shape) + 1j * rng.standard_normal(S.shape)) * (noise_std / np.sqrt(2))
        S += np.fft.fft2(n)
    return S


def image_from_spectrum(spectrum: np.ndarray) -> np.ndarray:
    return np.fft.ifft2(spectrum)


def build_image(shape, support, targets, **kw) -> np.ndarray:
    return image_from_spectrum(make_spectrum(shape, support, targets, **kw))


def scenarios(H: int, W: int, cell: int):
    """返回 V0.1 的三个场景：孤立点 / 强弱邻近目标 / 多点。

    ``cell`` = 一个分辨率单元对应的采样数（= 过采样倍数 Q）。
    """
    c = (H / 2, W / 2)
    strong = {"r": c[0], "a": c[1], "amp": 1.0, "phase": 0.0}
    return {
        "single": [strong],
        # 弱目标落在强目标第一旁瓣峰附近（约 1.5 个分辨单元处），幅度 -26 dB
        "strong_weak": [
            strong,
            {"r": c[0], "a": c[1] + 1.5 * cell, "amp": 0.05, "phase": 0.7},
        ],
        "multipoint": [
            strong,
            {"r": c[0] - 9 * cell, "a": c[1] - 7 * cell, "amp": 0.6, "phase": 1.1},
            {"r": c[0] - 4 * cell, "a": c[1] + 8 * cell, "amp": 0.3, "phase": -0.4},
            {"r": c[0] + 7 * cell, "a": c[1] - 6 * cell, "amp": 0.45, "phase": 2.0},
            {"r": c[0] + 10 * cell, "a": c[1] + 5 * cell, "amp": 0.2, "phase": -1.3},
            {"r": c[0] + 2 * cell, "a": c[1] + 11 * cell, "amp": 0.12, "phase": 0.3},
        ],
    }


def load_complex_mat(path: str | Path, key: str | None = None) -> np.ndarray:
    """读取项目里的复数 MAT（自动兼容 v7.3/HDF5 与 v7）。"""
    path = Path(path)
    try:
        import scipy.io as sio
        d = sio.loadmat(str(path))
        keys = [k for k in d if not k.startswith("__")]
        arr = d[key if key else keys[0]]
        return np.asarray(arr)
    except NotImplementedError:
        import h5py
        with h5py.File(str(path), "r") as h:
            keys = [k for k in h.keys() if not k.startswith("#")]
            name = key if key else keys[0]
            ds = h[name]
            if ds.dtype.names and "real" in ds.dtype.names:  # MATLAB v7.3 复数复合类型
                raw = ds[()]
                return raw["real"] + 1j * raw["imag"]
            return np.asarray(ds[()])


def save_complex_mat(path: str | Path, **arrays) -> None:
    """保存复数结果为 MAT（v5，MATLAB 可直接 load）。"""
    import scipy.io as sio
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    sio.savemat(str(path), arrays)
