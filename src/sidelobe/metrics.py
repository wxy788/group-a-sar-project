"""点目标剖面指标：PSLR / ISLR / -3 dB 主瓣宽度 / 峰值幅度。

口径与规划方案 §七.2、以及 src/imaging/week3_imaging.m 的 analyze_1d 完全一致：

    * 主瓣边界 = 峰值两侧第一个局部极小（第一零点）
    * PSLR = 10*log10(最大旁瓣功率 / 主瓣峰值功率)
    * ISLR = 10*log10(旁瓣积分功率 / 主瓣积分功率)
    * -3 dB 主瓣宽度 = 幅度降到 peak/sqrt(2) 的两点间距（线性插值）
    * 剖面先做 16 倍带限(sinc)插值再评估（规划方案「点目标剖面插值后评估」）
    * 无法识别有效主瓣时 valid=False，指标记 NaN（不静默给数）

rows = 距离向(range)，cols = 方位向(azimuth)。
"""

from __future__ import annotations

import numpy as np


def sinc_interp(profile: np.ndarray, factor: int = 16) -> np.ndarray:
    """频谱中部补零的严格带限插值，幅度尺度保持不变。"""
    p = np.asarray(profile)
    n = p.size
    if factor <= 1:
        return p.copy()
    P = np.fft.fft(p)
    Q = np.zeros(n * factor, dtype=complex)
    h = n // 2
    Q[:h] = P[:h]
    Q[-h:] = P[h:]
    return np.fft.ifft(Q) * factor


def db20(x: np.ndarray, ref: float | None = None, floor_db: float = -80.0) -> np.ndarray:
    """幅度转 20log10 dB，可选按 ref 归一化并截断显示下限。"""
    x = np.abs(np.asarray(x))
    if ref is None:
        ref = float(x.max()) if x.size else 1.0
    with np.errstate(divide="ignore"):
        d = 20 * np.log10(np.maximum(x, 1e-30) / max(ref, 1e-30))
    return np.maximum(d, floor_db)


def _first_nulls(a: np.ndarray, pk: int):
    """峰值两侧第一个局部极小；越界表示主瓣识别失败。"""
    n = a.size
    i = pk
    while i > 0 and a[i - 1] <= a[i]:
        i -= 1
    left = i
    i = pk
    while i < n - 1 and a[i + 1] <= a[i]:
        i += 1
    right = i
    ok = (left > 0) and (right < n - 1)
    return left, right, ok


def _crossing(a: np.ndarray, pk: int, half: float, direction: int) -> float:
    """在插值剖面上线性插值求 -3 dB 交点。"""
    n = a.size
    i = pk
    if direction < 0:
        while i > 0 and a[i] > half:
            i -= 1
        j = min(i + 1, n - 1)
    else:
        while i < n - 1 and a[i] > half:
            i += 1
        j = max(i - 1, 0)
    den = a[j] - a[i]
    if abs(den) < 1e-30:
        return float(i)
    return float(i) + (half - a[i]) / den


def profile_metrics(profile: np.ndarray, interp: int = 16) -> dict:
    """单条复数/幅度剖面的指标字典。"""
    a = np.abs(sinc_interp(profile, interp)) if interp > 1 else np.abs(np.asarray(profile))
    a = np.abs(a)
    out = dict(pslr_db=np.nan, islr_db=np.nan, width_3db_px=np.nan,
               peak_amp=np.nan, peak_px=np.nan, mainlobe_px=(np.nan, np.nan), valid=False)
    if a.size < 8 or not np.all(np.isfinite(a)):
        return out
    pk = int(np.argmax(a))
    peak = float(a[pk])
    if peak <= 0:
        return out

    left, right, ok = _first_nulls(a, pk)
    out["valid"] = ok
    out["peak_amp"] = peak
    out["peak_px"] = pk / interp
    out["mainlobe_px"] = (left / interp, right / interp)
    if not ok:
        return out

    main_pow = float(np.sum(a[left:right + 1] ** 2))
    side_pow = float(np.sum(a[:left] ** 2) + np.sum(a[right + 1:] ** 2))
    max_side = float(max(a[:left].max(initial=0.0), a[right + 1:].max(initial=0.0)))
    out["pslr_db"] = 10 * np.log10(max_side ** 2 / peak ** 2)
    out["islr_db"] = 10 * np.log10(side_pow / main_pow) if main_pow > 0 else np.nan

    half = peak / np.sqrt(2)
    l3 = _crossing(a, pk, half, -1) / interp
    r3 = _crossing(a, pk, half, +1) / interp
    out["width_3db_px"] = r3 - l3
    return out


def image_profiles(img: np.ndarray, center: tuple[int, int] | None = None):
    """取过峰值的距离向/方位向一维复数剖面。"""
    mag = np.abs(img)
    if center is None:
        r, c = np.unravel_index(int(np.argmax(mag)), mag.shape)
    else:
        r, c = int(center[0]), int(center[1])
    return mag.shape, (r, c), np.asarray(img[:, c]), np.asarray(img[r, :])


def analyze_image(img: np.ndarray, interp: int = 16,
                  center: tuple[int, int] | None = None) -> dict:
    """对二维复数图像返回 {'range': metrics, 'azimuth': metrics}。"""
    _, (r, c), pr, pa = image_profiles(img, center)
    return {"range": profile_metrics(pr, interp),
            "azimuth": profile_metrics(pa, interp),
            "center": (int(r), int(c))}
