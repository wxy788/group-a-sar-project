"""经典 SVA（Spatially Variant Apodization，空变加权）—— Stankwitz et al., IEEE TAES 1995 [4]。

原理
----
把「升余弦基座」窗族写成频率域形式（u = f / B ∈ [-0.5, 0.5]）：

    w(u; alpha) = 1 + 2*alpha*cos(2*pi*u),      alpha ∈ [0, 0.5]

    * alpha = 0    -> 矩形窗（不加窗）：主瓣最窄，PSLR ≈ -13.26 dB
    * alpha = 0.5  -> Hann 窗（差一个常数增益 2）：PSLR ≈ -31.5 dB，主瓣展宽 1.63 倍

固定窗对全图用同一个 alpha；SVA 则**逐像素**在两者之间自适应选择，
这正是「SVA 区别于固定窗的核心优势」：
在图像域，该窗族等价于三点 FIR：

    y(n) = g(n) + alpha(n) * [ g(n-L) + g(n+L) ]

其中 L = 过采样倍数（频谱支撑占满 FFT 带宽时的 1/带宽归一化采样间隔，
与 third_party/SVNN/tools.py 中 ``L = int(1/ws)`` 一致）。
令 A = g(n)、B = g(n-L)+g(n+L)，对复数信号最小化 |A + alpha*B|^2 得

    alpha* = -Re{ A * conj(B) } / |B|^2 ,     alpha = clip(alpha*, 0, wmax)

主瓣区的三点之和 B 与 A 同相（或 B≈0），alpha 被截到 0 -> 输出保持原样、
不展宽主瓣；旁瓣区 A 与 B 反相，alpha>0 -> 三点相消、压低旁瓣。

分母守卫：当 |B| 相对 |A| 极小（抽头恰落在 sinc 第一零点，例如主瓣峰值点）
时，alpha* 会数值爆掉并被截到 wmax，虽然 y≈g 无实质影响，但 alpha 图会失真。
``null_guard`` 在这种点直接令 alpha=0；它是相对门限，不改动旁瓣区的解。
置 0 可关闭（此时 ``mode="split"`` 与 SVNN 官方实现逐行等价）。

两种实现模式
------------
``mode="complex"``：上式复数最小二乘解（本模块默认，适合复数 SAR 图像）。
``mode="split"``  ：实部/虚部分别用实数解 ``-A/B``，与 SVNN 官方
                    ``tools.py::SVA1D/SVA2D`` 的基线逐行对齐，便于跨实现核对。

注意：SVA 要求输入为**过采样复数图像**。若图像未过采样，请先用
``sva_oversampled`` 做频谱补零插值（不增加信息，只增加采样点）。
"""

from __future__ import annotations

import numpy as np

_EPS = 1e-30
_WMAX_HANN = 0.5  # alpha=0.5 对应 Hann 窗，是经典 SVA 的上界


def _alpha_complex(A: np.ndarray, B: np.ndarray, eps: float) -> np.ndarray:
    """复数最小二乘：min_alpha |A + alpha B|^2 的实数解。"""
    denom = np.abs(B) ** 2
    return -np.real(A * np.conj(B)) / np.maximum(denom, eps)


def _alpha_split_real(a: np.ndarray, b: np.ndarray, eps: float, wmax: float) -> np.ndarray:
    """SVNN tools.py 的实数解 -a/b；b=0 时按官方分支退到 wmax。"""
    out = np.full(a.shape, wmax, dtype=float)
    nz = np.abs(b) > eps
    out[nz] = -a[nz] / b[nz]
    return out


def _null_guard(alpha: np.ndarray, A: np.ndarray, B: np.ndarray,
                null_guard: float) -> np.ndarray:
    """|B| << |A| 的病态点直接取 alpha=0（旁瓣区不受影响）。"""
    if null_guard > 0:
        return np.where(np.abs(B) < null_guard * np.abs(A), 0.0, alpha)
    return alpha


def sva_1d(
    g: np.ndarray,
    tap_step: int = 1,
    wmax: float = _WMAX_HANN,
    mode: str = "complex",
    boundary: str = "edge",
    return_alpha: bool = False,
    null_guard: float = 0.05,
):
    """对一维复数剖面做经典 SVA。

    Parameters
    ----------
    g : (N,) complex
        过采样复数剖面。
    tap_step : int
        三点滤波器的抽头间隔 L（= 过采样倍数 Q）。
    wmax : float
        alpha 上界，经典值 0.5（Hann）。设为 0 即恒等变换，用于自检。
    mode : {"complex", "split"}
        复数最小二乘解 / SVNN 官方实虚分离解。
    boundary : str
        np.pad 的边界模式，默认 'edge'（不产生虚假的零值突变）。
    null_guard : float
        分母守卫相对门限，默认 0.05；置 0 关闭（用于复现 SVNN 官方实现）。
    return_alpha : bool
        是否一并返回逐点 alpha 图。

    Returns
    -------
    y : (N,) complex
    alpha : (N,) float, optional
    """
    g = np.asarray(g)
    if g.ndim != 1:
        raise ValueError("sva_1d 需要一维输入")
    if mode not in ("complex", "split"):
        raise ValueError("mode 必须是 'complex' 或 'split'")
    L = int(tap_step)
    if L < 1:
        raise ValueError("tap_step 必须 >= 1")
    if not (0.0 <= wmax <= _WMAX_HANN):
        raise ValueError("wmax 必须在 [0, 0.5]")

    n = g.size
    gp = np.pad(g, (L, L), mode=boundary)
    B = gp[:n] + gp[2 * L: 2 * L + n]

    if mode == "complex":
        alpha = np.clip(_alpha_complex(g, B, _EPS), 0.0, wmax)
        alpha = _null_guard(alpha, g, B, null_guard)
        y = g + alpha * B
    else:
        ar = np.clip(_alpha_split_real(g.real, B.real, _EPS, wmax), 0.0, wmax)
        ai = np.clip(_alpha_split_real(g.imag, B.imag, _EPS, wmax), 0.0, wmax)
        ar = _null_guard(ar, g.real, B.real, null_guard)
        ai = _null_guard(ai, g.imag, B.imag, null_guard)
        y = (g.real + ar * B.real) + 1j * (g.imag + ai * B.imag)
        alpha = 0.5 * (ar + ai)

    return (y, alpha) if return_alpha else y


def _sva_axis(img: np.ndarray, axis: int, L: int, wmax: float,
              mode: str, boundary: str, want_alpha: bool, null_guard: float):
    """沿 axis 向量化地做 SVA（rows=axis0=距离向, cols=axis1=方位向）。"""
    g = img if axis == 0 else img.T
    n = g.shape[0]
    gp = np.pad(g, ((L, L), (0, 0)), mode=boundary)
    B = gp[:n] + gp[2 * L: 2 * L + n]

    if mode == "complex":
        alpha = np.clip(_alpha_complex(g, B, _EPS), 0.0, wmax)
        alpha = _null_guard(alpha, g, B, null_guard)
        y = g + alpha * B
    else:
        ar = np.clip(_alpha_split_real(g.real, B.real, _EPS, wmax), 0.0, wmax)
        ai = np.clip(_alpha_split_real(g.imag, B.imag, _EPS, wmax), 0.0, wmax)
        ar = _null_guard(ar, g.real, B.real, null_guard)
        ai = _null_guard(ai, g.imag, B.imag, null_guard)
        y = (g.real + ar * B.real) + 1j * (g.imag + ai * B.imag)
        alpha = 0.5 * (ar + ai)

    y = y if axis == 0 else y.T
    a = alpha if axis == 0 else alpha.T
    return (y, a) if want_alpha else (y, None)


def sva_2d(
    img: np.ndarray,
    tap_step: int | tuple[int, int] = 1,
    wmax: float = _WMAX_HANN,
    mode: str = "complex",
    boundary: str = "edge",
    return_alpha: bool = False,
    null_guard: float = 0.05,
):
    """二维经典 SVA：先距离向（axis 0）再方位向（axis 1），可分离实现。

    Parameters
    ----------
    img : (H, W) complex, rows=距离向 / cols=方位向
    tap_step : int 或 (L_range, L_azimuth)
        各方向抽头间隔；二维同过采样时传一个整数即可。
    return_alpha : bool
        为真时返回 ``(y, (alpha_range, alpha_azimuth))``，
        alpha 图可用于验证「主瓣 alpha≈0、旁瓣 alpha≈0.5」的空变特性。

    Returns
    -------
    y : (H, W) complex
    alphas : tuple of (H, W) float, optional
    """
    img = np.asarray(img)
    if img.ndim != 2:
        raise ValueError("sva_2d 需要二维复数图像")
    if isinstance(tap_step, (tuple, list, np.ndarray)):
        Lr, La = int(tap_step[0]), int(tap_step[1])
    else:
        Lr = La = int(tap_step)

    y, ar = _sva_axis(img, 0, Lr, wmax, mode, boundary, return_alpha, null_guard)
    y, aa = _sva_axis(y, 1, La, wmax, mode, boundary, return_alpha, null_guard)
    return (y, (ar, aa)) if return_alpha else y


def _fft_interpolate(img: np.ndarray, q: int) -> np.ndarray:
    """频谱补零做严格的带限插值，输出 (qH, qW)，峰值幅度保持不变。"""
    H, W = img.shape
    S = np.fft.fftshift(np.fft.fft2(img))
    big = np.zeros((H * q, W * q), dtype=complex)
    r0, c0 = (H * q - H) // 2, (W * q - W) // 2
    big[r0:r0 + H, c0:c0 + W] = S
    return np.fft.ifft2(np.fft.ifftshift(big)) * (q * q)


def _fft_decimate(img: np.ndarray, q: int) -> np.ndarray:
    """带抗混叠低通地降采样回 1/q，与 _fft_interpolate 互为逆（wmax=0 时恒等）。"""
    H, W = img.shape
    h, w = H // q, W // q
    S = np.fft.fftshift(np.fft.fft2(img))
    r0, c0 = (H - h) // 2, (W - w) // 2
    crop = S[r0:r0 + h, c0:c0 + w]
    # fft2(up) 的幅度是原谱的 q^2 倍（见 _fft_interpolate），故除以 q^2 复原
    return np.fft.ifft2(np.fft.ifftshift(crop)) / (q * q)


def oversample_image(img: np.ndarray, q: int) -> np.ndarray:
    """公开的带限插值入口：把复数图像插值 q 倍（不增加信息，只增加采样点）。"""
    return _fft_interpolate(np.asarray(img), q)


def sva_oversampled(
    img: np.ndarray,
    oversample: int = 4,
    wmax: float = _WMAX_HANN,
    mode: str = "complex",
    boundary: str = "edge",
    return_alpha: bool = False,
    decimate: bool = True,
    null_guard: float = 0.05,
):
    """对**未过采样**（或过采样不足）的复数图像做 SVA 的便捷入口。

    内部流程：频谱补零插值 q 倍 -> sva_2d(tap_step=q) -> 可选抗混叠降采样。
    插值只增加采样点、不增加信息，因此可用于真实 SM SLC 复数小块。
    ``wmax=0`` 且 ``decimate=True`` 时本函数为恒等变换（单元测试会检查）。

    注意：``decimate=False`` 时返回 q 倍尺寸的过采样结果。空变滤波会引入
    少量带外分量，降采样时的抗混叠低通会削弱抑制效果；对真实 SLC 做定性
    适配实验时建议保留过采样结果（decimate=False）。

    Parameters
    ----------
    img : (H, W) complex
    oversample : int
        插值倍数 q，同时作为三点滤波器的抽头间隔 L。
    """
    q = int(oversample)
    if q < 1:
        raise ValueError("oversample 必须 >= 1")
    up = oversample_image(np.asarray(img), q)
    if return_alpha:
        y_up, alphas = sva_2d(up, q, wmax, mode, boundary, return_alpha=True,
                              null_guard=null_guard)
    else:
        y_up = sva_2d(up, q, wmax, mode, boundary, null_guard=null_guard)
    if not decimate:
        return (y_up, alphas) if return_alpha else y_up
    y = _fft_decimate(y_up, q)
    return (y, alphas) if return_alpha else y
