"""旁瓣抑制模块 · V0.1（经典 SVA + 同尺度固定窗对照）。

模块定位（对应规划方案 §四 阶段三、§五 第 3 周）：
    * 传统基线：经典 SVA（空变加权 / Spatially Variant Apodization）
    * 同尺度对照：Hamming / Hann / Blackman 固定加窗
    * 后续接口：与 SVNN（third_party/SVNN）在同一复数图像、同一指标口径下对照

纯 NumPy/SciPy 实现，不依赖 PyTorch；复数图像按
    rows = 距离向 (range), cols = 方位向 (azimuth)
组织，与 src/imaging/week3_imaging.m 的 profile_through_peak 一致。
"""

__version__ = "0.1.0"

from .sva import sva_1d, sva_2d, sva_oversampled, oversample_image
from .windows import WINDOW_NAMES, window_1d, apply_spectral_window, spectral_window_2d
from .metrics import (profile_metrics, analyze_image, image_profiles,
                      sinc_interp, db20)
from .simulate import (make_spectrum, image_from_spectrum, freq_axis,
                       load_complex_mat, save_complex_mat, scenarios)

__all__ = [
    "__version__",
    "sva_1d", "sva_2d", "sva_oversampled", "oversample_image",
    "WINDOW_NAMES", "window_1d", "apply_spectral_window", "spectral_window_2d",
    "profile_metrics", "analyze_image", "image_profiles", "sinc_interp", "db20",
    "make_spectrum", "image_from_spectrum", "freq_axis",
    "load_complex_mat", "save_complex_mat", "scenarios",
]
