#!/usr/bin/env python
"""旁瓣抑制模块 · V0.1 一键实验驱动。

    python src/sidelobe/run_v01.py                 # 完整复现
    python src/sidelobe/run_v01.py --quick        # 小尺寸冒烟测试
    python src/sidelobe/run_v01.py --skip-real    # 跳过真实 SM SLC 适配

产出（默认写到仓库 results/ 与 data/processed/sidelobe/）：
    results/figures/sidelobe_v01_overview.png          SVA 结果图（2D 同尺度）
    results/figures/sidelobe_v01_profiles.png          剖面与 alpha 图
    results/figures/sidelobe_v01_equal_width.png       PSLR~主瓣宽度 Pareto 同尺度对照
    results/figures/sidelobe_v01_scenarios.png         强弱双目标 / 多点
    results/figures/sidelobe_v01_real_slc.png          真实 SM SLC 适配
    results/metrics/sidelobe_v01_metrics.csv           传统方法对照表（原始数据）
    results/metrics/sidelobe_v01_equal_width.csv       等主瓣宽度校准表
    results/metrics/sidelobe_v01_comparison.md         人读版对照表 + 结论
    results/metrics/sidelobe_v01_report.json           参数 / 处理链 / 验收
    data/processed/sidelobe/v01_single.mat             复数结果（MATLAB 可 load）
    data/processed/sidelobe/v01_strong_weak.mat
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent))
from sidelobe import (  # noqa: E402
    __version__, sva_2d, sva_oversampled, oversample_image,
    apply_spectral_window, profile_metrics, analyze_image, sinc_interp, db20,
    make_spectrum, image_from_spectrum, freq_axis, save_complex_mat,
)
from sidelobe.simulate import scenarios, load_complex_mat  # noqa: E402
from sidelobe.windows import label  # noqa: E402

REPO = _HERE.parents[1]
FIG = REPO / "results" / "figures"
MET = REPO / "results" / "metrics"
PROC = REPO / "data" / "processed" / "sidelobe"

FIXED = ("hamming", "hann", "blackman")
METHODS = ("rect", "sva", "sva_split") + FIXED
ORDER = ("rect", "sva", "hamming", "hann", "blackman", "sva_split")
COLORS = {
    "rect": "#4c4c4c", "sva": "#d62728", "sva_split": "#ff9896",
    "hamming": "#1f77b4", "hann": "#2ca02c", "blackman": "#9467bd",
}
LABELS = {"rect": "矩形窗(原输入)", "sva": "SVA(经典)", "sva_split": "SVA(SVNN 实现)",
          "hamming": "Hamming", "hann": "Hann", "blackman": "Blackman"}


# ---------------------------------------------------------------------------- 绘图设置
def setup_mpl():
    plt.rcParams.update({
        "font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
        "axes.unicode_minus": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.edgecolor": "#888888",
        "axes.grid": True,
        "grid.color": "#e4e4e4",
        "grid.linewidth": 0.6,
        "font.size": 9,
        "axes.titlesize": 10,
    })


def savefig(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    p = FIG / name
    fig.savefig(p, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  [图] {p.relative_to(REPO)}")


def crop(img, center, half):
    r, c = (int(center[0]), int(center[1]))
    return img[max(0, r - half):r + half, max(0, c - half):c + half]


def db_image(img, ref=None, floor=-60.0):
    return db20(img, ref=ref, floor_db=floor)


def prof_plot(ax, prof, center, half, ref, color, name, interp=8, xlabel="距离 / 采样"):
    q = sinc_interp(prof, interp)
    x = np.arange(q.size) / interp - center
    y = db20(q, ref=ref, floor_db=-70)
    sel = np.abs(x) <= half
    ax.plot(x[sel], y[sel], lw=1.4, color=color, label=name)
    return x[sel], y[sel]


# ---------------------------------------------------------------------------- 实验主体
def build_methods(S0, shape, support, q):
    """在同一复数图像/同一带宽上生成各方法输出，并记录耗时。"""
    rect = image_from_spectrum(S0)
    out, tm = {"rect": rect}, {"rect": 0.0}
    t0 = time.perf_counter()
    out["sva"], alphas = sva_2d(rect, q, return_alpha=True)
    tm["sva"] = (time.perf_counter() - t0) * 1e3
    t0 = time.perf_counter()
    out["sva_split"] = sva_2d(rect, q, mode="split", null_guard=0)  # 与 SVNN tools.py 等价
    tm["sva_split"] = (time.perf_counter() - t0) * 1e3
    for name in FIXED:
        t0 = time.perf_counter()
        out[name] = image_from_spectrum(apply_spectral_window(S0, support, name))
        tm[name] = (time.perf_counter() - t0) * 1e3
    return out, tm, alphas


def fixed_image(S0, shape, support, targets, name, strength=1.0, beta=1.0):
    """固定窗输出；beta>1 时额外给 beta 倍带宽（等主瓣宽度校准用）。"""
    S = S0 if beta == 1.0 else make_spectrum(shape, support, targets, bandwidth_scale=beta)
    Sw = apply_spectral_window(S, support, name, strength=strength, bandwidth_scale=beta)
    return image_from_spectrum(Sw)


def metric_row(scen, axis, method, m, ref_m, runtime):
    w = m["width_3db_px"]
    return {
        "scenario": scen, "axis": axis, "method": method,
        "method_label": LABELS.get(method, method),
        "kind": "SVA" if method.startswith("sva") else ("输入" if method == "rect" else "固定窗"),
        "pslr_db": round(m["pslr_db"], 3),
        "islr_db": round(m["islr_db"], 3),
        "width_3db_px": round(w, 3),
        "width_ratio_vs_rect": round(w / ref_m["width_3db_px"], 4),
        "peak_amp": round(m["peak_amp"], 6),
        "peak_ratio_vs_rect": round(m["peak_amp"] / ref_m["peak_amp"], 4),
        "mainlobe_valid": bool(m["valid"]),
        "runtime_ms": round(runtime, 2),
    }


def bisect_beta(S0, shape, support, targets, name, center, w_ref):
    """求使固定窗 -3 dB 宽度等于 w_ref 所需的带宽补偿系数 beta。"""
    def width(b):
        J = fixed_image(S0, shape, support, targets, name, beta=b)
        return profile_metrics(J[:, center])["width_3db_px"]
    lo, hi = 1.0, 3.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        if width(mid) > w_ref:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def equal_width_study(S0, shape, support, targets, center, w_ref, p_ref, i_ref, q):
    """同尺度对照：把固定窗强制对齐到 SVA 的主瓣宽度 / PSLR 尺度。"""
    rows = []
    lams = np.linspace(0, 1, 41)
    pareto = {}
    for name in FIXED:
        curve = []
        for lam in lams:
            J = fixed_image(S0, shape, support, targets, name, strength=float(lam))
            m = profile_metrics(J[:, center])
            curve.append((lam, m["width_3db_px"], m["pslr_db"], m["islr_db"]))
        pareto[name] = np.array(curve)

        # (1) 强度校准：保持 SVA 的主瓣宽度，固定窗只能把强度退到 ~0
        w0, p0 = curve[0][1], curve[0][2]
        if w0 >= w_ref - 1e-6:
            lam_eq_w, p_eq_w, w_eq_w = 0.0, p0, w0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(20):
                mid = 0.5 * (lo + hi)
                J = fixed_image(S0, shape, support, targets, name, strength=mid)
                if profile_metrics(J[:, center])["width_3db_px"] < w_ref:
                    lo = mid
                else:
                    hi = mid
            lam_eq_w = 0.5 * (lo + hi)
            J = fixed_image(S0, shape, support, targets, name, strength=lam_eq_w)
            m = profile_metrics(J[:, center])
            w_eq_w, p_eq_w = m["width_3db_px"], m["pslr_db"]

        # (2) 等旁瓣校准：要达到 SVA 的 PSLR，固定窗必须展宽多少主瓣
        lam_eq_p, w_eq_p = np.nan, np.nan
        for i in range(1, len(curve)):
            if curve[i][2] <= p_ref:
                f = (curve[i - 1][2] - p_ref) / max(curve[i - 1][2] - curve[i][2], 1e-12)
                lam_eq_p = curve[i - 1][0] + f * (curve[i][0] - curve[i - 1][0])
                w_eq_p = curve[i - 1][1] + f * (curve[i][1] - curve[i - 1][1])
                break
        if np.isnan(lam_eq_p):
            lam_eq_p, w_eq_p = 1.0, curve[-1][1]

        # (3) 带宽补偿：额外给 beta 倍带宽也能把主瓣拉回 W_ref，代价是带宽
        beta = bisect_beta(S0, shape, support, targets, name, center, w_ref)
        Jb = fixed_image(S0, shape, support, targets, name, beta=beta)
        mb = profile_metrics(Jb[:, center])
        Jn = fixed_image(S0, shape, support, targets, name)
        mn = profile_metrics(Jn[:, center])

        rows.append({
            "method": name, "method_label": label(name),
            "W_ref_px": round(w_ref, 3), "PSLR_SVA_dB": round(p_ref, 3),
            "ISLR_SVA_dB": round(i_ref, 3),
            "PSLR_native_dB": round(mn["pslr_db"], 3),
            "W_native_px": round(mn["width_3db_px"], 3),
            "W_native_ratio": round(mn["width_3db_px"] / w_ref, 4),
            "lambda_at_equal_width": round(lam_eq_w, 4),
            "W_at_equal_width_px": round(w_eq_w, 3),
            "PSLR_at_equal_width_dB": round(p_eq_w, 3),
            "PSLR_gap_at_equal_width_dB": round(p_eq_w - p_ref, 3),
            "lambda_at_equal_PSLR": round(lam_eq_p, 4),
            "W_at_equal_PSLR_px": round(w_eq_p, 3),
            "W_cost_at_equal_PSLR": round(w_eq_p / w_ref, 4),
            "bandwidth_beta": round(beta, 4),
            "W_with_beta_px": round(mb["width_3db_px"], 3),
            "PSLR_with_beta_dB": round(mb["pslr_db"], 3),
        })
    return rows, pareto


def weak_target_check(img, center, weak_a, truth=0.05, peak=None):
    """强弱双目标：弱目标对比度保持 + 虚假峰计数。"""
    from scipy.signal import find_peaks
    row = np.abs(img[center[0], :])
    pk = float(row.max()) if peak is None else peak
    wa = int(round(weak_a))
    # 度量窗只覆盖弱目标自身主瓣（±2 px），避开强目标主瓣肩部（约 ±3 px 处仍为 -10 dB）
    local = row[max(0, wa - 2):wa + 3].max() / pk
    peaks, _ = find_peaks(row, height=truth * pk * 1.2, distance=2)
    spurious = [p for p in peaks if abs(p - center[1]) > 5 and abs(p - wa) > 5]
    return {"weak_contrast": float(local), "weak_truth": truth,
            "weak_amp_error_pct": float(abs(local - truth) / truth * 100),
            "spurious_peaks": len(spurious)}


def write_csv(path, rows, fields=None):
    MET.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    fields = fields or list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"  [表] {path.relative_to(REPO)}")


# ---------------------------------------------------------------------------- 图
def fig_overview(imgs, center, alphas, q, tag=""):
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.4))
    items = [("rect", "输入：矩形窗（未加窗）"), ("sva", "经典 SVA（空变加权）"),
             ("hamming", "固定窗：Hamming"), ("hann", "固定窗：Hann"),
             ("blackman", "固定窗：Blackman")]
    for ax, (key, title) in zip(axes.ravel()[:5], items):
        im = imgs[key]
        d = db_image(crop(im, center, 48), ref=np.abs(im).max(), floor=-60)
        h = ax.imshow(d, cmap="inferno", vmin=-60, vmax=0, origin="upper")
        ax.set_title(f"{title}\n峰值 {np.abs(im).max():.3f}", fontsize=9)
        ax.set_xlabel("方位 / 采样"); ax.set_ylabel("距离 / 采样")
        plt.colorbar(h, ax=ax, fraction=0.046, label="dB")
    ax = axes.ravel()[5]
    # 两遍 SVA 的 alpha 上包络；低信噪区按输入幅度置零，避免数值噪声
    a = np.maximum(alphas[0], alphas[1])
    a = np.where(np.abs(imgs["rect"]) > 1e-2 * np.abs(imgs["rect"]).max(), a, 0.0)
    a = crop(a, center, 48)
    h = ax.imshow(a, cmap="viridis", vmin=0, vmax=0.5)
    ax.set_title("SVA 逐像素 alpha（距离/方位两遍上包络）\n亮=Hann(0.5) / 暗=矩形窗(0)，主瓣保持 0", fontsize=9)
    ax.set_xlabel("方位 / 采样"); ax.set_ylabel("距离 / 采样")
    plt.colorbar(h, ax=ax, fraction=0.046, label="alpha")
    fig.suptitle(f"V0.1 · 孤立点目标旁瓣抑制结果（{q}× 过采样，统一 -60~0 dB 尺度）", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    savefig(fig, f"sidelobe_v01_overview{tag}.png")


def fig_profiles(imgs, center, alphas, metrics_single, q):
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.8))
    rect_peak = np.abs(imgs["rect"]).max()
    keys = ["rect", "sva", "hamming", "hann", "blackman"]

    ax = axes[0, 0]
    for k in keys:
        prof_plot(ax, imgs[k][:, center[1]], center[0], 45,
                  np.abs(imgs[k]).max(), COLORS[k], LABELS[k])
    ax.set_title("距离向剖面（各自峰值归一）"); ax.set_xlabel("距离 / 采样"); ax.set_ylabel("dB")
    ax.set_ylim(-65, 2); ax.legend(fontsize=7, loc="lower right")

    ax = axes[0, 1]
    for k in keys:
        prof_plot(ax, imgs[k][center[0], :], center[1], 45,
                  np.abs(imgs[k]).max(), COLORS[k], LABELS[k])
    ax.set_title("方位向剖面（各自峰值归一）"); ax.set_xlabel("方位 / 采样"); ax.set_ylabel("dB")
    ax.set_ylim(-65, 2); ax.legend(fontsize=7, loc="lower right")

    ax = axes[0, 2]
    for k in keys:
        prof_plot(ax, imgs[k][:, center[1]], center[0], 45,
                  rect_peak, COLORS[k], LABELS[k])
    ax.set_title("绝对幅度（统一以输入峰值为参考）\n固定窗存在主瓣能量损失")
    ax.set_xlabel("距离 / 采样"); ax.set_ylabel("dB"); ax.set_ylim(-65, 2)
    ax.legend(fontsize=7, loc="lower right")

    ax = axes[1, 0]
    for k in keys:
        w = metrics_single["range"][k]["width_3db_px"]
        prof = imgs[k][:, center[1]]
        qi = sinc_interp(prof, 8)
        x = (np.arange(qi.size) / 8 - center[0]) / w
        y = db20(qi, ref=np.abs(imgs[k]).max(), floor_db=-70)
        sel = np.abs(x) <= 8
        ax.plot(x[sel], y[sel], lw=1.4, color=COLORS[k], label=LABELS[k])
    ax.axvspan(-0.5, 0.5, color="#f7c948", alpha=0.18)
    ax.set_title("同尺度对照：横轴按各自 -3 dB 主瓣宽度归一\n所有方法主瓣对齐后比较旁瓣")
    ax.set_xlabel("距离 / 主瓣宽度 (×W3)"); ax.set_ylabel("dB")
    ax.set_ylim(-65, 2); ax.legend(fontsize=7, loc="lower right")

    ax = axes[1, 1]
    a = alphas[1][center[0], :]
    x = np.arange(a.size) - center[1]
    sel = np.abs(x) <= 45
    ax.plot(x[sel], a[sel], lw=1.0, color=COLORS["sva"])
    ax.axhline(0.5, ls="--", lw=0.8, color="#888888")
    ax.set_title("SVA 逐像素 alpha：主瓣处≈0，旁瓣处≈0.5(Hann)\n自适应在矩形窗与 Hann 窗之间选择")
    ax.set_xlabel("方位 / 采样"); ax.set_ylabel("alpha"); ax.set_ylim(-0.03, 0.55)

    ax = axes[1, 2]
    for k in keys:
        prof_plot(ax, imgs[k][:, center[1]], center[0], 8,
                  np.abs(imgs[k]).max(), COLORS[k], LABELS[k], interp=32)
    ax.set_title("主瓣区放大：SVA 与输入重合（不展宽）")
    ax.set_xlabel("距离 / 采样"); ax.set_ylabel("dB"); ax.set_ylim(-30, 2)
    ax.legend(fontsize=7, loc="lower right")

    fig.suptitle("V0.1 · SVA vs 固定窗 剖面与空变加权机理", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    savefig(fig, "sidelobe_v01_profiles.png")


def fig_equal_width(rows, pareto, w_ref, p_ref, i_ref):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    ax = axes[0]
    for name in FIXED:
        c = pareto[name]
        ax.plot(c[:, 1], c[:, 2], lw=1.8, color=COLORS[name], label=label(name))
        ax.plot(c[-1, 1], c[-1, 2], "o", ms=5, color=COLORS[name])
    ax.plot(w_ref, p_ref, "*", ms=18, color=COLORS["sva"], zorder=5, label="经典 SVA")
    ax.axvline(w_ref, ls="--", lw=1.0, color="#d62728", alpha=0.7, label="SVA 主瓣宽度")
    ax.set_xlabel("-3 dB 主瓣宽度 / 采样"); ax.set_ylabel("PSLR / dB")
    ax.set_title("PSLR ~ 主瓣宽度 权衡（曲线=窗强度 0→1）")
    ax.legend(fontsize=8, loc="lower left"); ax.set_ylim(-65, -8)

    ax = axes[1]
    for name in FIXED:
        c = pareto[name]
        ax.plot(c[:, 1], c[:, 3], lw=1.8, color=COLORS[name], label=label(name))
    ax.plot(w_ref, i_ref, "*", ms=18, color=COLORS["sva"], zorder=5, label="经典 SVA")
    ax.axvline(w_ref, ls="--", lw=1.0, color="#d62728", alpha=0.7)
    ax.set_xlabel("-3 dB 主瓣宽度 / 采样"); ax.set_ylabel("ISLR / dB")
    ax.set_title("ISLR ~ 主瓣宽度 权衡")
    ax.legend(fontsize=8); ax.set_ylim(-65, -8)

    ax = axes[2]
    names = [label(r["method"]) for r in rows]
    costs = [r["W_cost_at_equal_PSLR"] for r in rows]
    bets = [r["bandwidth_beta"] for r in rows]
    x = np.arange(len(rows))
    ax.bar(x - 0.2, costs, 0.4, color=[COLORS[r["method"]] for r in rows], label="达到 SVA 同等 PSLR 的主瓣展宽")
    ax.bar(x + 0.2, bets, 0.4, color="#bdbdbd", label="对齐主瓣宽度所需额外带宽 β")
    ax.axhline(1.0, ls="--", lw=1.0, color="#d62728")
    ax.set_xticks(x); ax.set_xticklabels(names, fontsize=8)
    ax.set_ylabel("倍数"); ax.set_ylim(0, 2.15)
    ax.set_title("固定窗为追平 SVA 必须付出的分辨率代价\n虚线 = SVA 基准 1.0（无展宽、无需额外带宽）", fontsize=9)
    ax.legend(fontsize=7, loc="upper left")

    fig.suptitle(f"V0.1 · 同尺度对照：SVA (W3={w_ref:.2f} px, PSLR={p_ref:.2f} dB) 位于固定窗权衡曲线的左下方", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    savefig(fig, "sidelobe_v01_equal_width.png")


def fig_scenarios(all_imgs, center, weak_a, cell):
    fig, axes = plt.subplots(2, 4, figsize=(16.0, 7.6))
    for row, scen in enumerate(("strong_weak", "multipoint")):
        imgs = all_imgs[scen]
        for col, key in enumerate(("rect", "sva", "hann")):
            ax = axes[row, col]
            im = imgs[key]
            d = db_image(crop(im, center, 40), ref=np.abs(im).max(), floor=-50)
            ax.imshow(d, cmap="inferno", vmin=-50, vmax=0)
            t = "强/弱双目标" if scen == "strong_weak" else "多点目标"
            ax.set_title(f"{t} · {LABELS[key]}", fontsize=9)
            ax.set_xlabel("方位 / 采样"); ax.set_ylabel("距离 / 采样")
        ax = axes[row, 3]
        for key in ("rect", "sva", "hann"):
            qi = sinc_interp(imgs[key][center[0], :], 8)
            x = np.arange(qi.size) / 8 - center[1]
            y = db20(qi, ref=np.abs(imgs[key]).max(), floor_db=-60)
            sel = (x >= -10) & (x <= 3.0 * cell)
            ax.plot(x[sel], y[sel], lw=1.2, color=COLORS[key], label=LABELS[key])
        if scen == "strong_weak":
            ax.axvline(weak_a - center[1], ls="--", color="#d62728", lw=1.0)
            ax.annotate("弱目标\n(-26 dB)", xy=(weak_a - center[1], -26),
                        xytext=(weak_a - center[1] + 2, -18), fontsize=8, color="#d62728",
                        arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.8))
        ax.set_title("过强目标的方位剖面", fontsize=9)
        ax.set_xlabel("方位 / 采样（相对强目标）"); ax.set_ylabel("dB")
        ax.set_ylim(-55, 2); ax.legend(fontsize=7)
    fig.suptitle("V0.1 · 弱目标保留与多点场景（统一 -50~0 dB 尺度）", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    savefig(fig, "sidelobe_v01_scenarios.png")


def fig_real_slc(roi, q):
    up = oversample_image(roi, q)
    out = sva_oversampled(roi, q, decimate=False)
    cH, cW = up.shape
    half = min(220, cH // 2)
    ctr = (cH // 2, cW // 2)
    ref = float(np.abs(up).max())
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4))
    for ax, im, title in zip(
        axes[:2],
        [up, out],
        ["真实 SM SLC（2× 带限插值）", "经典 SVA 输出（保留过采样）"],
    ):
        h = ax.imshow(db_image(crop(im, ctr, half), ref=ref, floor=-45),
                      cmap="gray", vmin=-45, vmax=0)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("方位 / 采样"); ax.set_ylabel("距离 / 采样")
        plt.colorbar(h, ax=ax, fraction=0.046, label="dB")
    diff = db20(crop(out, ctr, half), ref=1.0) - db20(crop(up, ctr, half), ref=1.0)
    h = axes[2].imshow(np.clip(diff, -20, 20), cmap="RdBu_r", vmin=-20, vmax=20)
    axes[2].set_title("幅度差 (dB, SVA − 输入)", fontsize=9)
    axes[2].set_xlabel("方位 / 采样"); axes[2].set_ylabel("距离 / 采样")
    plt.colorbar(h, ax=axes[2], fraction=0.046, label="dB")
    fig.suptitle("V0.1 · 真实 Sentinel-1 SM SLC 适配（无真值，仅定性；S1 已做方位加权，SVA 收益有限）", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    savefig(fig, "sidelobe_v01_real_slc.png")
    return {
        "roi_shape": list(roi.shape), "oversample": q,
        "input_mean_abs": float(np.abs(roi).mean()),
        "output_mean_abs": float(np.abs(out).mean()),
        "input_entropy_proxy": float(np.mean((np.abs(up) / (np.abs(up).mean() + 1e-9)) ** 2)),
        "output_entropy_proxy": float(np.mean((np.abs(out) / (np.abs(out).mean() + 1e-9)) ** 2)),
    }


# ---------------------------------------------------------------------------- 主流程
def main(argv=None):
    ap = argparse.ArgumentParser(description="旁瓣抑制 V0.1 复现脚本")
    ap.add_argument("--quick", action="store_true", help="小尺寸快速冒烟测试")
    ap.add_argument("--skip-real", action="store_true", help="跳过真实 SM SLC 适配")
    args = ap.parse_args(argv)

    setup_mpl()
    n, q, interp = (256, 4, 16) if args.quick else (1024, 4, 16)
    shape = (n, n)
    support = (n // q, n // q)
    cell = n / support[0]
    center = (n // 2, n // 2)
    tag = "_quick" if args.quick else ""
    sc = scenarios(n, n, cell)
    weak_a = center[1] + 1.5 * cell

    print(f"旁瓣抑制 V0.1 | 版本 {__version__} | N={n} Q={q} 支撑={support} 分辨单元={cell:.0f} px")
    FIG.mkdir(parents=True, exist_ok=True); MET.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)

    all_imgs, all_tm, metrics_rows, metrics_by_scen = {}, {}, [], {}
    for scen, targets in sc.items():
        S0 = make_spectrum(shape, support, targets)
        imgs, tm, alphas = build_methods(S0, shape, support, q)
        all_imgs[scen], all_tm[scen] = imgs, tm
        ref = analyze_image(imgs["rect"], interp)
        metrics_by_scen[scen] = {}
        per_method = {m: (ref if m == "rect" else analyze_image(imgs[m], interp)) for m in ORDER}
        for axis in ("range", "azimuth"):
            r = ref[axis]
            for m in ORDER:
                mm = per_method[m][axis]
                metrics_rows.append(metric_row(scen, axis, m, mm, r, tm[m]))
                metrics_by_scen[scen].setdefault(axis, {})[m] = mm
        if scen == "single":
            single_alphas = alphas
            S_single, targets_single = S0, targets
        if scen in ("single", "strong_weak"):
            save_complex_mat(PROC / f"v01_{scen}.mat",
                             input=np.asarray(imgs["rect"], dtype=np.complex64),
                             sva=np.asarray(imgs["sva"], dtype=np.complex64),
                             hann=np.asarray(imgs["hann"], dtype=np.complex64))
            print(f"  [复数结果] data/processed/sidelobe/v01_{scen}.mat")

    write_csv(MET / f"sidelobe_v01_metrics{tag}.csv", metrics_rows)

    # ---- 同尺度对照（孤立点，距离向为主，方位向一致）
    m1 = metrics_by_scen["single"]["range"]
    w_ref, p_ref, i_ref = m1["sva"]["width_3db_px"], m1["sva"]["pslr_db"], m1["sva"]["islr_db"]
    print(f"  SVA 基准: W3={w_ref:.3f} px  PSLR={p_ref:.2f} dB  ISLR={i_ref:.2f} dB")
    eq_rows, pareto = equal_width_study(
        S_single, shape, support, targets_single, center[1], w_ref, p_ref, i_ref, q)
    write_csv(MET / f"sidelobe_v01_equal_width{tag}.csv", eq_rows)

    # ---- 图
    print("生成结果图 …")
    fig_overview(all_imgs["single"], center, single_alphas, q, tag)
    fig_profiles(all_imgs["single"], center, single_alphas, metrics_by_scen["single"], q)
    fig_equal_width(eq_rows, pareto, w_ref, p_ref, i_ref)
    fig_scenarios(all_imgs, center, weak_a, cell)

    # ---- 强弱双目标保留
    weak = {}
    for m in ("rect", "sva", "hamming", "hann", "blackman"):
        weak[m] = weak_target_check(all_imgs["strong_weak"][m], center, weak_a)
    ref_c = weak["rect"]["weak_contrast"]
    for m in weak:
        weak[m]["interference_suppression_db"] = float(
            20 * np.log10(weak[m]["weak_contrast"] / ref_c))
    print("  弱目标(-26 dB) 处对比度:", {k: f"{v['weak_contrast']:.3f}" for k, v in weak.items()})
    print("  相对输入的旁瓣干扰压低 (dB):",
          {k: f"{v['interference_suppression_db']:.1f}" for k, v in weak.items() if k != "rect"})

    # ---- 边界 / 退化输入检查
    z = np.zeros((64, 64), dtype=complex)
    z_out = sva_2d(z, 2)
    zero_ok = bool(np.all(z_out == 0) and np.all(np.isfinite(z_out)))
    tiny = build_methods(make_spectrum((64, 64), (16, 16),
                                      [{"r": 32, "a": 32, "amp": 1e-6}]),
                         (64, 64), (16, 16), 4)[0]["sva"]
    tiny_ok = bool(np.all(np.isfinite(tiny)) and np.abs(tiny).max() < 1e-4)
    edge = sva_2d(image_from_spectrum(make_spectrum((64, 64), (16, 16),
                                                   [{"r": 3, "a": 3, "amp": 1.0}])), 4)
    edge_ok = bool(np.all(np.isfinite(edge)))
    ident = sva_oversampled(image_from_spectrum(
        make_spectrum((64, 64), (64, 64), [{"r": 32, "a": 32, "amp": 1.0}])), 4, wmax=0)
    ident_src = image_from_spectrum(make_spectrum((64, 64), (64, 64),
                                                  [{"r": 32, "a": 32, "amp": 1.0}]))
    identity_err = float(np.abs(ident - ident_src).max())

    # ---- 真实 SM SLC 适配
    real_info = None
    slc_path = REPO / "data" / "processed" / "slc" / "slc_VV_2048x2048.npy"
    if not args.skip_real and slc_path.exists():
        try:
            a = np.load(slc_path, mmap_mode="r")
            r0, c0 = max(0, (a.shape[0] - 512) // 2), max(0, (a.shape[1] - 512) // 2)
            roi = np.asarray(a[r0:r0 + 256, c0:c0 + 256], dtype=np.complex128)
            real_info = fig_real_slc(roi, 2)
            real_info["source"] = str(slc_path.relative_to(REPO))
            real_info["roi_offset"] = [r0, c0]
            print("  [真实 SLC 适配] 已生成（无真值，仅定性）")
        except Exception as exc:  # 不因真实数据缺失/损坏阻断算法交付
            real_info = {"error": repr(exc)}
            print(f"  [真实 SLC 适配] 跳过: {exc}")
    elif args.skip_real:
        real_info = {"skipped": True}

    # ---- 验收
    rect_m = m1["rect"]
    checks = {
        "1_SVA_主瓣不展宽(相对输入<=5%)":
            abs(w_ref / rect_m["width_3db_px"] - 1) <= 0.05,
        "2_SVA_PSLR_改善>=10dB":
            (rect_m["pslr_db"] - p_ref) >= 10.0,
        "3_同主瓣宽度下所有固定窗PSLR均差于SVA>=10dB":
            all(r["PSLR_gap_at_equal_width_dB"] >= 10.0 for r in eq_rows),
        "4_达到SVA同等PSLR时固定窗主瓣均展宽>=10%":
            all(r["W_cost_at_equal_PSLR"] >= 1.10 for r in eq_rows),
        "5_强弱场景SVA旁瓣干扰压低>=10dB":
            weak["sva"]["interference_suppression_db"] <= -10.0,
        "6_SVA无新增虚假峰(强/弱目标剖面)":
            weak["sva"]["spurious_peaks"] <= weak["rect"]["spurious_peaks"],
        "7_全零输入输出为零": zero_ok,
        "8_极弱信号输出有限且不放大": tiny_ok,
        "9_近边界目标无NaN": edge_ok,
        "10_wmax=0恒等变换": identity_err < 1e-10,
        "11_指标口径自洽(rect PSLR≈-13.26dB)":
            abs(rect_m["pslr_db"] + 13.26) < 0.6,
        "12_复数解与SVNN官方实虚分离实现一致(PSLR差<=3dB)":
            abs(metrics_by_scen["single"]["range"]["sva_split"]["pslr_db"] - p_ref) <= 3.0,
    }
    checks = {k: bool(v) for k, v in checks.items()}
    all_ok = all(checks.values())
    print("\n验收：")
    for k, v in checks.items():
        print(f"  {'OK ' if v else 'FAIL'}  {k}")
    print("全部验收: " + ("OK" if all_ok else "未通过（见上）"))

    # ---- 人读版对照表
    md = ["# V0.1 · 传统方法对照表（SVA vs 固定窗）", "",
          f"数据：{n}×{n} 复数点目标，{q}× 过采样，频谱支撑 {support[0]}×{support[1]}；"
          "剖面 16× sinc 插值；PSLR/ISLR/主瓣宽度口径同 `week3_imaging.m::analyze_1d`。", "",
          "## 1 原尺度（同一复数图像、同一可用带宽）", "",
          "| 方法 | PSLR (dB) | ISLR (dB) | −3 dB 主瓣宽度 (px) | 相对输入展宽 | 峰值保持 | 耗时 (ms) |",
          "|---|---:|---:|---:|---:|---:|---:|"]
    for m in ORDER:
        d = m1[m]
        md.append(f"| {LABELS[m]} | {d['pslr_db']:.2f} | {d['islr_db']:.2f} | "
                  f"{d['width_3db_px']:.2f} | {d['width_3db_px']/rect_m['width_3db_px']:.2f}× | "
                  f"{d['peak_amp']/rect_m['peak_amp']:.2f}× | {all_tm['single'][m]:.1f} |")
    md += ["", "> 固定窗的峰值衰减为二维相干增益（未做增益补偿，PSLR/ISLR/宽度均为比值，不受影响）。", "",
           "## 2 同尺度对照（强制对齐到 SVA 的主瓣宽度 / 旁瓣水平）", "",
           f"SVA 基准：W3 = {w_ref:.2f} px，PSLR = {p_ref:.2f} dB，ISLR = {i_ref:.2f} dB。", "",
           "| 固定窗 | 原生 W3 (px) | 原生 PSLR (dB) | 对齐 W3 所需窗强度 λ | 对齐后 PSLR (dB) | 与 SVA 差 (dB) | 达到 SVA PSLR 所需 W3 (px) | 分辨率代价 | 带宽补偿 β | 补带宽后 PSLR (dB) |",
           "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in eq_rows:
        md.append(f"| {r['method_label']} | {r['W_native_px']:.2f} | {r['PSLR_native_dB']:.2f} | "
                  f"{r['lambda_at_equal_width']:.3f} | {r['PSLR_at_equal_width_dB']:.2f} | "
                  f"+{r['PSLR_gap_at_equal_width_dB']:.2f} | {r['W_at_equal_PSLR_px']:.2f} | "
                  f"{r['W_cost_at_equal_PSLR']:.2f}× | {r['bandwidth_beta']:.2f}× | "
                  f"{r['PSLR_with_beta_dB']:.2f} |")
    md += ["", "## 3 结论（按实测数据，不做超出证据的断言）", "",
           f"1. 经典 SVA 把孤立点 PSLR 从 {rect_m['pslr_db']:.2f} dB 降到 {p_ref:.2f} dB "
           f"（改善 {rect_m['pslr_db']-p_ref:.2f} dB），ISLR 从 {rect_m['islr_db']:.2f} dB 降到 {i_ref:.2f} dB，"
           f"而 −3 dB 主瓣宽度 {rect_m['width_3db_px']:.2f} → {w_ref:.2f} px "
           f"（变化 {abs(w_ref/rect_m['width_3db_px']-1)*100:.1f}%）——**不牺牲分辨率**。",
           "2. 在**同一主瓣宽度刻度**上，固定窗要保持这个宽度只能把窗强度退到 ≈0（即退化为不加窗），"
           f"PSLR 回到 ≈ {eq_rows[0]['PSLR_at_equal_width_dB']:.2f} dB，比 SVA 差 "
           f"≥ {min(r['PSLR_gap_at_equal_width_dB'] for r in eq_rows):.1f} dB。",
           "3. 固定窗在**满强度**下确实能得到更低的绝对 PSLR，但代价是主瓣展宽 "
           + "、".join(f"{label(r['method'])} {r['W_native_ratio']:.2f}×" for r in eq_rows) +
           "；若允许额外带宽 β 把主瓣拉回同一尺度，等价于在原带宽下损失同等分辨率。",
           "4. 因此 SVA 的优势是**同分辨率 / 同可用带宽下的旁瓣抑制与主瓣保真**，"
           "而不是绝对 PSLR 低于 Blackman 这类极深抑制窗；这一口径与 Stankwitz(1995)[4] 一致。",
           "5. 复数最小二乘解与 SVNN 官方 `tools.py` 的实虚分离 SVA 结果一致，"
           "可作为后续 SVNN 网络输出的同尺度传统对照。",
           "", "## 4 强弱双目标（弱目标 −26 dB，位于第一旁瓣峰附近）", "",
           "| 方法 | 弱目标处对比度 | 相对输入变化 (dB；负值=干扰降低) | 幅度偏差 | 虚假峰数 |",
           "|---|---:|---:|---:|---:|",]
    for m in ("rect", "sva", "hamming", "hann", "blackman"):
        v = weak[m]
        md.append(f"| {LABELS[m]} | {v['weak_contrast']:.4f} | "
                  f"{v['interference_suppression_db']:.1f} | {v['weak_amp_error_pct']:.0f}% | "
                  f"{v['spurious_peaks']} |")
    md += ["", f"> SVA 把强目标旁瓣对弱目标位置的干扰压低 "
           f"{-weak['sva']['interference_suppression_db']:.1f} dB，且虚假峰从 "
           f"{weak['rect']['spurious_peaks']} 降到 {weak['sva']['spurious_peaks']}；"
           f"但弱目标幅度仍被低估 {weak['sva']['weak_amp_error_pct']:.0f}% —— "
           "这是经典 SVA（最小幅度约束类方法）的固有局限，也正是后续 SVNN 用 MEC 监督改进主瓣/弱目标保真的动机。", ""]
    (MET / f"sidelobe_v01_comparison{tag}.md").write_text("\n".join(md), encoding="utf-8")
    print(f"  [表] results/metrics/sidelobe_v01_comparison{tag}.md")

    # ---- 报告 JSON（参数 + 处理链 + 验收）
    report = {
        "module": "src/sidelobe", "version": __version__,
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "source_plan": "哨兵SAR图像干扰处理项目规划方案_缩减版.docx §四/§五第3周/§七.2",
        "parameters": {
            "image_shape": [n, n], "oversample_Q": q, "spectral_support": list(support),
            "resolution_cell_px": cell, "sva_wmax": 0.5, "sva_tap_step": q,
            "sva_mode": "complex", "profile_interp": interp,
            "window_family": "generalized cosine, u=k/M in [-0.5,0.5]",
            "scenarios": list(sc.keys()), "methods": list(ORDER),
        },
        "processing_chain": [
            "make_spectrum (rect support + point-target phase ramps)",
            "ifft2 -> oversampled complex image",
            "fixed windows: spectral_window_2d -> ifft2",
            "SVA: sva_2d along range then azimuth (tap_step=Q)",
            "sinc_interp(16x) -> profile_metrics (PSLR/ISLR/-3dB/peak)",
            "equal-width study: strength lambda sweep + bandwidth beta bisection",
        ],
        "single_point_reference": {
            "rect": {k: float(m1["rect"][k]) for k in ("pslr_db", "islr_db", "width_3db_px", "peak_amp")},
            "sva": {"pslr_db": float(p_ref), "islr_db": float(i_ref),
                    "width_3db_px": float(w_ref), "peak_amp": float(m1["sva"]["peak_amp"])},
        },
        "equal_width": eq_rows,
        "weak_target": weak,
        "edge_cases": {"all_zero": zero_ok, "weak_signal": tiny_ok,
                       "near_boundary": edge_ok, "identity_max_err": identity_err},
        "real_slc_adaptation": real_info,
        "acceptance": {"checks": checks, "all_ok": all_ok},
        "limitations": [
            "V0.1 为传统算法基线；深度旁瓣抑制网络 SVNN 属第 4-7 周，本版只预留同尺度对照接口。",
            "真实 SM SLC 已由 ESA 处理器做方位加权且过采样有限，SVA 收益有限；无真值只能定性，"
            "第 5-7 周需补独立场景适配实验与失败案例。",
            "规划方案 §六.1 要求 SVA 封装为 MATLAB 函数，本版按 src/sidelobe 目录约定先交付 Python/NumPy 实现，"
            "第 8 周 Streamlit 集成时再补 MATLAB 薄封装。",
            f"强弱双目标场景中 SVA 仍使邻近弱目标幅度低估 "
            f"{weak['sva']['weak_amp_error_pct']:.1f}%（经典 SVA 固有局限），"
            "需由后续 SVNN/RSVA+CNN 路线补偿。",
        ],
    }
    rp = MET / f"sidelobe_v01_report{tag}.json"
    rp.write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    print(f"  [报告] {rp.relative_to(REPO)}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
