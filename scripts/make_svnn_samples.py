#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
make_svnn_samples.py —— 旁瓣抑制网络 SVNN 的 sample/gt 样本生成（纯仿真，场景级划分）

数据契约（来自 third_party/SVNN/dataset.py + svnn.py + inference.py，不可改）：
    * .mat 键名必须是 ``sample``（带旁瓣 1D 幅度剖面）与 ``gt``（干净剖面）；
    * 数组形状 (512, 1)，dtype float32 —— BasicDataset 会 permute(1,0) 成 (1,512)，
      再送进 Conv1d(in_channels=1)；若存成 (1,512) 会被当成 512 通道而报错；
    * 目录相对 SVNN 进程的 cwd 硬编码：data/train/{sample,gt}/ 与 data/val/{sample,gt}/；
    * 文件名必须是 0.mat, 1.mat, ... 连续编号（dataset.py 用 len(os.listdir) 生成索引）。

样本物理（与 src/sidelobe 的 V0.1 同一套带限模型）：
    * 支撑 M=64 / FFT 长度 L=512 → Q=8 倍过采样，距离/方位 PSF 均为 |sinc(n/Q)|，
      自然带 -13.26 dB 的 sinc 旁瓣（sample 的来源）；
    * gt 是**同一硬件分辨率下**的稀疏真值：每个散射点用 FWHM=0.886·Q 的高斯主瓣表示，
      没有 sinc 旁瓣；幅度取点目标真实幅度，因此落在强目标旁瓣里的弱目标幅度被保留
      （这正是经典 SVA 低估约 30%、SVNN 用监督要修正的点）；
    * 两类剖面随机混合：孤立强点 / 强弱邻近目标 / 多点稀疏场景，另有低电平复噪声。

防泄漏（与自聚焦样本同一纪律）：
    * 每个合成点目标布局登记为独立 scene（SIM_SL_0001..），显式分配 train/val；
    * 同一 scene 的 8 条剖面全部落在同一集合；唯一真实景 S1A_... 固定为 test，
      不生成本脚本的 train/val 样本；
    * 索引 dataset_index.csv 带 scene_id/split，逐行与 scene_split.json 核对。

用法：
    python scripts/make_svnn_samples.py            # 生成 + 部署到 SVNN data/ 目录
    python scripts/make_svnn_samples.py --check    # 只校验（不写文件）
    python scripts/make_svnn_samples.py --scenes 12 --per-scene 8
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy.io as sio

ROOT = Path(__file__).resolve().parent.parent
CANON = ROOT / "data" / "processed" / "sidelobe" / "svnn"
DEPLOY = ROOT / "third_party" / "SVNN" / "data"
INDEX_CSV = CANON / "dataset_index.csv"
REPORT_JSON = CANON / "generation_report.json"
SPLIT_JSON = ROOT / "data" / "splits" / "scene_split.json"
INVENTORY = ROOT / "data" / "splits" / "scene_inventory.csv"

L = 512          # SVNN 固定序列长度（INPUTLENGTH）
Q = 8            # 过采样倍数；支撑 M = L/Q = 64
M = L // Q
SCENE_PREFIX = "SIM_SL_"
REAL_SCENE_ID = "S1A_20250303T140022_072E7E"
SEED = 20261202
N_SCENES = 12
PER_SCENE = 8
FIELDS = ["file", "relpath", "scene_id", "split", "source", "direction",
          "scenario", "n_targets", "weak_db", "noise_std",
          "side_gain_db", "fwhm_sample", "fwhm_gt"]

# 每个场景的 8 条剖面按固定配方轮换，保证三类样本比例稳定
RECIPES = ("single", "strong_weak", "multi", "strong_weak",
           "multi", "single", "multi", "strong_weak")


def read_split() -> dict[str, str]:
    with open(SPLIT_JSON, "r", encoding="utf-8") as f:
        doc = json.load(f)
    out = {}
    for split, ids in doc.get("splits", {}).items():
        for sid in ids:
            out[sid] = split
    return out


def svnn_scenes(split_of: dict[str, str]) -> dict[str, list[str]]:
    got = {"train": [], "val": []}
    for sid, split in split_of.items():
        if sid.startswith(SCENE_PREFIX) and split in got:
            got[split].append(sid)
    for v in got.values():
        v.sort()
    return got


def _fwhm(prof: np.ndarray, pk: int, q: int) -> float:
    """主峰 -3 dB 宽度（线性插值，原始采样单位），搜素限制在 ±2Q 内。"""
    half = prof[pk] / np.sqrt(2.0)
    lo = max(0, pk - 2 * q)
    hi = min(prof.size - 1, pk + 2 * q)

    def cross(indices, value):
        prev = None
        step = -1 if indices[1] < indices[0] else 1   # 左半轴是递减序列
        for i in indices:
            if prof[i] <= value:
                if prev is None:
                    return float(i)
                a, b = prof[prev], prof[i]
                return float(prev + step * (a - value) / max(a - b, 1e-12))
            prev = i
        return float(indices[-1])

    left = cross(range(pk, lo - 1, -1), half)
    right = cross(range(pk, hi + 1), half)
    return right - left


def make_pair(rng: np.random.Generator, scenario: str):
    """合成一对 (sample, gt) 与元数据。返回 1D float64 数组。"""
    n = np.arange(L, dtype=float)
    k = np.fft.fftfreq(L) * L                    # 自然 FFT 顺序的整数频率
    mask = np.abs(k) <= M / 2

    margin = 3 * Q
    targets = []

    if scenario == "single":
        targets.append({"x": rng.uniform(margin, L - margin), "amp": 1.0,
                        "phase": rng.uniform(-np.pi, np.pi), "db": 0.0})
    elif scenario == "strong_weak":
        x0 = rng.uniform(margin + Q, L - margin - Q)
        weak_db = float(rng.uniform(12, 30))
        sign = 1.0 if rng.random() < 0.5 else -1.0
        targets.append({"x": x0, "amp": 1.0, "phase": rng.uniform(-np.pi, np.pi), "db": 0.0})
        targets.append({"x": x0 + sign * rng.uniform(1.2, 2.2) * Q,
                        "amp": 10 ** (-weak_db / 20), "phase": rng.uniform(-np.pi, np.pi),
                        "db": weak_db})
        if rng.random() < 0.35:  # 偶尔再加一个更弱的远目标
            targets.append({"x": rng.uniform(margin, L - margin), "amp": 10 ** (-rng.uniform(24, 34) / 20),
                            "phase": rng.uniform(-np.pi, np.pi), "db": 34.0})
    elif scenario == "multi":
        k_t = int(rng.integers(3, 7))
        xs = []
        for _ in range(k_t):
            for _try in range(60):
                x = rng.uniform(margin, L - margin)
                if all(abs(x - o) > 1.6 * Q for o in xs):
                    xs.append(x)
                    break
        dbs = np.concatenate([[0.0], rng.uniform(8, 30, size=len(xs) - 1)])
        for x, db in zip(xs, dbs):
            targets.append({"x": float(x), "amp": float(10 ** (-db / 20)),
                            "phase": float(rng.uniform(-np.pi, np.pi)), "db": float(db)})
    else:
        raise ValueError(f"未知场景类型 {scenario}")

    # 带限复数剖面：rect 频谱支撑 → |sinc(n/Q)| 主瓣 + -13.26 dB 旁瓣
    S = np.zeros(L, dtype=np.complex128)
    for t in targets:
        S += t["amp"] * np.exp(1j * t["phase"]) * mask * np.exp(-2j * np.pi * k * t["x"] / L)
    S *= L / M
    g_clean = np.fft.ifft(S)

    # 实的“干净”真值：同分辨率（幅度 FWHM=0.886Q）高斯主瓣，无 sinc 旁瓣，弱目标幅度保真。
    # 注意 W3 定义在【幅度】降到 peak/√2：高斯 exp(-x²/2σ²) 的该宽度为 2σ√(ln2)，
    # 不是功率域的 2σ√(2ln2)；用错会让 gt 主瓣比 sample 窄 ~30%。
    sigma = 0.886 * Q / (2 * np.sqrt(np.log(2)))
    gt_raw = np.zeros(L, dtype=float)
    for t in targets:
        gt_raw += t["amp"] * np.exp(-0.5 * ((n - t["x"]) / sigma) ** 2)

    noise_std = float(rng.uniform(0.0, 0.006))
    noise = noise_std * (rng.standard_normal(L) + 1j * rng.standard_normal(L)) / np.sqrt(2)
    norm = max(float(np.max(np.abs(g_clean))), float(np.max(gt_raw)), 1e-12)

    sample = np.clip(np.abs(g_clean + noise) / norm, 0.0, 1.0)
    gt = np.clip(gt_raw / norm, 0.0, 1.0)

    # 元数据：旁瓣区能量增益、主瓣宽度一致性。
    # 旁瓣区必须排除【所有】目标的主瓣邻域；只排除最强峰会把其它弱目标当成旁瓣，
    # 使多点场景的 gt 旁瓣能量虚高（曾误报 2.38 dB）。
    dist_to_any = np.min(np.abs(n[:, None] - np.array([t["x"] for t in targets])[None, :]), axis=1)
    side = dist_to_any > 2 * Q
    pk = int(np.argmax(sample))
    e_s = float(np.sum(sample[side] ** 2))
    e_g = float(np.sum(gt[side] ** 2))
    gain_db = float(10 * np.log10((e_s + 1e-12) / (e_g + 1e-12)))
    fw_s, fw_g = _fwhm(sample, pk, Q), _fwhm(gt, int(np.argmax(gt)), Q)

    meta = {
        "scenario": scenario,
        "n_targets": len(targets),
        "weak_db": float(min([t["db"] for t in targets[1:]], default=0.0)),
        "noise_std": noise_std,
        "side_gain_db": gain_db,
        "fwhm_sample": fw_s,
        "fwhm_gt": fw_g,
    }
    return sample, gt, meta


def _mat(path: Path, key: str, arr: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    # BasicDataset 期望 (512,1) float32：permute(1,0) -> (1,512)
    sio.savemat(str(path), {key: np.asarray(arr, dtype=np.float32).reshape(L, 1)})


def generate(n_scenes: int, per_scene: int) -> int:
    split_of = read_split()
    scenes = svnn_scenes(split_of)
    n_train = min(n_scenes, len(scenes["train"]))
    n_val = max(1, min(n_scenes // 6, len(scenes["val"])))
    if not scenes["train"] or not scenes["val"]:
        raise SystemExit("train/val 合成场景不足；请先在 scene_inventory.csv 登记 SIM_SL_* 场景")

    rows = []
    report = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "seed": SEED, "L": L, "Q": Q, "support": M,
        "contract": {"keys": ["sample", "gt"], "shape": [L, 1], "dtype": "float32",
                     "deploy_dir": "third_party/SVNN/data/{train,val}/{sample,gt}/0.mat..."},
        "counts": {}, "scenes": {},
    }

    for split, n_use in (("train", n_train), ("val", n_val)):
        use = scenes[split][:n_use]
        idx = 0
        for si, sid in enumerate(use):
            for j in range(per_scene):
                recipe = RECIPES[j % len(RECIPES)]
                rng = np.random.default_rng(SEED + 1000 * int(sid[-4:]) + j)
                sample, gt, meta = make_pair(rng, recipe)
                direction = "range" if (si + j) % 2 == 0 else "azimuth"

                rel = f"{split}/sample/{idx}.mat"
                _mat(CANON / rel, "sample", sample)
                _mat(CANON / f"{split}/gt/{idx}.mat", "gt", gt)
                rows.append({
                    "file": f"{idx}.mat", "relpath": rel, "scene_id": sid, "split": split,
                    "source": "simulated_bandlimited", "direction": direction,
                    "scenario": meta["scenario"], "n_targets": meta["n_targets"],
                    "weak_db": f"{meta['weak_db']:.2f}", "noise_std": f"{meta['noise_std']:.5f}",
                    "side_gain_db": f"{meta['side_gain_db']:.2f}",
                    "fwhm_sample": f"{meta['fwhm_sample']:.2f}", "fwhm_gt": f"{meta['fwhm_gt']:.2f}",
                })
                report["scenes"].setdefault(sid, {"split": split, "n": 0})
                report["scenes"][sid]["n"] += 1
                idx += 1
        report["counts"][split] = idx

    CANON.mkdir(parents=True, exist_ok=True)
    with open(INDEX_CSV, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    with open(REPORT_JSON, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    deployed = deploy()
    print(f"[make_svnn] 生成 {len(rows)} 对（train {report['counts']['train']} / "
          f"val {report['counts']['val']}），场景 {len(report['scenes'])} 个")
    print(f"[make_svnn] 规范目录: {CANON}")
    print(f"[make_svnn] 部署目录: {DEPLOY}（{deployed} 个 .mat）")
    return 0


def deploy() -> int:
    """复制到 SVNN 官方 BasicDataset 硬编码的相对目录（覆盖同名编号）。"""
    cnt = 0
    for split in ("train", "val"):
        for sub in ("sample", "gt"):
            src = CANON / split / sub
            dst = DEPLOY / split / sub
            if not src.is_dir():
                continue
            dst.mkdir(parents=True, exist_ok=True)
            for old in dst.glob("*.mat"):
                old.unlink()
            for p in sorted(src.glob("*.mat")):
                shutil.copy2(p, dst / p.name)
                cnt += 1
    return cnt


def check() -> int:
    split_of = read_split()
    if not INDEX_CSV.exists():
        raise SystemExit("缺少 dataset_index.csv，请先生成样本")
    with open(INDEX_CSV, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    errors = []
    per_split: dict[str, list[int]] = {"train": [], "val": []}
    scene_split: dict[str, set[str]] = {"train": set(), "val": set()}

    for r in rows:
        sid, split, num = r["scene_id"], r["split"], int(Path(r["relpath"]).stem)
        per_split.setdefault(split, []).append(num)
        scene_split.setdefault(split, set()).add(sid)
        if split_of.get(sid) != split:
            errors.append(f"{r['relpath']}: scene_id {sid} 划分冲突")
        if split == "test" or sid == REAL_SCENE_ID:
            errors.append(f"{r['relpath']}: 真实景不得进入 train/val")
        for sub, key in (("sample", "sample"), ("gt", "gt")):
            p = CANON / split / sub / f"{num}.mat"
            q = DEPLOY / split / sub / f"{num}.mat"
            if not p.exists():
                errors.append(f"规范文件缺失 {p}")
                continue
            if not q.exists() or q.stat().st_size != p.stat().st_size:
                errors.append(f"部署文件缺失/不一致 {q}")
            d = sio.loadmat(str(p))
            if key not in d:
                errors.append(f"{p}: 缺少键 {key}")
                continue
            a = d[key]
            if a.shape != (L, 1) or a.dtype.kind != "f":
                errors.append(f"{p}: 形状/类型错误 {a.shape} {a.dtype}")
            if not np.isfinite(a).all() or a.min() < -1e-6 or a.max() > 1.0001:
                errors.append(f"{p}: 数值越界/非有限")
        gain = float(r["side_gain_db"])
        if gain < 3.0:
            errors.append(f"{r['relpath']}: gt 旁瓣能量未显著低于 sample ({gain:.2f} dB)")
        fs, fg = float(r["fwhm_sample"]), float(r["fwhm_gt"])
        if not (0.8 <= fg / max(fs, 1e-6) <= 1.2):
            errors.append(f"{r['relpath']}: 主瓣宽度失配 {fs:.2f} vs {fg:.2f}")

    for split, nums in per_split.items():
        if nums != list(range(len(nums))):
            errors.append(f"{split}: 编号不连续 {min(nums)}..{max(nums)} / {len(nums)}")
        for sub in ("sample", "gt"):
            got = sorted(int(p.stem) for p in (DEPLOY / split / sub).glob("*.mat"))
            if got != list(range(len(nums))):
                errors.append(f"部署 {split}/{sub}: 编号不连续 {got[:5]}...")
    if scene_split["train"] & scene_split["val"]:
        errors.append("train/val 场景重叠")
    if REAL_SCENE_ID in scene_split["train"] | scene_split["val"]:
        errors.append("真实景进入 train/val")

    print(f"[check] train={len(per_split['train'])} val={len(per_split['val'])} "
          f"场景 train={len(scene_split['train'])} val={len(scene_split['val'])}")
    if errors:
        print("[check] FAIL：")
        for e in errors[:20]:
            print("   -", e)
        return 1
    print("[check] PASS：编号连续、键/形状/类型正确、gt 更干净、主瓣同宽、场景无泄漏。")
    return 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scenes", type=int, default=N_SCENES, help="使用的合成场景数")
    ap.add_argument("--per-scene", type=int, default=PER_SCENE, help="每场景剖面数")
    ap.add_argument("--check", action="store_true", help="只校验，不写文件")
    args = ap.parse_args()
    sys.exit(check() if args.check else generate(args.scenes, args.per_scene))


if __name__ == "__main__":
    main()
