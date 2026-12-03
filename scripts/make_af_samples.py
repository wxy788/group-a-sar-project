#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
make_af_samples.py —— 自聚焦网络样本生成（纯仿真训练 / 真实景仅 test）

背景（2026-12-02 决策）：
    唯一真实景 S1A_20250303T140022_072E7E 按 docs/data-pipeline.md §1 固定为 test，
    不参与任何合成训练。原 week3_autofocus.m 的 24 对 256x256 样本实际取自真实
    SM SLC 切片，虽标注「第4周训练用」，直接拿去训练会造成场景级数据泄漏。
    本脚本落实用户选定方案：
      1) train/val 样本：全部来自「B1 同源」仿真多点目标场景，每个场景一个独立
         scene_id，按 data/splits/scene_split.json 决定归属；
      2) test 样本：把历史 24 对真实景样本物理迁入 samples/test/，只做定性评估；
      3) 统一索引 dataset_index.csv 带 scene_id / split / source 列，可与划分文件核对。

为什么不是直接切 B1 那一张图：
    B1 只有 512x512，切 256 窗口最多 4 个且高度重叠，无法构成独立场景，
    训练会严重过拟合。因此以 B1 的【带限矩形频谱支撑】为模板（从 B1 实测推断），
    每个场景重新随机化点目标的位置/幅度/相位 —— 物理模型与 B1 完全一致，
    但每个 scene 是独立实现，满足 append-only 的按场景划分要求。

相位误差口径与 src/autofocus/week3_autofocus.m 完全一致：
    u = 2*fftfreq(Na)  ∈ [-1,1)
    quad: phi = a2 * u^2
    rand: 白噪声经高斯平滑后归一到指定 RMS
    def = ifft( fft(ref, axis=1) * exp(-j*phi), axis=1 )   # apply_phase(ref, -phi)

用法：
    python scripts/make_af_samples.py
    python scripts/make_af_samples.py --check
    python scripts/make_af_samples.py --scenes 12
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fix_af_real_samples import check_file, normalize_dir  # noqa: E402  同目录脚本

ROOT = Path(__file__).resolve().parent.parent
SIM_MAT = ROOT / "data" / "processed" / "simulation" / "sim_multi.mat"
SAMP_DIR = ROOT / "data" / "processed" / "autofocus" / "samples"
INDEX_CSV = ROOT / "data" / "processed" / "autofocus" / "dataset_index.csv"
SPLIT_JSON = ROOT / "data" / "splits" / "scene_split.json"

REAL_SCENE_ID = "S1A_20250303T140022_072E7E"
SCENE_PREFIX = "SIM_AF_"
SCENE_N = 512
BLK = 256
SEED = 20261202
FIELDS = ["scene_id", "split", "file", "relpath", "source",
          "error_type", "phase_rms_rad", "row0", "col0", "size"]


def load_b1():
    """读 sim_multi.mat (v7.3) 的 img_m，裁出与 MATLAB build_bases 相同的 B1 512x512。

    MATLAB: r0 = 513-256 = 257, c0 = 701-256 = 445 (1-based), 取 257:768 / 445:956
    Python 0-based 对应 [256:768] / [444:956]。

    ⚠ 坑：MATLAB 按列优先写 v7.3 (HDF5)，h5py 读回的是【转置】矩阵
    （已用 4 个点目标峰值位置核对：(300,200)/(700,512)/... 正是转置结果）。
    必须 .T 转回 MATLAB 原始 (Nr=距离, Na=方位) 方向，否则距离/方位带宽对调，
    推断出的频谱支撑和 PSF 主瓣宽度会完全反掉。
    """
    with h5py.File(SIM_MAT, "r") as f:
        d = f["img_m"][:]
        img = np.asarray(d["real"], dtype=np.float64) + 1j * np.asarray(d["imag"], dtype=np.float64)
    img = img.T  # 转回 MATLAB 原始方向
    r0, c0 = 256, 444
    return np.asarray(img[r0:r0 + SCENE_N, c0:c0 + SCENE_N], dtype=np.complex128)


def infer_support(img, thr=0.05):
    """从 B1 的 2D 频谱实测推断带限矩形支撑（fftshift 域的行/列边界）。"""
    spec = np.fft.fftshift(np.fft.fft2(img))
    amp = np.abs(spec)
    row = amp.max(axis=1) / amp.max()
    col = amp.max(axis=0) / amp.max()
    ri = np.where(row > thr)[0]
    ci = np.where(col > thr)[0]
    if ri.size < 4 or ci.size < 4:
        raise RuntimeError("无法从 B1 推断频谱支撑，请检查 sim_multi.mat")
    return int(ri[0]), int(ri[-1]), int(ci[0]), int(ci[-1])


def make_scene(support, rng):
    """生成一个独立仿真多点目标场景（带限 PSF + 随机目标布局 + 轻杂波）。"""
    n = SCENE_N
    fr = np.fft.fftshift(np.fft.fftfreq(n))
    fa = np.fft.fftshift(np.fft.fftfreq(n))
    FR, FA = np.meshgrid(fr, fa, indexing="ij")
    r_lo, r_hi, c_lo, c_hi = support
    mask = np.zeros((n, n), dtype=bool)
    mask[r_lo:r_hi + 1, c_lo:c_hi + 1] = True

    spec = np.zeros((n, n), dtype=np.complex128)
    targets = []
    # 每个 256x256 象限至少 2 个目标，保证切出的 4 个窗口都有强散射体
    for qr in (0, 1):
        for qa in (0, 1):
            for _ in range(2):
                r0 = int(rng.integers(qr * BLK + 24, (qr + 1) * BLK - 24))
                a0 = int(rng.integers(qa * BLK + 24, (qa + 1) * BLK - 24))
                amp = 0.6 + 0.8 * rng.random()
                phase = rng.uniform(0, 2 * np.pi)
                targets.append((r0, a0, amp, phase))
    # 另加 4 个全图随机目标，增加布局多样性
    for _ in range(4):
        r0 = int(rng.integers(16, n - 16))
        a0 = int(rng.integers(16, n - 16))
        targets.append((r0, a0, 0.3 + 0.5 * rng.random(), rng.uniform(0, 2 * np.pi)))

    for r0, a0, amp, phase in targets:
        spec += amp * np.exp(1j * phase) * np.exp(-1j * 2 * np.pi * (FR * r0 + FA * a0))
    spec *= mask
    scene = np.fft.ifft2(np.fft.ifftshift(spec))
    sigma = 0.01 * np.std(np.abs(scene))
    scene = scene + sigma * (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
    return scene


def azimuth_u(na):
    """与 week3_autofocus.m::azimuth_u 一致：2*fftfreq(Na) ∈ [-1,1)。"""
    return 2.0 * np.fft.fftfreq(na)


def make_quad(u, a2):
    return a2 * u ** 2


def make_rand(u, width_bins, rms, rng):
    """与 bandlimited_random 一致：白噪声经高斯平滑后归一到 RMS。"""
    g = rng.standard_normal(len(u))
    n = max(1, int(round(width_bins)))
    t = np.arange(-(n - 1), n)
    ker = np.exp(-(t ** 2) / (2 * (max(n, 2) / 2) ** 2))
    ker = ker / ker.sum()
    gc = np.convolve(g, ker, mode="same")
    gc = gc - gc.mean()
    return rms * gc / (np.sqrt(np.mean(gc ** 2)) + 1e-12)


def inject(ref, phi):
    """与 week3_autofocus.m 的 def = apply_phase(ref, -phi) 一致。"""
    spec = np.fft.fft(ref, axis=1)
    return np.fft.ifft(spec * np.exp(-1j * phi)[None, :], axis=1)


def write_mat73(path, ref, defocus, phi):
    """按 MATLAB v7.3 复数格式写 .mat，键与原 24 对保持一致。

    方向约定：这里【不做转置】，h5py/scipy 读回即为 (Nr=距离, Na=方位)，
    与 Python 训练侧一致（误差 phi 加在 axis=1 方位上）。
    历史 24 对真实景样本（MATLAB v7.3 写出，h5py 读回原本是转置版）已于
    2026-12-03 由 fix_af_real_samples.py 就地重写为同一朝向，全部 120 对现在
    都满足 def = ifft(fft(ref, axis=1) * exp(-1j*phi), axis=1)，可混读评估。
    （用 MATLAB load 新样本时仍会看到转置，因为 MATLAB 列优先，纯查看无碍。）
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        cplx = np.dtype([("real", "<f4"), ("imag", "<f4")])
        for name, arr in (("reference", ref), ("defocus", defocus)):
            d = np.empty(arr.shape, dtype=cplx)
            d["real"] = arr.real.astype("<f4")
            d["imag"] = arr.imag.astype("<f4")
            ds = f.create_dataset(name, data=d)
            ds.attrs["MATLAB_class"] = np.bytes_(b"single")
        ds = f.create_dataset("phi", data=np.asarray(phi, "<f8").reshape(-1, 1))
        ds.attrs["MATLAB_class"] = np.bytes_(b"double")


def read_existing_index():
    """兼容旧格式索引，用于迁移时保留真实景样本的误差元数据。"""
    out = {}
    if not INDEX_CSV.exists():
        return out
    with open(INDEX_CSV, "r", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if r.get("file"):
                out[r["file"]] = r
    return out


def read_split():
    with open(SPLIT_JSON, "r", encoding="utf-8") as f:
        doc = json.load(f)
    mapping = {}
    for split, ids in doc["splits"].items():
        for sid in ids:
            mapping[sid] = split
    return mapping


def generate(n_scenes):
    if not SPLIT_JSON.exists():
        raise SystemExit(f"缺少 {SPLIT_JSON}，请先运行 scripts/make_scene_split.py")
    if not SIM_MAT.exists():
        raise SystemExit(f"缺少 {SIM_MAT}")

    split_of = read_split()
    b1 = load_b1()
    support = infer_support(b1)
    print(f"[1/4] B1 底图 {b1.shape}，实测频谱支撑 "
          f"range[{support[0]}:{support[1]}] az[{support[2]}:{support[3]}]")

    scene_ids = [f"{SCENE_PREFIX}{i:04d}" for i in range(1, n_scenes + 1)]
    missing = [s for s in scene_ids if s not in split_of]
    if missing:
        raise SystemExit(f"以下合成场景未登记到 scene_split.json：{missing[:5]} ... "
                         f"请先在 scene_inventory.csv 追加并重跑 make_scene_split.py")

    rng = np.random.default_rng(SEED)
    rows = []
    counts = {"train": 0, "val": 0}
    for sid in scene_ids:
        split = split_of[sid]
        if split == "test":
            raise SystemExit(f"合成场景 {sid} 被分到 test，训练样本会不足；请检查 inventory 的显式分配")
        scene = make_scene(support, rng)
        for wr, wa in ((0, 0), (0, BLK), (BLK, 0), (BLK, BLK)):
            ref = scene[wr:wr + BLK, wa:wa + BLK].copy()
            ref = ref - ref.mean()  # 去直流，与 MATLAB 一致
            u = azimuth_u(BLK)
            for e in (1, 2):
                if e == 1:
                    a2 = 4 + 10 * rng.random()
                    phi = make_quad(u, a2)
                    etype = "quad"
                else:
                    rms = 0.4 + 0.8 * rng.random()
                    w = 2 + 10 * rng.random()
                    phi = make_rand(u, w, rms, rng)
                    etype = "rand"
                defocus = inject(ref, phi)
                fn = f"af_sim_{sid[-4:]}_w{wr // BLK}{wa // BLK}_e{e}.mat"
                rel = Path(split) / fn
                write_mat73(SAMP_DIR / rel, ref, defocus, phi)
                rows.append({
                    "scene_id": sid, "split": split, "file": fn,
                    "relpath": rel.as_posix(), "source": "simulated_b1",
                    "error_type": etype, "phase_rms_rad": f"{np.sqrt(np.mean(phi ** 2)):.4f}",
                    "row0": wr, "col0": wa, "size": BLK,
                })
                counts[split] += 1
    print(f"[2/4] 生成仿真样本 {len(rows)} 对（train={counts['train']} val={counts['val']}）"
          f"，场景 {len(scene_ids)} 个")

    # 真实景 24 对 -> samples/test/，只做定性评估
    test_dir = SAMP_DIR / "test"
    test_dir.mkdir(parents=True, exist_ok=True)
    old = read_existing_index()
    for src in sorted(SAMP_DIR.glob("af_pair_*.mat")):
        dst = test_dir / src.name
        if not dst.exists():
            shutil.move(str(src), str(dst))
    # 历史 24 对由 MATLAB v7.3 写出，h5py 读回是转置版（方位落到 axis 0）。
    # 统一归一化到 axis 1，与仿真样本同构，避免 test 的散焦方向与训练相反。
    # 幂等：已是正确朝向的文件会被跳过。
    normalize_dir(test_dir, backup_dir=None, verbose=False)
    real_rows = []
    for p in sorted(test_dir.glob("af_pair_*.mat")):
        r = old.get(p.name, {})
        real_rows.append({
            "scene_id": REAL_SCENE_ID, "split": "test", "file": p.name,
            "relpath": Path("test").joinpath(p.name).as_posix(), "source": "real_slc",
            "error_type": r.get("error_type", ""),
            "phase_rms_rad": r.get("phase_rms_rad", ""),
            "row0": r.get("row0", ""), "col0": r.get("col0", ""),
            "size": r.get("size", BLK),
        })
    print(f"[3/4] 真实景样本归入 test：{len(real_rows)} 对（不参与训练）")

    rows.extend(real_rows)
    with open(INDEX_CSV, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"[4/4] 索引已写 {INDEX_CSV}（共 {len(rows)} 行）")
    return check()


def check():
    """核对索引与 scene_split.json 一致、train/val 无真实景、test 仅真实景。"""
    if not INDEX_CSV.exists():
        raise SystemExit("缺少 dataset_index.csv")
    split_of = read_split()
    with open(INDEX_CSV, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    errors = []
    counts = {"train": 0, "val": 0, "test": 0}
    for r in rows:
        sid, split = r["scene_id"], r["split"]
        if sid not in split_of:
            errors.append(f"{r['file']}: scene_id {sid} 未登记")
        elif split_of[sid] != split:
            errors.append(f"{r['file']}: split={split} 与划分文件 {split_of[sid]} 冲突")
        if split in ("train", "val") and r["source"] != "simulated_b1":
            errors.append(f"{r['file']}: 训练/验证集出现非仿真样本 {sid}")
        if split == "test" and sid != REAL_SCENE_ID:
            errors.append(f"{r['file']}: test 集出现非真实景 {sid}")
        p = SAMP_DIR / r["relpath"]
        if not p.exists():
            errors.append(f"{r['file']}: 文件缺失 {p}")
        counts[split] = counts.get(split, 0) + 1

    # 朝向一致性：全部样本必须是「方位=axis 1、phi 沿 axis 1」，否则第 4 周混读评估时
    # test 的散焦方向会与训练相反（历史 24 对曾是 MATLAB 转置版，已归一化）。
    for r in rows:
        p = SAMP_DIR / r["relpath"]
        if not p.exists():
            continue
        ok, msg = check_file(p)
        if not ok:
            errors.append(f"{r['file']}: 朝向/自洽性不符 {msg}")

    print(f"\n[check] train={counts['train']} val={counts['val']} test={counts['test']}")
    if errors:
        print("[check] FAIL：")
        for e in errors[:20]:
            print("   -", e)
        return 1
    print("[check] PASS：索引与 scene_split.json 一致；train/val 全为仿真样本；"
          "test 仅含真实景；无跨集泄漏；120 对朝向统一（方位=axis 1）且 ref/def/phi 自洽。")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scenes", type=int, default=12, help="仿真场景数（需已在 inventory 登记）")
    ap.add_argument("--check", action="store_true", help="只校验现有索引，不重新生成")
    args = ap.parse_args()
    if args.check:
        sys.exit(check())
    sys.exit(generate(args.scenes))


if __name__ == "__main__":
    main()
