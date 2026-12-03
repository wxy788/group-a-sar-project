#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
fix_af_real_samples.py —— 修正历史 24 对真实景自聚焦样本的读入朝向

问题
----
`samples/test/af_pair_*.mat` 是 2026-11-07 由 MATLAB 以 v7.3(HDF5) 写出，
MATLAB 按列优先存，h5py/scipy 读回的是【转置】矩阵。256x256 方阵看不出形状
差异，但内容确实转了：与原始 SLC 窗口比对，转置后相对误差 3.9e-9、
不转置 1.4e+00。后果是「方位向」在 Python 侧落到 axis 0，而 96 个由
`scripts/make_af_samples.py` 写出的仿真样本方位向在 axis 1 —— 同一 dataloader
混读时，test 的散焦方向与训练相反，评估会被系统性低估。

做法
----
1) 判定相位只作用在哪根轴（|F(def)/F(ref)| 的标准差最小者即纯相位轴）；
2) 把 reference/defocus 转回 MATLAB 原始朝向 (Nr=距离, Na=方位)；
3) 校验 `def == ifft(fft(ref, axis=1) * exp(-1j*phi), axis=1)`；
4) 按仿真样本同一写法重写（compound single real/imag + phi(Na,1)），
   并保留 r0/c0/cs 等溯源元数据。

phi 本身不用改：它按下标对应方位频点，重写后沿 axis 1 广播即为原语义。

用法
----
    python scripts/fix_af_real_samples.py --dry-run    # 只报告，不落盘
    python scripts/fix_af_real_samples.py             # 就地修正（自动备份）

幂等：已是正确朝向（相位在 axis 1）的文件会被跳过。
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SAMP_DIR = ROOT / "data" / "processed" / "autofocus" / "samples"
BACKUP_DIR = ROOT / "data" / "processed" / "autofocus" / "_legacy_matlab_orientation"
CPLX = np.dtype([("real", "<f4"), ("imag", "<f4")])


def read_cplx(f: h5py.File, name: str) -> np.ndarray:
    """读 MATLAB v7.3 的复数数组（compound real/imag 或 group 两种写法都兼容）。"""
    d = f[name]
    if isinstance(d, h5py.Group):          # 少数版本存成 group
        re, im = np.asarray(d["real"], np.float64), np.asarray(d["imag"], np.float64)
    else:
        re, im = np.asarray(d["real"], np.float64), np.asarray(d["imag"], np.float64)
    return re + 1j * im


def phase_axis(ref: np.ndarray, de: np.ndarray) -> tuple[int, float, float]:
    """返回 (纯相位轴, axis0 的 |R| 标准差, axis1 的 |R| 标准差)。

    def 是 ref 在某一根轴上乘 exp(j*theta) 得到的，则 |F(def)/F(ref)| 在该轴上
    恒为 1；另一根轴上则是两个不相关谱的比值，起伏很大。
    """
    std = []
    for ax in (0, 1):
        Fr = np.fft.fft(ref, axis=ax)
        Fd = np.fft.fft(de, axis=ax)
        std.append(float(np.abs(Fd / Fr).std()))
    return (0 if std[0] < std[1] else 1), std[0], std[1]


def rel_err(rec: np.ndarray, ref_arr: np.ndarray) -> float:
    return float(np.linalg.norm(rec - ref_arr) / np.linalg.norm(ref_arr))


def read_meta(f: h5py.File) -> dict:
    """抓取溯源元数据（有则保留，无则不写）。"""
    meta: dict = {}
    for k in ("r0", "c0"):
        if k in f:
            meta[k] = np.asarray(f[k][()], dtype=np.float64).reshape(1, 1)
    if "cs" in f and isinstance(f["cs"], h5py.Group):
        cs = f["cs"]
        out = {}
        if "type" in cs:
            out["type"] = np.asarray(cs["type"][()], dtype=np.uint16)
        if "p" in cs and "a2" in cs["p"]:
            out["a2"] = np.asarray(cs["p"]["a2"][()], dtype=np.float64).reshape(1, 1)
        if out:
            meta["cs"] = out
    return meta


def write_mat73(path: Path, ref: np.ndarray, de: np.ndarray, phi: np.ndarray, meta: dict) -> None:
    """与 scripts/make_af_samples.py::write_mat73 同一写法的 MATLAB v7.3。

    不做转置：h5py 读回即 (Nr=距离, Na=方位)，phi 沿 axis 1 广播。
    """
    tmp = path.with_suffix(".tmp")
    with h5py.File(tmp, "w") as f:
        for name, arr in (("reference", ref), ("defocus", de)):
            d = np.empty(arr.shape, dtype=CPLX)
            d["real"] = arr.real.astype("<f4")
            d["imag"] = arr.imag.astype("<f4")
            ds = f.create_dataset(name, data=d)
            ds.attrs["MATLAB_class"] = np.bytes_(b"single")
        ds = f.create_dataset("phi", data=np.asarray(phi, "<f8").reshape(-1, 1))
        ds.attrs["MATLAB_class"] = np.bytes_(b"double")
        for k, v in meta.items():
            if k == "cs":
                g = f.create_group("cs")
                g.create_dataset("type", data=v["type"])
                if "a2" in v:
                    g.create_group("p").create_dataset("a2", data=v["a2"])
            else:
                f.create_dataset(k, data=v)
        f.attrs["af_orientation"] = np.bytes_(
            b"row=range, col=azimuth; phi applied along axis=1 (normalized 2026-12-03)")
    tmp.replace(path)


def normalize_file(path: Path, backup_dir: Path | None, dry_run: bool = False) -> dict:
    """修正单个样本；返回处理报告。"""
    with h5py.File(path, "r") as f:
        ref = read_cplx(f, "reference")
        de = read_cplx(f, "defocus")
        phi = np.asarray(f["phi"][()], dtype=np.float64).ravel()
        meta = read_meta(f)

    ax, s0, s1 = phase_axis(ref, de)
    rec_note = {"file": path.name, "axis_before": ax, "std0": s0, "std1": s1}

    if ax == 1:
        # 已正确：仍校验一次可逆性，避免「朝向对但 phi 对不上」
        rec = np.fft.ifft(np.fft.fft(ref, axis=1) * np.exp(-1j * phi)[None, :], axis=1)
        e = rel_err(rec, de)
        rec_note.update(action="skip", err=e, ok=e < 1e-4)
        return rec_note

    # 转置回 MATLAB 原始朝向：axis0(方位) -> axis1(方位)
    ref_t, de_t = ref.T, de.T
    rec = np.fft.ifft(np.fft.fft(ref_t, axis=1) * np.exp(-1j * phi)[None, :], axis=1)
    e = rel_err(rec, de_t)
    rec_note.update(action="transpose", err=e, ok=e < 1e-4)
    if e >= 1e-4:
        rec_note["action"] = "fail"
        return rec_note
    if dry_run:
        return rec_note
    if backup_dir is not None:
        backup_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, backup_dir / path.name)
    write_mat73(path, ref_t, de_t, phi, meta)
    return rec_note


def normalize_dir(directory: Path, backup_dir: Path | None = BACKUP_DIR,
                  dry_run: bool = False, verbose: bool = True) -> int:
    """批处理目录下所有 af_pair_*.mat；返回失败数。"""
    files = sorted(directory.glob("af_pair_*.mat"))
    if not files:
        print(f"[fix] {directory} 无 af_pair_*.mat")
        return 0
    bad = 0
    for p in files:
        r = normalize_file(p, backup_dir, dry_run)
        if verbose:
            flag = "OK " if r["ok"] else "BAD"
            print(f"  [{flag}] {r['file']:<22} 轴前={r['axis_before']} "
                  f"动作={r['action']:<9} 复算误差={r['err']:.2e}")
        if not r["ok"] or r["action"] == "fail":
            bad += 1
    return bad


def check_file(path: Path, tol: float = 1e-4) -> tuple[bool, str]:
    """只读校验：朝向是否已归一化（相位在 axis 1），且 ref/def/phi 自洽。"""
    with h5py.File(path, "r") as f:
        ref = read_cplx(f, "reference")
        de = read_cplx(f, "defocus")
        phi = np.asarray(f["phi"][()], dtype=np.float64).ravel()
    ax, _, _ = phase_axis(ref, de)
    rec = np.fft.ifft(np.fft.fft(ref, axis=1) * np.exp(-1j * phi)[None, :], axis=1)
    e = rel_err(rec, de)
    ok = (ax == 1) and (e < tol)
    msg = f"相位轴={ax} 复算误差={e:.2e}"
    if ax != 1:
        msg += "（方位在 axis 0，需运行 fix_af_real_samples.py）"
    return ok, msg


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, default=SAMP_DIR / "test",
                    help="待修目录（默认 samples/test）")
    ap.add_argument("--backup-dir", type=Path, default=BACKUP_DIR,
                    help="原文件备份目录（默认 data/processed/autofocus/_legacy_matlab_orientation）")
    ap.add_argument("--no-backup", action="store_true", help="不备份（不建议）")
    ap.add_argument("--dry-run", action="store_true", help="只报告不落盘")
    args = ap.parse_args()

    if not args.dir.exists():
        raise SystemExit(f"目录不存在：{args.dir}")
    n = len(list(args.dir.glob("af_pair_*.mat")))
    print(f"[fix] 待检 {n} 个文件：{args.dir}")
    bad = normalize_dir(args.dir, None if args.no_backup else args.backup_dir, args.dry_run)
    if args.dry_run:
        print("[fix] dry-run，未写盘")
        sys.exit(0 if bad == 0 else 1)
    print(f"[fix] 完成，失败 {bad} 个"
          + ("" if args.no_backup else f"；原始文件备份在 {args.backup_dir}"))
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
