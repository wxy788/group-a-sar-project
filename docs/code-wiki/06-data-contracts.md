# 06 · 数据与产物契约

> 本文定义「输入是什么、中间产物长什么样、网络吃什么样的张量、指标怎么算」。
> 跨语言（MATLAB ↔ Python）与跨模块对接时以本文为准。

---

## 1. 输入产品

| 产品 | 路径 | 关键属性 |
|---|---|---|
| Level-0 RAW | `data/raw/S1A_S2_RAW__0SDV_20250303T140022_..._7DD0/*SAFE/s1a-s2-raw-s-{vv,vh}-*.dat` | SM 模式，SDV（VV+VH） |
| Level-1 SLC | `data/raw/S1A_S2_SLC__1SDV_20250303T140022_..._5C22.SAFE/` | 39297 × 20104，complex64 ≈ 6.3 GB |
| 解码 venv | `data/raw/Sentinel-L0条带/.venv` | Python 3.12 + sentinel1decoder 2.1.0 |

**场景标识**：`S1A_20250303T140022_072E7E`（Sentinel-1A，2025-03-03 14:00:22 UTC，
相对轨道 058141，绝对轨道 072E7E）。

> 原始产品与 venv 均被 `.gitignore` 排除，不入库。

---

## 2. 中间产物总表

| 目录 | 内容 | 生成者 |
|---|---|---|
| `data/processed/level0/` | `level0_*_raw.mat`、`*_corrected.mat`、`*_params.json`、`roi/` | `read_level0.m` |
| `data/processed/slc/` | `slc_<POL>_<H>x<W>.npy|.mat`、`_params.json`、`_preview.png`、`roi/` | `read_slc.py` |
| `data/processed/simulation/` | `sim_single.mat`、`sim_multi.mat` | `week3_imaging.m` |
| `data/processed/real_focused.mat` | 真实 L0 聚焦复数图 | `week3_imaging.m` |
| `data/processed/real_focused_report.json` | 聚焦参数与锐度 | `week3_imaging.m` |
| `data/processed/autofocus/cases/` | `af_case_E*.mat` | `week3_autofocus.m` |
| `data/processed/autofocus/samples/train/`、`val/` | `af_sim_*.mat`（96 对 256×256，纯仿真） | `scripts/make_af_samples.py` |
| `data/processed/autofocus/samples/test/` | `af_pair_*.mat`（24 对真实景，仅定性评估） | 历史迁移 |
| `data/processed/autofocus/dataset_index.csv` | 样本索引（含 `scene_id`/`split`/`source`） | `scripts/make_af_samples.py` |
| `data/splits/scene_inventory.csv` | 场景登记表 | 人工维护 |
| `data/splits/scene_split.json` | 权威划分 | `make_scene_split.py` |
| `data/splits/verify_report_<net>.json` | 契约核验报告 | `verify_io_and_split.py` |

---

## 3. MAT / NPY 变量契约

### 3.1 `level0_*_raw.mat`（解码输出）

| 变量 | 形状 / 类型 | 含义 |
|---|---|---|
| `iq` | `(Na, Nr)` complex single | 仪器 I/Q；非 ECHO/缺包行为全零 |
| `timeline.time_relative_s` | `(Na,1)` double | 逐 PRI 相对时间 |
| `timeline.echo_mask` | `(Na,1)` logical | 是否有效 ECHO 行 |
| `timeline.echo_num_samples` | `(Na,1)` int | 每行原始复采样数（SWST 对齐前） |
| `radar.fc` / `radar.lambda` | scalar | 载频 5.405 GHz / 波长 |
| `radar.prf_hz` / `radar.pri_s` | scalar | 脉冲重复频率 / 周期 |
| `radar.range_sample_rate_hz` | scalar | 距离采样率 |
| `radar.swst_s` / `radar.swl_s` | scalar | 采样窗起始/长度 |
| `orbit.pulse_position_ecef_m` | `(Na,3)` double | 逐 PRI 卫星位置 |
| `orbit.pulse_velocity_ecef_mps` | `(Na,3)` double | 逐 PRI 卫星速度 |
| `info.geometry.*` | struct | `doppler_geo_parameter` 之后才有 |

> 宽度取整段 measurement 最长 ECHO，短行右补零；`echo_mask` 用于剔除零行。

### 3.2 `*_corrected.mat`（成像输入）

在原始解码基础上做 IQ 校正 + SWST 对齐。**关键约定：距离向已完成压缩**
（距离谱相位线性、二次调频率 Kr≈0），因此 `week3_imaging.m` 不再做距离压缩。

### 3.3 SLC 产物

| 文件 | 内容 |
|---|---|
| `slc_<POL>_<H>x<W>.npy` | `complex64 (H,W)`，原始 DN（`calibrate=False` 时） |
| `slc_<POL>_<H>x<W>.mat` | 同名变量，MAT v7.3 |
| `..._params.json` | fc/λ/PRF/像素间距/采样率/入射角/航向/UTC + 17 个轨道状态向量 |
| `..._preview.png` | 幅度 dB 拉伸预览 |
| `roi/roi_k.npy` | 第 k 个 ROI 复数块 |

**定标语义**：`calibrate=True` 时按 `DN·sqrt(LUT/|dn|²)` 得复数，其模方 ≈
gamma0 / sigma0 / beta0（由 `cal_type` 决定）。自聚焦/旁瓣任务用原始 DN 即可。

### 3.4 仿真点目标

`sim_single.mat` / `sim_multi.mat` 含仿真回波与真值坐标；用于 T3 的 PSF 验证：
PSLR、ISLR、−3dB 宽度、峰值定位误差。理论宽度：

```
距离向 0.886 · fs / B
方位向 0.886 · prf / βa
```

### 3.5 自聚焦案例 `af_case_E*.mat`

| 变量类别 | 内容 |
|---|---|
| 图像 | 参考（ref）/ 散焦（def）/ MEAF（meaf）/ PGA（pga）复数图 |
| 相位 | φ 真值、φ̂_MEAF、φ̂_PGA |
| 元信息 | 案例 ID、底图 B1/B2/B3、误差类型、φ RMS |

### 3.6 自聚焦网络样本（2026-12-02 起）

| 项 | 形状 | 说明 |
|---|---|---|
| 散焦输入 | `256 × 256` complex | 键 `defocus`，网络输入来源 |
| 参考图像 | `256 × 256` complex | 键 `reference`，仅用于评估，不参与无监督损失 |
| 相位真值 | `256 × 1` double | 键 `phi` |
| train / val | 96 对 | `samples/train/`、`val/af_sim_*.mat`；纯仿真 B1 同源，12 个独立 `scene_id` |
| test | 24 对 | `samples/test/af_pair_*.mat`；唯一真实景，**只做定性评估，不参与训练** |
| 索引 | CSV | `dataset_index.csv` 含 `scene_id`/`split`/`source`，与 `scene_split.json` 逐行核对 |

### 3.7 `real_focused_report.json`（实测）

```json
{
  "fdc_hz": -28.1977406,
  "point_sharpness_focus_over_defocus": 1.1587386654474889,
  "image_shape": [1500, 24406]
}
```

### 3.8 `autofocus_week3_report.json`（实测）

| 字段 | 值 |
|---|---|
| `n_nonzero_cases` | 8 |
| `n_nrmse_improved_meaf` | 7 |
| `n_nrmse_improved_pga` | 3 |
| `acceptance_main` / `acceptance_zero` / `acceptance_unseen` | 全部 `true` |
| `mean_time_meaf_s` / `mean_time_pga_s` | 28.56 / 0.064 |
| `block_size` | `[512, 512]` |

---

## 4. 数据集划分契约

### 4.1 登记表 `scene_inventory.csv`

一行一个 scene，关键列：

| 列 | 说明 |
|---|---|
| `scene_id` | 唯一场景标识（如 `S1A_20250303T140022_072E7E`） |
| `satellite` / `mode` / `product_type` | 卫星 / SM / `RAW;SLC` |
| `polarizations` | `VV;VH` |
| `source` | 数据来源（ASF） |
| `status` | `available` / … |
| `assigned_split` | `train` / `val` / `test`（留空则由哈希决定） |

### 4.2 划分文件 `scene_split.json`

```json
{
  "ratio": [70, 15, 15],
  "seed": 2020,
  "train": [],
  "val": [],
  "test": ["S1A_20250303T140022_072E7E"]
}
```

### 4.3 规则

1. **最小单元是 scene**，同景样本不得跨集；
2. `assigned_split` 显式值优先；
3. 留空项用 `sha256(seed:scene_id)` 分桶，可复现；
4. **append-only**：新增场景不改动旧分配；
5. 当前仅 1 景 → `train`/`val` 为空属正常。

---

## 5. 网络输入契约

### 5.1 PAFnet（自聚焦，无监督）

| 项 | 契约 |
|---|---|
| 输入张量 | `(N, 256, 256, 2)`，实部/虚部双通道 |
| 输出张量 | `(N, 256, 256, 2)`，形状守恒 |
| 估计系数 `ca` | `(N, Ma)`，`Ma = len(Mas)`，默认 `[[2,3]]` → `(N,2)` |
| 数据文件 | `*_Defocused_Vr(...)_8000x256x256.h5`，键 `SI`（复数）、`ca`、`cr` |
| 损失 | 最小图像熵（Entropy），**无成对标签** |
| `ca` 用途 | 仅评估/可视化，不进损失 |
| 真实数据 | 无 `ca` 真值，改用熵/对比度 |

### 5.2 SVNN（旁瓣抑制，监督）

| 项 | 契约 |
|---|---|
| `sample` | 长度 512 的 1D 幅度剖面（带旁瓣） |
| `gt` | 长度 512 的干净剖面 |
| 数据布局 | `data/train/sample/*.mat` + `data/train/gt/*.mat`（val 同理） |
| 张量 | `(B, 1, L)`，1D 卷积，输入输出等长 |
| 推理 | 复数按 512 分块，实/虚分别过网后合成 |
| 损失 | `ErrorLoss + β·StrucLoss + γ·SupprLoss`（α=0.10, β=0.70, γ=0.70） |
| 语义校验 | `sample` 旁瓣能量 > `gt` 旁瓣能量 |

---

## 6. 指标口径

| 指标 | 定义 / 用法 | 适用 |
|---|---|---|
| 幅度 NRMSE | `‖ |ref| − |img| ‖ / ‖ |ref| ‖` | 仿真（有真值） |
| 图像熵 | 幅度归一化后的 Shannon 熵 | 真实数据 |
| 对比度 | 幅度标准差 / 均值 | 真实数据 |
| PSLR | 峰值旁瓣比（dB） | 点目标 PSF / 旁瓣抑制 |
| ISLR | 积分旁瓣比（dB） | 点目标 PSF / 旁瓣抑制 |
| −3dB 主瓣宽度 | 半功率宽度（采样数） | 聚焦质量 |
| 峰值定位误差 | 与真值坐标的像素差（≤1 px 达标） | 仿真点目标 |
| φ 残差 RMS | 估计相位与真值相位差（带内） | 自聚焦 |
| 局部锐度比 | 聚焦 / 散焦 的局部锐度 | 真实数据（无真值） |

> 成像与自聚焦使用**同一套** `image_entropy` / `image_contrast` / 主瓣宽度实现，保证可比。

---

## 7. 命名与存放规则

| 规则 | 说明 |
|---|---|
| 复数结果 | 自聚焦样本 `.mat`（MAT v7.3）；旁瓣 V0.1 `.mat`（scipy v5，键 `input`/`sva`/`hann`，complex64，MATLAB `load` 直读）或 `.npy`（complex64） |
| 预览图 | `.png`，落 `results/figures/` |
| 指标 | `.csv`，落 `results/metrics/` 或 `results/figures/`（`metrics_validation.csv`） |
| 参数/处理链 | `.json`，与产物同目录、同名前缀 |
| MATLAB↔Python 核对 | `results/metrics/sidelobe_matlab_crosscheck.json`（`sva_selftest.m` 实跑后生成） |
| 运行日志 | `*_run_diary.txt`，与脚本同目录 |
| 权重 | `models/`；`*.pt|*.pth|*.ckpt` 被忽略 |
| 原始产品 | 只读，**绝不写回 SAFE** |
| 划分清单 | 小文件入库；样本与图像产物不入库 |

---

## 8. 对接检查清单

新增一个模块接入前，逐项确认：

- [ ] 输入来自 `data/processed/` 的已落盘产物，不直接读 SAFE；
- [ ] 复数类型为 `complex64`（Python）或 `complex single`（MATLAB）；
- [ ] 方位向 = 列方向（与 PAFnet / 自聚焦脚本一致）；
- [x] 训练样本记录了 `scene_id`，并按 `scene_split.json` 落集（2026-12-02 已落地，`make_af_samples.py --check` 验证）；
- [ ] 输出遵守 §7 的命名与目录规则；
- [ ] 指标使用 §6 的统一口径；
- [ ] 运行环境与 §04 的矩阵一致（尤其 PAFnet 用 3.11）。
