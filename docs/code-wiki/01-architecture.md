# 01 · 整体架构

## 1. 设计目标与边界

| 维度 | 约束 |
|---|---|
| 数据范围 | 只处理 **Sentinel-1 SM（Stripmap）** 产品；L0 RAW 与 L1 SLC 两条输入线 |
| 算法范围 | 传统基线（RD 成像、MEAF、PGA、SVA）与深度网络（PAFnet、SVNN）并行可比较 |
| 运行形态 | 命令行脚本为主，最终封装为 Streamlit 界面（规划中） |
| 数据规模 | 整景 L0 单极化 ≈ 10.27 GiB；整景 SLC ≈ 6.3 GB，必须支持**分块/磁盘模式** |
| 环境隔离 | 三条 Python 线各自独立 venv，互不污染（版本要求不同） |

**不在范围内**：干涉/极化处理、DEM 精确定位、多景拼接、工程化部署。

---

## 2. 分层架构

```
┌──────────────────────────────────────────────────────────────────────┐
│ 应用层（规划）                                                        │
│   src/gui/            Streamlit 页面：入口选择 → 参数设置 → 运行 → 导出   │
└───────────────────────────────┬──────────────────────────────────────┘
                                │ (计划) MATLAB Engine for Python
┌───────────────────────────────▼──────────────────────────────────────┐
│ 编排 / 适配层                                                         │
│   src/imaging/run_week3_engine.py      连共享 MATLAB 会话跑成像           │
│   src/autofocus/run_autofocus_engine.py 连共享 MATLAB 会话跑自聚焦         │
│   src/imaging/read_slc.py (CLI)        Python 侧数据入口                 │
│   src/imaging/read_level0.m  (MATLAB)  MATLAB 侧数据入口                 │
└───────────────────────────────┬──────────────────────────────────────┘
┌───────────────────────────────▼──────────────────────────────────────┐
│ 算法层                                                                │
│  ┌─────────────────┐ ┌──────────────────┐ ┌───────────────────────┐  │
│  │ MATLAB 传统基线  │ │ Python 深度学习   │ │ 第三方官方实现         │  │
│  │ week3_imaging.m │ │ （第 4 周起）      │ │ third_party/PAFnet    │  │
│  │ week3_autofocus │ │ src/sidelobe/     │ │ third_party/SVNN      │  │
│  │ + toolkit .m    │ │ src/autofocus/    │ │ + 本地适配脚本         │  │
│  └─────────────────┘ └──────────────────┘ └───────────────────────┘  │
│  注：src/sidelobe/ 同时提供 Python 实验链（sva.py 等）与 MATLAB 函数集      │
│      （sva_1d/2d/oversampled.m），后者经 MATLAB Engine 供第 8 周 GUI 调用  │
└───────────────────────────────┬──────────────────────────────────────┘
┌───────────────────────────────▼──────────────────────────────────────┐
│ 数据 / 契约层                                                         │
│   data/raw/        原始产品（L0 RAW SAFE、L1 SLC SAFE）               │
│   data/processed/  解码块 .mat、SLC 块 .npy、聚焦图、自聚焦样本         │
│   data/splits/     scene_inventory.csv → scene_split.json（权威划分）  │
│   results/         图（PNG）与指标（CSV）                              │
│   models/          权重与配置                                          │
└──────────────────────────────────────────────────────────────────────┘
```

**分层要点**：算法层不直接读原始 SAFE，一律通过数据入口（`read_level0.m` / `read_slc.py`）
落成 `data/processed/` 的 MAT/NPY 再消费；这样 MATLAB 与 Python 两侧可以互换消费同一份中间产物。

---

## 3. 三条主数据流

### 3.1 Level-0 RAW → 聚焦图像（成像线）

```
RAW *.dat (SAFE)
  │  read_level0.m  ── system() ──▶ decode_s1_raw.py (sentinel1decoder 2.1.0)
  ▼
level0_*.mat (iq[Na×Nr] complex single, timeline, radar, orbit)
  │  IQ_correction.m         ← 可选，I/Q 幅相不平衡校正
  │  echo_SWST.m             ← 按采样窗起始时间对齐距离轴
  │  Shift_Delay_correction.m← 采样时钟漂移 / 内部时延补偿
  │  doppler_geo_parameter.m ← XML 多普勒 + 逐距离门等效速度
  ▼
level0_*_corrected.mat
  │  week3_imaging.m
  │    ├─ load_corrected()          取 fc/λ/PRF/fs/R0/V
  │    ├─ estimate_range_bandwidth 估计距离带宽 B
  │    ├─ estimate_fdc              功率加权方位谱质心
  │    ├─ make_reference           2D 频率参考函数（含 RCMC+SRC）
  │    └─ focus_with / focus_chunked
  ▼
data/processed/real_focused.mat + real_focused_report.json
results/figures/real_focused_amplitude.png
```

> 关键事实：本数据的 `corrected.mat` **已经过距离压缩**（距离谱相位线性、Kr≈0），
> 所以成像脚本**不再做距离压缩**，只做方位聚焦，并由 2D 参考函数天然完成 RCMC/SRC。
> 工具包 `Read_Data_RD.m` 是「原始线性调频回波」链路，直接套用会二次压缩出错。

### 3.2 Level-1 SLC → 复数块（数据线 / 旁瓣抑制输入）

```
SLC *.tiff (measurement)
  │  read_slc.py
  │    ├─ find_pol_files()   定位 annotation / measurement / calibration
  │    ├─ parse_annotation() 解析 fc/λ/PRF/轨道/入射角
  │    ├─ SlcTiff.read_block() 按行 strip 读 int16 I/Q 交织 → complex64
  │    ├─ apply_calibration()（可选）ESA 比值法定标
  │    └─ extract_rois()
  ▼
data/processed/slc/slc_<POL>_<H>x<W>.npy / .mat
                          ..._params.json / ..._preview.png / roi/roi_k.npy
```

整景 39297×20104 不必载入内存；`read_block(row0,row1,col0,col1)` 只解压所需 strip。

### 3.3 散焦注入 → 自聚焦基线 → 训练样本

```
底图池 build_bases()
  B1 仿真多点目标 512×512
  B2 真实 SLC 最高尖峰度块 512×512
  B3 真实 Level-0 聚焦块 512×512
        │
        │ define_cases() 定义 E0–E9（二次/单频/多频/带限随机/混合）
        ▼
make_error() → φ(f)  →  apply_phase(): D = ifft(fft(I0,[],2).*exp(+jφ))
        │
        ├─ meaf_autofocus()  基函数 + Nelder-Mead 最小化图像熵
        ├─ pga_autofocus()   强散射距离单元 + 相位梯度累积（含熵守卫）
        ▼
cases/af_case_E*.mat  +  autofocus_metrics.csv
samples/train/、val/af_sim_*.mat（96 对 256×256 纯仿真，供 PAFnet 训练/验证）
samples/test/af_pair_*.mat（24 对真实景，仅定性评估、不参与训练）
dataset_index.csv（含 scene_id/split/source，按场景落集）
```

相位误差模型是可逆的（φ 已知可精确复原），因此仿真场景用**幅度 NRMSE** 作客观指标；
真实数据无真值时退回熵/对比度/主瓣宽度。

---

## 4. 运行时拓扑

```
          ┌────────────────────────────┐
          │ GUI MATLAB (R2024a/b)      │
          │   matlab.engine.shareEngine│
          └──────────┬─────────────────┘
                     │ 共享会话（绕过 License -5201）
     ┌───────────────┴────────────────┐
     │                                │
┌────▼─────────────────┐   ┌──────────▼──────────────────┐
│ .venv (Python 3.12)  │   │ envs/pafnet (Python 3.11)   │
│ · read_slc.py        │   │ · PAFnet 训练/测试            │
│ · run_*_engine.py    │   │ · torchbox 1.1.27            │
│ · scripts/*          │   │ · torchsar 1.1.4             │
│ · SVNN 推理（规划）    │   │                              │
└──────────────────────┘   └──────────────────────────────┘
     │                                │
     └──────────┬─────────────────────┘
                │
   ┌────────────▼─────────────────────────────┐
   │ data/raw/Sentinel-L0条带/.venv (3.12)     │
   │ · sentinel1decoder 2.1.0（仅解码用）       │
   │ · 被 read_s1_raw.m 经 system() 调用        │
   └──────────────────────────────────────────┘
```

三套环境**不可合并**：`sentinel1decoder==2.1.0` 与旧版 scipy/h5py 绑定；
PAFnet 需要 torchbox/torchsar，且官方代码按 Python 3.11 验证。

---

## 5. 关键架构决策

| 决策 | 原因 | 代价 / 约束 |
|---|---|---|
| 成像用 MATLAB，网络用 Python | 助教工具包与 RD 参考实现均为 `.m`；深度学习生态在 Python | 需要跨语言桥（MATLAB Engine），产生 License 问题 |
| 用共享 GUI MATLAB 会话 | 本机沙箱直连报 `License Manager Error -5201` | 必须先手工 `matlab.engine.shareEngine`，且脚本会 `cd` 到目标目录 |
| 中间产物统一落 MAT/NPY | 两侧语言都能读；避免重复解码（整景很慢） | 磁盘占用大，产物被 `.gitignore` 排除 |
| 自聚焦误差加在方位**频谱** | 与 PAFnet 等文献一致，且模型可逆、可用 NRMSE 客观评估 | 需要 `fftshift` 语义约定（脚本内部统一） |
| 按 **scene** 划分数据集 | 块级随机划分会造成同景泄漏，测试指标虚高 | 当前只有 1 景，train/val 为空 |
| 成像不做距离压缩 | 实测 `corrected.mat` 已压缩（Kr≈0） | 该脚本不能直接用于原始 L0 回波 |
| V 取轨道速度模的**中位数** | `mean(v²)` 会得到 ≈4385 m/s，导致 Ka 偏小约 3× | 必须使用 `info.orbit.pulse_velocity_*` |
| 旁瓣抑制选 SVNN、自聚焦选 PAFnet | 见 `docs/references/` 选型笔记（效果/复现成本权衡） | 需手动安装 torchbox/torchsar |

---

## 6. 目录 → 架构角色映射

| 目录 | 架构角色 | 是否入库 |
|---|---|---|
| `src/imaging/` | 数据接入 + RD 成像 + 传统算法 | 是 |
| `src/imaging/sentinel_l0_toolkit/` | 第三方解码/成像工具包（助教提供） | 是（代码） |
| `src/autofocus/` | 自聚焦基线与样本生成 | 是 |
| `src/sidelobe/` | 经典 SVA 传统基线（Python 实验链 + MATLAB 函数集）+ 同尺度固定窗对照（V0.1）；后续 SVNN | 是 |
| `src/gui/` | Streamlit 界面（待实现） | 占位 |
| `scripts/` | 数据划分、契约核验、下载 | 是 |
| `third_party/` | 官方网络实现（PAFnet / SVNN） | 否（克隆） |
| `data/raw/` | 原始产品与解码 venv | 否 |
| `data/processed/` | 中间产物 | 否 |
| `data/splits/` | 场景登记与划分（小文件，入库） | 是 |
| `results/` | 图与指标 | 产物否，目录是 |
| `models/` | 权重与配置 | 权重否 |
| `tests/` | 复现测试（待实现） | 占位 |
