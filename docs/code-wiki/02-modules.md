# 02 · 主要模块职责

## 1. 模块总表

| # | 模块 | 职责 | 入口 | 产物 |
|---|---|---|---|---|
| 1 | imaging（数据接入） | L0 解码、SLC 分块读取、定标、ROI | `read_level0.m`、`read_slc.py` | `data/processed/level0|slc/` |
| 2 | imaging（RD 成像） | 真实 L0 聚焦、仿真点目标 PSF、指标验收 | `week3_imaging.m` | `real_focused.mat`、`metrics_validation.csv` |
| 3 | sentinel_l0_toolkit | 解码器、IQ 校正、SWST 对齐、多普勒几何、RD 参考实现 | `read_s1_raw.m` 等 | 中间 MAT |
| 4 | autofocus | 散焦注入、MEAF、PGA、指标、训练样本 | `week3_autofocus.m` | `autofocus/cases|samples/` |
| 5 | sidelobe | 经典 SVA 空变加权、固定窗同尺度对照、PSLR/ISLR/W3 指标、真实 SLC 适配 | `src/sidelobe/run_v01.py` | `results/figures/sidelobe_v01_*.png`、`results/metrics/sidelobe_v01_*` |
| 6 | gui | Streamlit 界面 | `src/gui/`（空） | 待定 |
| 7 | scripts（数据管线） | 场景划分、契约核验、数据下载 | `scripts/*.py` | `data/splits/*` |
| 8 | third_party | PAFnet / SVNN 官方实现 | `pafnet.py`、`svnn.py` 等 | 权重、日志 |
| 9 | 产物层 | 图、指标、模型 | — | `results/`、`models/` |

---

## 2. imaging · 成像与数据

### 2.1 文件清单

| 文件 | 规模 | 职责 |
|---|---|---|
| `read_slc.py` | 18 KB | Sentinel-1 SLC TIFF 复数读取器（纯 Python） |
| `read_level0.m` | — | Level-0 RAW 解码封装（MATLAB，调工具包） |
| `week3_imaging.m` | 26.7 KB | 第 3 周交付：T1 数据说明表 / T2 真实聚焦 / T3 仿真 PSF / T4 指标验收 |
| `run_week3_engine.py` | — | 连共享 MATLAB 会话运行 `week3_imaging`，回读指标 CSV |
| `demo_read_level0.m` | — | L0 小块示例（1500 行） |
| `demo_read_slc.py` | — | SLC 2048×2048 VV 块示例 |
| `README.md` | — | 模块权威说明（数据位置、约定、算法） |
| `week3_run_diary.txt` | — | 最近一次运行记录（参数与验收结果） |

### 2.2 关键设计

- **按需读取**：SLC 用 strip 级读取；L0 用 `NumPulses` 限制行数，整景必须磁盘模式。
- **零行掩码**：标定/噪声/缺包 PRI 在 `iq` 中是全零行，用 `timeline.echo_mask` 剔除。
- **不写回 SAFE**：所有输出只落 `data/processed/`。
- **参数随产物落盘**：每个中间产物配一份 `_params.json`，记录 fc/λ/PRF/采样率/轨道等。

### 2.3 实测基线（`week3_run_diary.txt`）

```
echo 1500 × 24406, B = 21.46 MHz, Rs = 756793 m, V = 7595 m/s, pol = VV
Fdc = -28.198 Hz, 亮点局部锐度（聚焦/散焦）= 1.159, T4 验收全部 OK
```

---

## 3. sentinel_l0_toolkit · 解码与几何

| 文件 | 职责 |
|---|---|
| `read_s1_raw.m` | 主入口：校验参数 → `system()` 调 `decode_s1_raw.py` → 载入 MAT / 返回 matfile |
| `decode_s1_raw.py` | 流式解码 RAW `.dat`，输出 MAT v7.3（`iq`、`timeline`、`radar`、`orbit`） |
| `decode_s1_navigation.py` | 解析导航/轨道记录，转成 MATLAB 友好结构 |
| `IQ_correction.m` | I/Q 幅相不平衡校正（必须在 SWST 对齐之前） |
| `echo_SWST.m` | 按采样窗起始时间（SWST）对齐距离轴，右补零扩充列数 |
| `Shift_Delay_correction.m` | 采样时钟漂移与内部时延补偿（需要 annotation） |
| `doppler_geo_parameter.m` | 从 XML 取多普勒中心/调频率，逐距离门拟合等效速度 |
| `interpolate_s1_orbit.m` | 逐 PRI 三次 Hermite 轨道插值（外推标记） |
| `Read_Data_RD.m` | 助教原版 RD 脚本（本数据**不可直接套用**，见下） |
| `README.md` | 工具包权威文档（31.7 KB） |
| `requirements.txt` | `sentinel1decoder==2.1.0`、`scipy==1.18.1`、`h5py==3.16.0`、`hdf5storage==0.2.2` |

**与项目脚本的边界**：

```
read_level0.m  ──调用──▶ read_s1_raw.m ──system()──▶ decode_s1_raw.py
read_level0.m  ──调用──▶ IQ_correction / echo_SWST（可选）
week3_imaging.m ──只读──▶ corrected.mat（不再进工具包）
```

`Read_Data_RD.m` 面向「原始线性调频回波」，包含距离压缩；本项目的 `corrected.mat`
已完成距离压缩，故 `week3_imaging.m` 自己构造 2D 频率参考函数，不调用该脚本。

---

## 4. autofocus · 自聚焦

| 文件 | 职责 |
|---|---|
| `week3_autofocus.m`（31.6 KB） | 主交付：建底图 → 定义案例 → 注入误差 → MEAF/PGA → 指标/图/CSV/JSON；**网络样本已迁至 `scripts/make_af_samples.py`** |
| `run_autofocus_engine.py` | 连共享 MATLAB 会话运行，回读 `autofocus_metrics.csv` |
| `README.md` | 相位模型、两条基线原理、两个实现坑、实测表 |
| `autofocus_run_diary.txt` | 运行日志 |

### 4.1 主流程

```
build_bases()
   B1 仿真多点目标 512×512
   B2 真实 SLC 中尖峰度最高的 512×512 块
   B3 真实 Level-0 聚焦块
define_cases() → E1..E9 + E0(零误差)
for each case:
   make_error() → φ
   apply_phase() → 散焦图 D
   meaf_autofocus(D) → φ̂_MEAF → 复原图
   pga_autofocus(D)  → φ̂_PGA  → 复原图
   指标：entropy / contrast / NRMSE / 方位 −3dB 宽度 / φ 残差 / 耗时
write_metrics_csv() / fig_case() / fig_summary()
make_training_samples() → 256×256 散焦-参考对
```

### 4.2 产物

| 产物 | 路径 |
|---|---|
| 9 组案例 MAT | `data/processed/autofocus/cases/af_case_E*.mat` |
| 训练/验证样本（96 对，纯仿真） | `data/processed/autofocus/samples/train/`、`val/af_sim_*.mat` |
| test 定性样本（24 对，真实景） | `data/processed/autofocus/samples/test/af_pair_*.mat` |
| 样本索引（含 `scene_id`/`split`/`source`） | `data/processed/autofocus/dataset_index.csv` |
| 验收结论 | `data/processed/autofocus/autofocus_week3_report.json` |
| 逐案例指标 | `results/metrics/autofocus_metrics.csv` |
| 图 | `results/figures/autofocus_*.png` |

### 4.3 实测结论

- 8 个非零误差案例：MEAF **7/8**、PGA **3/8** 的 NRMSE 优于散焦输入（要求 ≥5）。
- MEAF 平均 28.56 s / 512×512，PGA 平均 0.064 s。
- E8（真实 L0 + 高频随机误差）失败：超出「多项式 + 低阶正余弦」基表达能力，交由 PAFnet。
- PGA 在分布杂波底图（B2/B3）被**熵不劣化守卫**拒绝，属方法固有特性。

---

## 5. sidelobe · 旁瓣抑制（V0.1 已交付传统基线；Python + MATLAB 双实现）

**权威说明**：`src/sidelobe/README.md`；任务与验收：`docs/plan-sidelobe-20261108.md`。

| 文件 | 职责 |
|---|---|
| `sva.py` | 经典 SVA 复数空变加权（`sva_1d/2d/oversampled`），α∈[0,0.5] 在矩形窗与 Hann 窗之间逐像素选择；含分母守卫与 SVNN 兼容模式 |
| `windows.py` | rect/Hamming/Hann/Blackman 窗族、频谱加窗、窗强度 λ 与带宽补偿 β 校准 |
| `metrics.py` | 16× sinc 插值、PSLR/ISLR/−3 dB 宽度/峰值幅度，口径同 `week3_imaging.m::analyze_1d` |
| `simulate.py` | 频域点目标合成、三场景、MAT/NPY 读取 |
| `run_v01.py` | 一键复现：图表、对照表、12 项验收、参数与处理链 JSON |
| `sva_axis.m` | 【MATLAB】公共内核：沿第 1 维三点空变加权、复数最小二乘 / split 两模式、分母守卫 |
| `sva_1d.m` / `sva_2d.m` | 【MATLAB】一维 / 二维 SVA 函数；`sva_2d(img,'tapStep',Q)` 是第 8 周 Engine 主入口 |
| `sva_oversampled.m` | 【MATLAB】未过采样图像的 FFT 补零插值 + SVA + 可选抗混叠降采样 |
| `sva_point_target.m` / `sva_analyze_1d.m` | 【MATLAB】点目标合成（等价 `simulate.py`）与离散剖面指标（口径同 `analyze_1d`） |
| `sva_selftest.m` / `run_sva_engine.py` | 【MATLAB】5 项自检 + 跨实现复数核对；连接共享 GUI 会话运行并回读 JSON |

- **实测（1024²、4× 过采样）**：SVA 把 PSLR −13.26 → −31.13 dB、ISLR −9.68 → −34.15 dB，
  −3 dB 主瓣宽度保持 3.63 px、峰值保持 1.00×；Hamming/Hann/Blackman 主瓣展宽 1.45/1.62/1.83×。
- **同尺度对照**：Pareto（PSLR~W3）曲线 + 三种校准（λ→等宽度、λ→等 PSLR、β→带宽补偿），
  结论为「同可用带宽、同主瓣宽度下 SVA 旁瓣更低且不牺牲分辨率」。
- **选型**：深度网络仍为 **SVNN**（备选 CNN+RSVA），参考实现在 `third_party/SVNN/`；
  V0.1 已备好「原输入 / SVA」两列，第 4–7 周补网络列。接入时沿用
  `analyze_image` 的同一复数评估口径，再做官方 `(B,1,L)` 数据加载与 512 分块推理。
- **MATLAB 函数集（2026-12-02 补齐，规划方案 §六.1）**：`sva_axis.m`（内核）→
  `sva_1d/2d/oversampled.m`（接口），默认值、坐标、α 定义与 Python 逐行等价；
  方位向用非共轭转置 `.'`。2026-12-02 在 MATLAB R2024b 共享会话中**已实跑通过**
  `sva_selftest`（5 项全过、跨实现复数比对 1.63e−10、主瓣宽度 1.000×），数值见
  `results/metrics/sidelobe_matlab_crosscheck.json` 与 `docs/plan-sidelobe-20261108.md` §七；
  命令行 `matlab -batch` 在本机仍受 `License -5201` 限制。
- **待办**：第 8 周 Streamlit 经 Engine 调用 `sva_2d` 实现方法切换、真实 SLC 独立场景
  适配与失败案例。

---

## 6. gui · 界面（占位）

- 目录仅 `.gitkeep`，计划第 8 周用 Streamlit 实现。
- 预期形态：页面选择「仿真回波成像 / SLC 导入」→ 参数 → 运行 → 图像/剖面对比 → 指标 → 导出。
- 技术约束：MATLAB 侧必须经 MATLAB Engine 调用；本机需沿用「共享 GUI 会话」方案。

---

## 7. third_party · 官方网络实现

### 7.1 AutofocusSAR / PAFnet

| 文件 | 职责 |
|---|---|
| `pafnet.py` | `Focuser`（单级相位补偿）、`PAFnet`（多级级联 + 训练/验证/测试循环） |
| `dataset.py` | 读取 `.h5` 场景、切块、构造 DataLoader |
| `train.py` / `test.py` | AdamW + StepLR，`--loss_type Entropy`，batch 8，1000 epochs |
| `data.yaml` | 9 个场景文件的 train/valid/test 编号 |
| `pafnet.yaml` | `Mas` 级数与每级 CNN 配置 |

### 7.2 SVNN

| 文件 | 职责 |
|---|---|
| `svnn.py` | `FilterGenerator`（生成空间变滤波器）、`WeightGenerator`（生成加权）、`svnn` 主网络 |
| `dataset.py` | `BasicDataset`：`data/train/sample|gt/*.mat` |
| `train.py` | `trainLoss = ErrorLoss + β·StrucLoss + γ·SupprLoss`；`train_net()` |
| `inference.py` | 512 长度分块、实/虚分别推理 |
| `tools.py` | `RSVA`、`SVA1D`、`SVA2D` 传统对照 |
| `model/CP_epoch25.pth` | 官方预训练权重 |

---

## 8. scripts · 数据管线

| 脚本 | 职责 |
|---|---|
| `make_scene_split.py` | 由 `scene_inventory.csv` 生成 `scene_split.json`（显式优先 + SHA-256 哈希补全 + append-only） |
| `verify_io_and_split.py` | 三模式契约核验：`--net split|svnn|pafnet`，写 `verify_report_*.json` |
| `download_s1_data.py` | ASF bulk download（4 个硬编码 URL，需 Earthdata 认证） |
| `.gitkeep` | 占位 |

**划分规则**：最小单元是 scene；`assigned_split` 显式值原样保留；留空项由
`sha256(seed:scene_id)` 按 70/15/15 分桶；新增场景只追加，旧分配永不改动。

---

## 9. 模块依赖矩阵

`●` 直接依赖，`○` 通过产物间接依赖，`—` 无依赖。

| 依赖方 \ 被依赖 | imaging | toolkit | autofocus | PAFnet | SVNN | scripts | data/processed |
|---|---|---|---|---|---|---|---|
| imaging/read_level0 | — | ● | — | — | — | — | ●（写） |
| imaging/week3_imaging | ● | — | — | — | — | — | ●（读写） |
| autofocus/week3_autofocus | ○ | — | — | — | — | — | ●（读写） |
| autofocus/run_*_engine | — | — | ● | — | — | — | ○ |
| snippets/PAFnet | — | — | — | — | — | — | ●（读样本） |
| sidelobe/SVNN | ○ | — | — | — | ● | — | ●（读写） |
| scripts/verify_io_and_split | — | — | — | ● | ● | — | ● |
| gui（规划） | ○ | ○ | ○ | ○ | ○ | — | ● |

---

## 10. 各模块权威文档索引

| 想了解 | 看这里 |
|---|---|
| 数据位置、极化、内存约定、成像算法修正 | `src/imaging/README.md` |
| 解码器参数、时间轴、返回变量、IQ/SWST 细节 | `src/imaging/sentinel_l0_toolkit/README.md` |
| 自聚焦原理、两个实现坑、实测表 | `src/autofocus/README.md` |
| 数据划分策略与网络输入契约 | `docs/data-pipeline.md` |
| 自聚焦第三周任务与验收 | `docs/plan-autofocus-20261107.md` |
| 网络选型理由 | `docs/references/*.md` |
| 人员分工 | `docs/weekly-reports/A组_分工表.md` |
