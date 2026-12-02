# 03 · 关键类与函数说明

> 约定：`[必选]` / `{可选}`；MATLAB 函数用 `.m` 标注，Python 用 `.py` 标注。
> 只列**对外可调用**或**理解流程必须知道**的接口；纯绘图/工具函数归入表格末尾。

---

## 1. `src/imaging/read_slc.py`

### 1.1 `read_slc()` —— 模块主入口

```python
read_slc(safe_dir, polarization="VV", out_dir=None,
         row0=0, row1=None, col0=0, col1=None,
         calibrate=False, cal_type="gamma",
         save=True, save_mat=False, plot=True,
         roi_size=(1024, 1024), num_rois=3,
         root_dir="D:/study/SAR")
```

| 参数 | 说明 |
|---|---|
| `safe_dir` | `*.SAFE` 目录（自动定位 `annotation/` 与 `measurement/`） |
| `polarization` | `"VV"` / `"VH"`；本产品为 SDV，**不要用默认 HH** |
| `row0/row1/col0/col1` | 行列切片；`row1/col1=None` 表示到末尾 |
| `calibrate` | 是否做 ESA 辐射定标（默认关，自聚焦/旁瓣任务用原始 DN） |
| `cal_type` | `gamma` / `sigma` / `beta` |
| `save_mat` | 额外输出 MATLAB v7.3 `.mat` |
| `roi_size` / `num_rois` | ROI 尺寸与数量（等间隔抽取） |

**返回**：`(slc, params)`
- `slc`：`numpy.ndarray[complex64]`，形状 `(H, W)`
- `params`：参数字典（fc/λ/PRF/像素间距/采样率/入射角/航向/UTC/轨道状态向量）

**副作用**：按 `save=True` 写

```
data/processed/slc/slc_<POL>_<H>x<W>.npy / .mat
                        ..._params.json
                        ..._preview.png
                        roi/roi_k.npy
```

### 1.2 辅助函数

| 函数 | 作用 |
|---|---|
| `find_pol_files(safe_dir, polarization)` | 返回 `(ann_xml, meas_tiff, cal_xml|None)` |
| `parse_annotation(xml_path)` | 解析成像参数（fc、λ、PRF、R0、轨道、入射角等） |
| `_parse_orbit(root)` | 从 XML 提取 ECEF 位置/速度状态向量 |
| `apply_calibration(slc, cal_xml, cal_type, row0, col0)` | ESA 比值法 `DN·sqrt(LUT/|dn|²)`，返回复数 |
| `extract_rois(slc, roi_size, num_rois)` | 等间隔抽 ROI |
| `build_params(...)` | 组装参数 JSON 结构 |
| `save_preview(slc, path)` | 幅度图（dB 拉伸）预览 |

### 1.3 `class SlcTiff`

| 成员 | 说明 |
|---|---|
| `_parse_ifd()` | 解析 TIFF IFD，定位 strip 偏移/字节数 |
| `read_block(row0, row1, col0, col1)` | 按行 strip 读取，int16 I/Q 交织 → `complex64` 块 |

> 关键：整景 39297×20104 约 6.3 GB，`read_block` 只触碰所需 strip，不整景载入。

### 1.4 CLI

```
python src/imaging/read_slc.py --safe_dir <SAFE> --polarization VV
       [--row0 --row1 --col0 --col1] [--calibrate] [--cal_type gamma|sigma|beta]
       [--out_dir] [--save_mat] [--no_plot] [--roi_size H W] [--num_rois N]
       [--root_dir D:/study/SAR]
```

---

## 2. `src/imaging/read_level0.m`（MATLAB）

```matlab
read_level0(varargin)
```

| 参数 | 默认 | 说明 |
|---|---|---|
| `RawRoot` | 必填 | RAW 产品根目录（含 `*SAFE/s1a-s2-raw-*.dat`） |
| `Polarization` | `'VV'` | 本产品为 SDV |
| `StartPulse` | `1` | 从整景第一个 ECHO 起算的 1-based PRI |
| `NumPulses` | `4000` | 读取行数（含内部零行） |
| `Full` | `false` | `true` = 整景磁盘模式（`LoadIntoMemory=false`），不做 IQ 校正 |
| `OutDir` | `data/processed/level0` | 输出目录 |
| `Plot` | `true` | 是否出预览图 |
| `ROIs` | 自动 3 个 | `{[row col h w], ...}`，相对读出块坐标 |

**内部局部函数**

| 函数 | 作用 |
|---|---|
| `locateVenv(toolkit)` | 定位解码 venv：优先 `sentinel_l0_toolkit/.venv`，其次 `data/raw/Sentinel-L0条带/.venv` |
| `findMeasurementDat(rawRoot, pol)` | 按极化找 measurement `.dat` |
| `buildParams(...)` | 组装参数 JSON |
| `autoROIs(...)` | 自动生成 3 个 ROI 坐标 |
| `writeJSON(path, s)` | 写参数 JSON |

**产物**：`level0_<pol>_start<n>_n<m>_raw.mat`、`..._corrected.mat`、`..._params.json`、`roi/roi_k.mat|png`。

---

## 3. `sentinel_l0_toolkit`（MATLAB）

| 函数 | 签名 | 作用 |
|---|---|---|
| `read_s1_raw` | `[echo, info] = read_s1_raw(inputFile, numPulses, varargin)` | 主入口；`system()` 调 Python 解码器 |
| `IQ_correction` | `[echo, info] = IQ_correction(echo, info)` | I/Q 幅相校正（必须在 SWST 对齐前） |
| `echo_SWST` | `[echoAligned, info] = echo_SWST(echo, info)` | 按 SWST 对齐距离轴并右补零 |
| `Shift_Delay_correction` | `[echo, info] = Shift_Delay_correction(echo, info, inputFile)` | 采样时钟漂移 / 内部时延补偿 |
| `doppler_geo_parameter` | `info = doppler_geo_parameter(info)` | XML 多普勒 + 逐距离门等效速度（**必须先跑 Shift_Delay**） |
| `interpolate_s1_orbit` | `info = interpolate_s1_orbit(info)` | 逐 PRI 三次 Hermite 轨道插值 |

### 3.1 `read_s1_raw` 选项

| 选项 | 说明 |
|---|---|
| `Polarization` | `'VV'` / `'VH'` |
| `StartPulse` | 1-based PRI 起点 |
| `CarrierFrequencyHz` | 默认 `5.405e9`（用于 `radar.fc/lambda`） |
| `Chunk` | **已禁用**：会丢弃完整 PRI 时间轴 |
| `Python` | 指定解码用 Python 解释器 |
| `OutputFile` | 输出 MAT 路径（必须在 SAFE 之外） |
| `Plot` | 是否绘图 |
| `LoadIntoMemory` | `false` 时返回 `matfile`（整景模式） |

**返回 `info` 主要字段**

```
info.radar     fc / lambda / prf_hz / pri_s / range_sample_rate_hz / swst_s / slw_s
info.timeline  time_relative_s / echo_mask / echo_num_samples
info.orbit     pulse_position_ecef_m / pulse_velocity_ecef_mps / 插值标记
info.geometry  （doppler_geo_parameter 之后）卫星速度、等效速度、目标位置
```

### 3.2 `doppler_geo_parameter` 关键输出

| 字段 | 含义 |
|---|---|
| `info.doppler.centroid_hz` | 多普勒中心（默认取 XML `dataDcPolynomial` 绝对值；质量标志异常时回退几何多项式） |
| `info.doppler.azimuth_fm_rate_hz_s` | 方位调频率 Ka |
| `info.doppler.processing_bandwidth_hz` | 方位处理带宽 |
| `info.geometry.equivalent_velocity_mps` | 逐距离门等效速度（插值后） |
| `info.geometry.center_equivalent_velocity_mps` | 中心距离门等效速度 |
| `info.geometry.target_lla_deg_m` | 零多普勒 / WGS84 零高程 / 右视模型下的目标经纬高 |

> 注意：这是几何定位，**不是** DEM 精确定位。

---

## 4. `sentinel_l0_toolkit/decode_s1_raw.py`

### 4.1 入口与常量

```python
REQUIRED_DECODER_VERSION = "2.1.0"
DEFAULT_CARRIER_FREQUENCY_HZ = 5.405e9
SPEED_OF_LIGHT_M_S = 299792458.0
```

```bash
python decode_s1_raw.py --input <RAW.dat> --output <out.mat>
       [--pulses N|Inf] [--start-pulse N] [--carrier-frequency-hz 5.405e9]
       [--batch-pulses 256]
```

### 4.2 主要函数

| 函数 | 作用 |
|---|---|
| `pulse_count_argument(value)` | 解析 `Inf/end` 或正整数 |
| `validate_carrier_frequency_hz(value)` | 校验载频并推导 λ |
| `parse_args()` | CLI 定义 |
| `radar_parameters(selected, num_samples, carrier_frequency_hz)` | 从包元数据提取 PRI/SWST/SWL/采样率，附 `parameter_sources` |
| `build_timeline(...)` | 构造逐 PRI 时间轴与 `echo_mask` |
| `validate_echo_grid(...)` | 校验回波网格一致性 |
| `image_extent(...)` | 计算图像范围 |
| `chunk_inventory(...)` | 记录采集块清单 |
| `write_streamed_iq(...)` | 分批解码、流式写 MAT v7.3 |
| `matlab_metadata(frame)` | DataFrame → MATLAB struct（含枚举码表，避免海量字符串） |
| `csv_metadata(frame)` | 输出可读 CSV 边车文件 |
| `run(args)` | 主流程 |

**输出 MAT 结构**：`iq (PRI × range_sample, complex single)`、`timeline`、`radar`、`orbit`。
宽度取整段 measurement 中最长 ECHO，短行右补零；非 ECHO/缺包行为全零。

---

## 5. `src/imaging/week3_imaging.m`（MATLAB）

### 5.1 主流程（T1–T4）

| 任务 | 内容 | 产物 |
|---|---|---|
| T1 | 数据说明表 | `data/processed/data_description_table.md|.csv` |
| T2 | 真实 SM Level-0 聚焦 | `real_focused.mat`、`real_focused_amplitude.png`、`real_focused_report.json` |
| T3 | 仿真点目标 PSF 基线 | `simulation/sim_single.mat`、`sim_multi.mat` 及图 |
| T4 | 指标函数验收 | `results/figures/metrics_validation.csv` |

### 5.2 关键函数

| 函数 | 作用 |
|---|---|
| `load_corrected(path)` | 读 `corrected.mat`，取 `fc/lambda/prf/fs/slant_range/V`；`V = median(sqrt(sum(v.^2)))` |
| `estimate_range_bandwidth(echo, fs, thr_db)` | 由距离谱估计带宽 B |
| `estimate_fdc(echo, prf)` | 功率加权方位谱质心 → 多普勒中心 |
| `make_reference(Nr, Na, fs, prf, fc, lam, V, c, slant, fdc)` | 构造 2D 频率参考函数（含 RCMC + SRC） |
| `focus_with(echo, ref)` | `ifft2(fft2(echo) .* ref)` |
| `focus_chunked(echo, params, fdc, chunk, V_override)` | 分块聚焦，控制内存 |
| `simulate_point_targets(params, targets, Nr, Na, B, beta_a, range_oversample, fdc)` | 生成仿真回波 |
| `expected_widths(fs_sim, prf, B, beta_a)` | 理论主瓣宽度 `0.886·fs/B`、`0.886·prf/βa` |
| `analyze_1d(prof)` | PSLR / ISLR / −3dB 宽度 / 峰值索引 |
| `analyze_2d(image, center, truth)` | 2D 指标汇总 |
| `measure_target_in_window(img, truth, half)` | 窗口内测目标位置与宽度 |
| `image_entropy(image)` / `image_contrast(image)` | 图像熵 / 对比度（与自聚焦同口径） |
| `profile_through_peak` / `find_nulls` | 取过峰剖面 / 找第一零点 |
| `point_sharpness_ratio` | 局部锐度比（聚焦 / 散焦） |

### 5.3 参考函数

```
H_ref(ft, fe; R) = exp( +j·(4π/c)·R·sqrt((f0+ft)² − (c·fe/(2V))²) )
                 · exp(−j·2π·fdc·fe)
```

逐距离线用自己的斜距 R 构造 → 天然完成 RCMC 与 SRC；频率网格与
`numpy.fft.fftfreq` 一致，故 MATLAB `fft2/ifft2` 可直接相乘，无需 `fftshift`。

---

## 6. `src/autofocus/week3_autofocus.m`（MATLAB）

### 6.1 关键函数

| 阶段 | 函数 | 作用 |
|---|---|---|
| 建底图 | `build_bases()` | 构造 B1（仿真多点）、B2（真实 SLC 最尖峰块）、B3（L0 聚焦块） |
| 建底图 | `spikiness(img)` | 尖峰度，用于挑 B2 块 |
| 案例 | `define_cases()` | 定义 E0–E9（底图 + 误差类型 + 参数） |
| 误差 | `azimuth_u(Na)` | 归一化方位频率坐标 |
| 误差 | `make_error(type, ...)` | 二次 / 单频 / 多频 / 带限随机 / 混合 |
| 误差 | `bandlimited_random(...)` | 白噪声平滑到指定带宽 |
| 注入 | `apply_phase(I0, phi)` | `ifft(fft(I0,[],2).*exp(+jφ))` |
| MEAF | `meaf_basis(u)` | 偶次多项式 `u²,u⁴,u⁶` + cos/sin 各 4 阶 |
| MEAF | `meaf_autofocus(D)` | 先粗扫二次项，再 `fminsearch` 最小化熵 |
| MEAF | `bfun(...)` | 基函数矩阵 |
| PGA | `wrap_hann(n)` | 环绕升余弦窗 |
| PGA | `pga_autofocus(D)` | 强散射单元 → 峰值圆移到 index 1 → 相位梯度累积 |
| PGA | `detrend_line` / `remove_linear` | 带内去线性 |
| PGA | `phase_resid_rms(...)` | 相位残差 RMS |
| 指标 | `image_entropy` / `image_contrast` | 与成像同口径 |
| 指标 | `nrmse_amp(ref, img)` | 幅度 NRMSE |
| 指标 | `azimuth_width3db` / `width3db` | 方位 −3dB 宽度 |
| 样本 | `make_training_samples(...)` | 生成 256×256 散焦-参考对 |
| 输出 | `write_metrics_csv` / `write_sample_index` | CSV |
| 输出 | `fig_summary` / `fig_case` / `fig_entropy_curves` | 图 |

### 6.2 相位模型

```
散焦  D = ifft( fft(I0,[],2) .* exp(+j·φ(f)) , [], 2)
补偿  I = ifft( fft(D ,[],2) .* exp(-j·φ̂(f)) , [], 2)
```

误差加在**方位频谱**（列方向），等价于与 `h = ifft(exp(jφ))` 卷积。

### 6.3 两个不可回退的实现坑

1. **PGA 峰值必须圆移到 index 1**，不能移到数组中心（否则引入 `(-1)^k` 交替相位）。
2. **`unwrap` 与去线性只在有效频带内**（`|X| > 5% 峰值`），带外保持边界常数。

---

## 7. `third_party/AutofocusSAR/PAFnet/pafnet.py`

### 7.1 `class Focuser(nn.Module)`

```python
Focuser(Na, Nr, mas, convp=[[16, 17, 1]], xa=None, ftshift=True)
```

| 参数 | 说明 |
|---|---|
| `Na`, `Nr` | 方位 / 距离采样数 |
| `mas` | 相位多项式阶次集合（如 `[2, 3]`） |
| `convp` | CNN 卷积配置 `[out_ch, kernel, stride]` |
| `xa` | 预计算频率基矩阵；`None` 时内部生成 |
| `ftshift` | 是否做 `fftshift` 语义对齐 |

`forward(X)`：CNN 提特征 → 线性层输出系数 `ca` → `pa = ca @ xas` →
FFT → 乘 `exp(j·pa)` → IFFT。

### 7.2 `class PAFnet(nn.Module)`

```python
PAFnet(Na, Nr, Mas=[[2, 3]], Mrs=None, lpaf=[[[32, 11, 1]]],
       lprf=None, xa=None, ftshift=True, seed=None)
```

| 方法 | 说明 |
|---|---|
| `forward(X, isfft=True)` | 多级 `Focuser` 级联；`X` 形状 `(N, Na, Nr, 2)` |
| `visual_features(X)` | 取各级中间特征（可视化/调试） |
| `train_epoch(loader, optimizer, device)` | 一个训练轮（熵损失） |
| `valid_epoch(loader, device)` | 验证 |
| `test_epoch(loader, device)` | 测试，返回估计系数与指标 |
| `visual_epoch(...)` | 可视化 |
| `plot(...)` | 绘图 |
| `weights_init(m)` | 权重初始化 |

### 7.3 `dataset.py`

| 函数 | 作用 |
|---|---|
| `readdata(path)` / `readdatas(paths)` | 读单个/多个 `.h5` 场景 |
| `readsamples(...)` / `get_samples(...)` | 切 256×256 块并组 batch |
| `_sample(...)` | 单样本构造（`SI` 复数 + `ca` 系数） |
| `saveimage(...)` | 存图 |

### 7.4 训练超参（`train.py`）

```
优化器 AdamW，调度 StepLR
--loss_type Entropy      # 无监督，最小图像熵
--size_batch 8
--num_epochs 1000
--device cuda:1
```

`data.yaml` 按场景文件编号划分：`trainid:[1,2,3,4,7]`、`validid:[5,6]`、`testid:[0,8]`。

---

## 8. `third_party/SVNN`

### 8.1 `svnn.py`

| 类 | 作用 |
|---|---|
| `Mish` | 激活函数 |
| `DoubleConv` | 双卷积块 |
| `Down` / `Up` | 下采样 / 上采样 |
| `OutConv` | 输出卷积 |
| `lstm` | 序列模块 |
| `FilterGenerator` | 由输入生成**空间变**滤波器组 |
| `WeightGenerator` | 由输入生成特征图加权 |
| `svnn` | 主网络：`sv_filters` × `weighted_feature_maps` → `outConv` → `F.normalize(p=inf)` |
| `LeNet` | 对照/辅助网络 |

### 8.2 `train.py`

```python
class trainLoss(nn.Module)
    # ErrorLoss + beta * StrucLoss + gamma * SupprLoss
    # alpha=0.10, beta=0.70, gamma=0.70（抑制 sam > gt 区域）

train_net(net, device, epoch_start=0, epochs=5, batch_size=1,
          lr=0.001, save_cp=True, dir_checkpoint='workdir/', val=True)
```

### 8.3 `inference.py`

```python
INPUTLENGTH = 512

filterSingleDirection(signal, model, device)   # 单方向逐行推理
filterSingleChannel(signal, model, device)     # 单通道（实/虚）
inference(model_info, data_path, save_path)    # 完整推理：512 分块 + 实虚合成
```

### 8.4 `tools.py`

`RSVA`、`SVA1D`、`SVA2D` —— 传统旁瓣抑制对照实现。

---

## 9. `scripts/`

### 9.1 `make_scene_split.py`

```bash
python scripts/make_scene_split.py [--inventory CSV] [--out JSON]
       [--ratio 70,15,15] [--seed 2020] [--check] [--no-hash-fill]
```

| 函数 | 作用 |
|---|---|
| `parse_ratio(text)` | 解析并校验比例和为 100 |
| `hash_bucket(scene_id, seed)` | `sha256(seed:scene_id)` 分桶 |
| `load_inventory(path)` | 读场景登记表 |
| `build_split(rows, ratio, seed, hash_fill)` | 显式优先 + 哈希补全 + append-only |
| `check_integrity(split)` | 跨集泄漏检查 |

### 9.2 `verify_io_and_split.py`

```bash
python scripts/verify_io_and_split.py --net split|svnn|pafnet [--tmpdir DIR]
```

| 模式 | 检查内容 |
|---|---|
| `split` | train/val/test 无交集、场景不跨集 |
| `svnn` | 长度 512、`(B,1,L)`、float 幅度、前向保长、复数推理守恒、`sample` 旁瓣 > `gt` |
| `pafnet` | 输入 `(1,256,256,2)`、输出形状守恒、`ca` 形状 `(N,2)`、熵为有限标量且聚焦后下降 |

输出：`data/splits/verify_report_<net>.json`。

### 9.3 `download_s1_data.py`

- ASF bulk download，类 `bulk_downloader`；
- 4 个硬编码 URL（SLC zip、RAW zip、两个 iso.xml）；
- 需 Earthdata 认证（cookie 文件）。

---

## 10. 运行引擎

| 脚本 | 作用 |
|---|---|
| `src/imaging/run_week3_engine.py` | 连接共享 MATLAB 会话 → `eng.cd(HERE)` → `eng.run("week3_imaging")` → 写 `week3_run_diary.txt` → 回读 `metrics_validation.csv` |
| `src/autofocus/run_autofocus_engine.py` | 同上，运行 `week3_autofocus` → 回读 `autofocus_metrics.csv` |
| `src/sidelobe/run_sva_engine.py` | 连接共享会话 → `eng.cd(HERE)` → `eng.run("sva_selftest")` → 写 `sva_run_diary.txt` → 回读 `sidelobe_matlab_crosscheck.json`；**不调用 `eng.quit()`**，避免关闭用户 GUI |

**共享会话**：先在 GUI MATLAB 执行 `matlab.engine.shareEngine`；
Python 侧 `matlab.engine.connect_matlab()`（可传会话名如 `MATLAB_96368`）。

---

## 11. `src/sidelobe/` · 经典 SVA（V0.1，Python + MATLAB 双实现）

权威说明：`src/sidelobe/README.md`；验收：`docs/plan-sidelobe-20261108.md`。

### 11.1 MATLAB 函数（规划方案 §六.1）

| 调用 | 对应 Python | 说明 |
|---|---|---|
| `[y, a] = sva_1d(g, 'tapStep', Q)` | `sva_1d(g, tap_step=Q, return_alpha=True)` | 一维复数剖面，第二输出为逐点 α |
| `[y, ar, aa] = sva_2d(img, 'tapStep', Q)` | `sva_2d(img, Q, return_alpha=True)` | 先距离向（第 1 维）再方位向（第 2 维）；**Engine 主入口** |
| `y = sva_oversampled(img, 'oversample', 4, 'decimate', false)` | `sva_oversampled(img, 4, decimate=False)` | 未过采样真实 SLC |
| `img = sva_point_target(N, Q)` | `make_spectrum` + `image_from_spectrum` | 频域点目标，频率轴 = `fftfreq(N)*N` |
| `res = sva_analyze_1d(prof)` | `week3_imaging.m::analyze_1d` | 离散剖面 `pslr_db/islr_db/width_3db_samples` |
| `sva_selftest` | `tests/test_sidelobe_v01.py` | 5 项自检，含与 Python `.mat` 逐点核对 |

**公共 name-value**：`tapStep`（= 过采样倍数 Q）、`wmax`（0.5，设 0 为恒等）、
`mode`（`'complex'` / `'split'`）、`boundary`（`'edge'` / `'zero'`）、
`nullGuard`（0.05，设 0 复现 SVNN 官方）、`oversample` / `decimate`（仅 oversampled 版）。

**两个不可回退的实现坑**：

1. 方位向必须用**非共轭转置** `.'`（对应 Python `img.T`）；写成 `'` 会共轭复数相位。
2. 边界 `edge` 是复制首尾（`repmat`），等价 `np.pad(mode='edge')`；改成补零会在
   图像边缘产生虚假突变，α 被误推到上界。

### 11.2 Python 侧（同尺度对照链）

| 调用 | 说明 |
|---|---|
| `sva_2d(img, Q)` / `sva_oversampled(img, q, decimate=False)` | 经典 SVA 主入口 |
| `apply_spectral_window(S, (Mr,Ma), name)` | 固定窗频谱加窗 |
| `analyze_image(img, interp=16)` | 16× sinc 插值后的 PSLR/ISLR/W3/峰值，**SVNN 接入口径** |
| `run_v01.py` | 一键产出 5 图 + 4 表 + 12 项验收 + 报告 JSON |

跨实现核对：`sva_selftest.m` 读取 `data/processed/sidelobe/v01_single.mat` 的
`input` / `sva` 两列，判据 `max|Δ| < 1e-6`；MATLAB R2024b 实跑实测 1.63e−10，
结果见 `results/metrics/sidelobe_matlab_crosscheck.json`。
