# src/sidelobe · 旁瓣抑制模块 V0.1（经典 SVA + 同尺度固定窗对照）

> 对应规划方案 `哨兵SAR图像干扰处理项目规划方案_缩减版.docx` §四（阶段三）、§五 第 3 周、
> §七.2（指标口径）。本版为**传统算法基线**，供第 4–7 周的 SVNN 网络在同一尺度下对照。
> 版本：`0.1.0`（`src/sidelobe/__init__.py`）。
>
> **双实现（2026-12-02 补齐）**：Python/NumPy 负责一键实验与同尺度对照链；
> MATLAB 函数集 `sva_1d/2d/oversampled.m` 落实规划方案 §六.1「SVA 封装为
> MATLAB 函数」，供第 8 周 Streamlit 经 MATLAB Engine 调用。两边算法逐行等价，
> 核对方法见 §2.3，验收补记见 `docs/plan-sidelobe-20261108.md` §七。

---

## 1. 目录（目录约定：Python 实验链 + MATLAB 函数接口同驻 `src/sidelobe/`）

```
src/sidelobe/
├── __init__.py           # Python 公共 API 与版本号
├── sva.py                # 经典 SVA（复数空变加权），1D/2D/自动过采样入口
├── windows.py            # 固定窗族 + 频谱加窗 + 强度/带宽校准
├── metrics.py            # PSLR/ISLR/-3 dB 主瓣宽度/峰值；16× sinc 插值；剖面提取
├── simulate.py           # 点目标复数频谱合成、三场景、MAT/npy 读写辅助
├── run_v01.py            # 一键复现：实验 → 图 → 对照表 → 验收 → 报告
├── sva_axis.m            # 【MATLAB】公共内核：沿第 1 维做三点空变加权
├── sva_1d.m              # 【MATLAB】一维 SVA 函数（name-value 参数）
├── sva_2d.m              # 【MATLAB】二维 SVA 函数，第 8 周 Engine 调用入口
├── sva_oversampled.m     # 【MATLAB】未过采样图像的补零插值 SVA 入口
├── sva_point_target.m    # 【MATLAB】点目标合成（与 simulate.py 等价）
├── sva_analyze_1d.m      # 【MATLAB】离散剖面指标（口径同 week3_imaging.m）
├── sva_selftest.m        # 【MATLAB】5 项自检 + 与 Python 复数结果逐点核对
├── run_sva_engine.py     # 连接共享 GUI MATLAB 会话运行 sva_selftest
└── README.md             # 本文件
tests/test_sidelobe_v01.py   # 21 项独立测试（unittest，无额外依赖）
```

- Python 依赖：`numpy`、`scipy`、`matplotlib`（根 `requirements.txt` 已有）。**不需要 PyTorch**。
- MATLAB 依赖：**仅基础 MATLAB，无工具箱**（`fft2/ifft2/inputParser/jsonencode` 等内置函数）；
  `run_sva_engine.py` 另需 MATLAB Engine for Python（本机在解码 venv 中已装）。

---

## 2. 运行

### 2.1 Python（一键实验链，默认）

在仓库根执行（Python 3.10+，依赖见根 `requirements.txt`）。把 `python` 换成任一
已装 numpy/scipy/matplotlib 的解释器即可，例如本机解码 venv 的 `python.exe`：

```bash
python src/sidelobe/run_v01.py
python -m unittest discover -s tests -p "test_sidelobe_v01.py" -v
```

常用参数：`--quick`（256×256 冒烟测试）、`--skip-real`（跳过真实 SM SLC 适配）。
脚本自带 12 项验收并打印 `全部验收: OK`；返回码 0 = 全部通过。

最小调用：

```python
import sys; sys.path.insert(0, "src")
from sidelobe import sva_2d, analyze_image

img = ...                       # (H, W) complex，rows=距离向，cols=方位向，4× 过采样
out, (a_r, a_a) = sva_2d(img, tap_step=4, return_alpha=True)
m = analyze_image(out)          # {'range': {...}, 'azimuth': {...}, 'center': (r, c)}
```

**真实 SLC（未过采样）** 用 `sva_oversampled(img, oversample=4, decimate=False)`；
`decimate=False` 保留插值后的网格，避免降采样抗混叠削弱空变滤波效果。

### 2.2 MATLAB（规划方案 §六.1 的函数封装）

`src/sidelobe/*.m` 与 Python `sva.py` 逐行等价：坐标约定相同（rows=距离向、
cols=方位向），默认值相同（`wmax=0.5`、`mode='complex'`、`boundary='edge'`、
`nullGuard=0.05`），方位向用**非共轭转置** `.'`。仅需基础 MATLAB，无工具箱。

| 函数 | 对应 Python | 用途 |
|---|---|---|
| `[y, a] = sva_1d(g, 'tapStep', Q)` | `sva_1d(..., return_alpha=True)` | 一维复数剖面 |
| `[y, ar, aa] = sva_2d(img, 'tapStep', Q)` | `sva_2d(..., return_alpha=True)` | 二维可分离；**第 8 周 Engine 主入口** |
| `sva_oversampled(img, 'oversample', 4, 'decimate', false)` | `sva_oversampled(..., decimate=False)` | 未过采样真实 SLC |
| `sva_point_target(N, Q)` | `make_spectrum` + `image_from_spectrum` | 自造点目标 |
| `sva_analyze_1d(prof)` | `week3_imaging.m::analyze_1d` | 离散剖面 PSLR/ISLR/W3 |
| `sva_selftest` | `tests/test_sidelobe_v01.py` | 5 项自检 + 跨实现核对 |

```matlab
addpath('src/sidelobe')
img = sva_point_target(256, 4);                    % 4× 过采样复数点目标
[out, aRange, aAz] = sva_2d(img, 'tapStep', 4);
out2 = sva_2d(img, 'tapStep', 4, 'mode', 'split', 'nullGuard', 0);  % SVNN 官方口径
```

> **本机许可限制**：命令行 `matlab -batch` 报 `License Manager Error -5201`，
> MATLAB 侧沿用项目既有的「共享 GUI 会话」方案：在已打开的 GUI MATLAB 执行
> `matlab.engine.shareEngine`，再运行 `python src/sidelobe/run_sva_engine.py`；
> 或直接在 GUI MATLAB 里 `cd('.../src/sidelobe'); sva_selftest`。

### 2.3 跨实现核对（MATLAB ↔ Python）

`sva_selftest.m` 的第 4 项读取 Python `run_v01.py` 产出的
`data/processed/sidelobe/v01_single.mat`（键 `input`/`sva`/`hann`，complex64），
对同一 `input` 跑 `sva_2d(input,'tapStep',4)` 并与 `sva` 逐点比对，判据
`max|Δ| < 1e-6`；结果写入 `results/metrics/sidelobe_matlab_crosscheck.json`。
全新 clone 若无该 `.mat`，第 4 项自动跳过，其余 4 项仍可独立运行。

**已于 2026-12-02 在 MATLAB R2024b（24.2.0.3361896）实跑通过**：共享 GUI 会话下
执行 `python src/sidelobe/run_sva_engine.py` → `sva_selftest`，5 项自检全过
（`n_failed=0`、`all_ok=true`），跨实现复数比对 `max|Δ| = 1.63e−10`（仅 complex64
量化，判据 `<1e−6`），PSLR −13.62 → −36.26 dB 且 −3 dB 主瓣宽度 1.000× 不变。
逐项数值与运行说明见 `results/metrics/sidelobe_matlab_crosscheck.json` 与
`docs/plan-sidelobe-20261108.md` §七。命令行 `matlab -batch` 仍受本机
`License -5201` 限制，需用共享会话方式（§2.2）。

---

## 3. 算法：经典 SVA（Stankwitz, Dallaire & Fienup, IEEE TAES 1995 [4]）

把「升余弦基座」窗族写在归一化频率 `u = f/B ∈ [-0.5, 0.5]` 上：

```
w(u; α) = 1 + 2α cos(2πu),      α ∈ [0, 0.5]
    α = 0    → 矩形窗：主瓣最窄，PSLR ≈ -13.26 dB
    α = 0.5  → Hann 窗（差常数增益 2）：PSLR ≈ -31.5 dB，主瓣展宽 1.62×
```

固定窗对全图用**同一个 α**；SVA **逐像素**在两者之间自适应选择 —— 这就是
「自适应在两个窗之间选择、在不展宽主瓣的前提下压低旁瓣」。

频域乘 `w` 等价于图像域三点 FIR（抽头间隔 `L = 过采样倍数 Q`，与 SVNN 官方
`tools.py` 的 `L = int(1/ws)` 一致）：

```
A = g(n),  B = g(n-L) + g(n+L),  y(n) = A + α(n)·B
复数最小二乘:  α* = -Re{A·conj(B)} / |B|² ,   α = clip(α*, 0, 0.5)
```

主瓣区 `B` 与 `A` 同相（或 `B≈0`）→ α=0，输出不变、**主瓣宽度与峰值保持**；
旁瓣区反相 → α>0，三点相消压低旁瓣。二维按「距离向 → 方位向」可分离两遍执行。

两个工程细节：

- **过采样是前提**。频谱支撑只占 FFT 带宽 1/Q 时 `L=Q` 最优；`L` 不匹配会明显退化
  （`tests/test_sidelobe_v01.py::test_05` 实测）。
- **分母守卫 `null_guard=0.05`**。抽头恰落在 sinc 第一零点时 `|B|→0`，α* 会数值爆掉
  并被截到 0.5（官方实现也如此）；守卫在这些点直接取 α=0，PSLR 略优、峰值完全保持。
  置 `null_guard=0` 可关闭。
- **`mode="split"` + `null_guard=0`** 与 `third_party/SVNN/tools.py::SVA2D` 逐行等价
  （实部/虚部分别用实数解 `-A/B`），用于跨实现核对；默认 `mode="complex"` 用复数最小二乘。

---

## 4. 同尺度对照的口径（本版的核心方法学）

直接把 SVA 与满强度 Hamming/Hann/Blackman 摆在一起比 PSLR 是**不公平**的：
固定窗压低旁瓣必然展宽主瓣。为在**相同主瓣宽度尺度**上比较，本版做三种校准：

| 校准 | 做法 | 回答的问题 |
|---|---|---|
| ① 强度校准到等宽度 | 扫窗强度 `λ∈[0,1]`（`W_λ=(1-λ)+λW`），二分求使 W3 = SVA 的 W3 | 固定窗要保持 SVA 的分辨率，旁瓣还剩多少？ |
| ② 强度校准到等 PSLR | 在 41 点 λ 网格上找 PSLR 首次达到 SVA 水平的点，读其 W3 | 固定窗要达到 SVA 的旁瓣水平，分辨率要损失多少？ |
| ③ 带宽补偿 β | 把频谱支撑放大到 `β·M`，二分求使 W3 = SVA 的 W3 | 若额外给固定窗 β 倍带宽，能否在同一宽度上追平？（β 即分辨率代价） |

> ③ 会显示固定窗在「获得额外带宽」后绝对 PSLR 可以更低；这不是 SVA 落败，
> 而是把「分辨率代价」显式标价 —— 这些带宽在真实系统中并不存在。
> 结论口径因此严格写成：**同可用带宽、同主瓣宽度下 SVA 的旁瓣更低且不牺牲分辨率**，
> 而不是「SVA 的绝对 PSLR 低于 Blackman」。

`run_v01.py` 同时画出 PSLR~W3 / ISLR~W3 的 Pareto 权衡曲线，SVA 作为单点落在曲线左下方，
即「同宽度下旁瓣更低、同旁瓣下宽度更窄」。

---

## 5. 指标口径（与 `week3_imaging.m::analyze_1d` 一致，规划方案 §七.2）

- 剖面：过峰值的距离向（列）/方位向（行）**复数**剖面，先做 16× 带限 sinc 插值再评估。
- 主瓣边界：峰值两侧第一个局部极小（第一零点）；无法识别时 `valid=False`、指标记 NaN。
- `PSLR = 10log10(最大旁瓣功率 / 主瓣峰值功率)`；`ISLR = 10log10(旁瓣积分功率 / 主瓣积分功率)`。
- `−3 dB 主瓣宽度`：幅度降到 `peak/√2` 的两点间距（插值后线性插值，单位 = 原始采样）。
- 理论自检：未加窗 sinc 应给出 PSLR ≈ −13.26 dB、W3 ≈ `0.886·Q` 采样。

---

## 6. 与 SVNN 的同尺度对照接口

本模块刻意做成纯 NumPy、复数 I/O，方便后续把 SVNN 输出插进同一条评估链：

```python
from sidelobe import analyze_image, profile_metrics
pred = ...                      # SVNN 推理输出，(H,W) complex
m = analyze_image(pred, interp=16)          # 与 SVA / 固定窗完全相同的口径
```

第 4–7 周只需保证三点即可直接对比：**同一复数输入块、同一 16× 插值、同一主瓣边界规则**；
建议同时报告 PSLR / ISLR / W3 / 峰值幅度 / 相位误差 / 弱目标保留（规划方案 §四.4）。
规划方案 §四.3 的「原输入 / SVA / 网络输出」三列对比，本版已备好前两列。

---

## 7. V0.1 实测结果（默认配置：1024²、4× 过采样、支撑 256²）

| 方法 | PSLR | ISLR | −3 dB 宽度 | 相对展宽 | 峰值保持 |
|---|---:|---:|---:|---:|---:|
| 矩形窗（输入） | −13.26 dB | −9.68 dB | 3.63 px | 1.00× | 1.00× |
| **经典 SVA** | **−31.13 dB** | **−34.15 dB** | **3.63 px** | **1.00×** | **1.00×** |
| Hamming | −42.66 dB | −34.38 dB | 5.25 px | 1.45× | 0.29× |
| Hann | −31.47 dB | −32.88 dB | 5.88 px | 1.62× | 0.25× |
| Blackman | −58.11 dB | −57.16 dB | 6.62 px | 1.83× | 0.18× |

同尺度结论：固定窗要把主瓣压回 3.63 px，窗强度只能退到 λ=0（PSLR 回到 −13.26 dB，
比 SVA 差 17.86 dB）；要达到 SVA 的 −31.13 dB，主瓣必须展宽 1.29–1.40×；
或额外消耗 β=1.44–1.81× 带宽。详见 `results/metrics/sidelobe_v01_comparison.md`。

强弱双目标（弱目标 −26 dB、距强目标 1.5 个分辨单元）：SVA 把该处旁瓣干扰压低 14.1 dB、
虚假峰 6→0；但弱目标幅度仍被低估约 30% —— 经典 SVA 的固有局限，正是 SVNN 用 MEC
监督改进主瓣/弱目标保真的动机。

---

## 8. 交付物清单

| 类型 | 路径 |
|---|---|
| SVA 结果图 | `results/figures/sidelobe_v01_overview.png` |
| 剖面 / α 机理图 | `results/figures/sidelobe_v01_profiles.png` |
| 同尺度 Pareto 对照图 | `results/figures/sidelobe_v01_equal_width.png` |
| 弱目标 / 多点场景 | `results/figures/sidelobe_v01_scenarios.png` |
| 真实 SM SLC 适配 | `results/figures/sidelobe_v01_real_slc.png` |
| 传统方法对照表 | `results/metrics/sidelobe_v01_comparison.md` / `sidelobe_v01_metrics.csv` |
| 等主瓣宽度校准表 | `results/metrics/sidelobe_v01_equal_width.csv` |
| 参数 / 处理链 / 验收 | `results/metrics/sidelobe_v01_report.json` |
| 复数结果（MATLAB 可 load） | `data/processed/sidelobe/v01_single.mat`、`v01_strong_weak.mat` |
| MATLAB 函数封装 | `src/sidelobe/sva_{axis,1d,2d,oversampled,point_target,analyze_1d,selftest}.m` |
| MATLAB Engine 连接脚本 | `src/sidelobe/run_sva_engine.py` |
| 跨实现核对结果（实跑后生成） | `results/metrics/sidelobe_matlab_crosscheck.json` |
| SVNN 训练样本（96 对：train 80 / val 16） | `data/processed/sidelobe/svnn/{train,val}/{sample,gt}/0.mat…` |
| SVNN 样本索引 / 生成报告 | `data/processed/sidelobe/svnn/dataset_index.csv` / `generation_report.json` |
| SVNN 样本生成脚本 | `scripts/make_svnn_samples.py` |
| 任务与验收记录 | `docs/plan-sidelobe-20261108.md` |

---

## 9. 已知局限与下一步

1. **深度网络训练未跑**：SVNN 属第 4–7 周；本版交付传统基线、同尺度对照接口，
   以及 2026-12-02 补齐的 sample/gt 样本库（§10），训练与权重留待第 4–7 周。
2. **真实 SLC 收益有限**：Sentinel-1 IPF 已做方位加权且过采样有限，SVA 主要带来整体
   幅度下降（实测 mean |I| 32.7→30.4），无真值只能定性；第 5–7 周需补独立场景适配与失败案例。
3. **MATLAB 批次启动受限（不影响调用）**：规划方案 §六.1 的函数封装已交付并在共享
   GUI 会话中实跑通过（`sva_selftest` 5 项全过，见 §2.3）；本机 `matlab -batch` 的
   `License -5201` 只限制命令行批次启动。第 8 周 Streamlit 集成时经共享会话调用
   `sva_2d` 即可，不再需要另写薄封装。
4. **邻近弱目标幅度偏低约 30%**：经典 SVA/最小幅度约束类方法的共性问题，交由
   SVNN（MEC 监督）或 CNN+RSVA（幅度补偿）路线解决。
5. **固定窗未做相干增益补偿**：表中峰值保持为原始二维相干增益；实际工程会归一化，
   但 PSLR/ISLR/W3 均为比值，不受影响。

---

## 10. SVNN 的 sample/gt 样本库（2026-12-02 补齐）

**生成脚本**：`scripts/make_svnn_samples.py`（纯 NumPy/SciPy，无需 MATLAB；在本仓库根执行）。

### 10.1 官方数据契约（不可改）

| 项 | 要求 | 来源 |
|---|---|---|
| 键名 | `sample`（带旁瓣 1D 幅度剖面）/ `gt`（干净剖面） | `third_party/SVNN/dataset.py` |
| 形状/类型 | `(512, 1)` float32 —— `permute(1,0)` 后才是 Conv1d 要的 `(1,512)` | `dataset.py` + `svnn.py` |
| 目录 | 相对 SVNN 进程 cwd：`data/train/{sample,gt}/`、`data/val/{sample,gt}/` | `dataset.py` 硬编码 |
| 文件名 | `0.mat … N-1.mat` **连续**（`len(os.listdir)` 生成索引） | `dataset.py` |
| 值域 | 峰值归一到 1（网络输出经 `F.normalize(inf)` 也是峰值 1） | `svnn.py` |

### 10.2 样本物理

- 与 V0.1 同一带限模型：FFT 长 512、矩形频谱支撑 64 → **Q=8 倍过采样**，
  `sample` 来自 `|sinc(n/Q)|` 主瓣 + 自然 −13.26 dB 旁瓣（含低电平复噪声）。
- `gt` 是**同一硬件分辨率**下的稀疏真值：每个散射点用幅度 FWHM `0.886·Q` 的高斯主瓣表示，
  无 sinc 旁瓣；幅度取真实散射强度，因此落在强目标旁瓣里的弱目标被保留 —— 直接针对
  经典 SVA 低估弱目标约 30% 的缺陷。
- 三类场景轮换：孤立强点 / 强弱邻近（弱目标 −12…−30 dB）/ 多点稀疏（3–6 点），
  每 scene 8 条剖面，方向标记 range/azimuth（物理同构）。

### 10.3 划分与防泄漏

`SIM_SL_0001…0010` → train（80 对），`SIM_SL_0011…0012` → val（16 对），
已登记进 `scene_inventory.csv` 并由 `make_scene_split.py` 固化到 `scene_split.json`。
同一 scene 的 8 条剖面固定同集合；唯一真实景 `S1A_20250303T140022_072E7E` 仍是唯一
test，不生成本样本库的 train/val 对，只保留作定性评估。`dataset_index.csv` 每行带
`scene_id`/`split`，`--check` 逐行核对划分文件。

### 10.4 落盘与复现

- 规范目录：`data/processed/sidelobe/svnn/{train,val}/{sample,gt}/0.mat…`（仓库 `.gitignore`
  忽略 `data/processed/**`，属可复现运行产物，不上传）；
- 部署目录：`third_party/SVNN/data/{train,val}/{sample,gt}/`（同样被忽略），脚本自动复制，
  使官方 `train.py` 在 `third_party/SVNN` 下直接可用。

```bash
.venv/Scripts/python.exe scripts/make_scene_split.py        # 场景划分（已登记，通常无需重跑）
.venv/Scripts/python.exe scripts/make_svnn_samples.py       # 生成 96 对 + 部署
.venv/Scripts/python.exe scripts/make_svnn_samples.py --check
cd third_party/SVNN && ../../.venv/Scripts/python.exe train.py -e 2 -b 4 -c workdir/ -fl 5
```

> Windows 上 `train.py` 的 DataLoader 默认 `num_workers=8`，若多进程加载卡住，
> 把 `dataset.py`/`train.py` 里的 `num_workers` 临时调到 0–2；这不改变样本格式。

### 10.5 验收（实跑）

- `--check` **PASS**：编号连续、键/形状/类型正确、`gt` 旁瓣能量比 `sample` 低
  **54.9–68.0 dB**、主瓣宽度比 0.989–1.105、train/val 场景零重叠。
- 官方 `BasicDataset` 读回：train 80 / val 16，`__getitem__` 给出 `(1,512)`；
  `svnn(filter_length=5)` 前向 `(4,1,512) → (4,1,512)` 全有限。
- `verify_io_and_split.py --net split` / `--net svnn`：**全部通过**。

> 注意：`verify_io_and_split.py --net svnn` 里的演示张量是 `(512,)` 1D，只为验证网络保长；
> 真正落盘的训练样本必须是 `(512,1)`，否则 `BasicDataset.permute(1,0)` 会失败。
