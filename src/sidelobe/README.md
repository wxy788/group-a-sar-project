# src/sidelobe · 旁瓣抑制模块 V0.1（经典 SVA + 同尺度固定窗对照）

> 对应规划方案 `哨兵SAR图像干扰处理项目规划方案_缩减版.docx` §四（阶段三）、§五 第 3 周、
> §七.2（指标口径）。本版为**传统算法基线**，供第 4–7 周的 SVNN 网络在同一尺度下对照。
> 版本：`0.1.0`（`src/sidelobe/__init__.py`）。

---

## 1. 目录

```
src/sidelobe/
├── __init__.py       # 公共 API 与版本号
├── sva.py            # 经典 SVA（复数空变加权），1D/2D/自动过采样入口
├── windows.py        # 固定窗族（rect/Hamming/Hann/Blackman）+ 频谱加窗 + 强度/带宽校准
├── metrics.py        # PSLR/ISLR/-3 dB 主瓣宽度/峰值；16× sinc 插值；剖面提取
├── simulate.py       # 点目标复数频谱合成、三场景、MAT/npy 读写辅助
├── run_v01.py        # 一键复现：实验 → 图 → 对照表 → 验收 → 报告
└── README.md         # 本文件
tests/test_sidelobe_v01.py   # 21 项独立测试（unittest，无额外依赖）
```

依赖：`numpy`、`scipy`、`matplotlib`（均为根 `requirements.txt` 已有项）。**不需要 PyTorch**。

---

## 2. 运行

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
| 任务与验收记录 | `docs/plan-sidelobe-20261108.md` |

---

## 9. 已知局限与下一步

1. **深度网络未纳入**：SVNN 属第 4–7 周；本版只交付传统基线与同尺度对照接口。
2. **真实 SLC 收益有限**：Sentinel-1 IPF 已做方位加权且过采样有限，SVA 主要带来整体
   幅度下降（实测 mean |I| 32.7→30.4），无真值只能定性；第 5–7 周需补独立场景适配与失败案例。
3. **规划方案 §六.1 要求 MATLAB 函数封装**：本版按 `src/sidelobe` 目录约定先交付
   Python/NumPy 实现（与 SVNN 同语言便于对照）；第 8 周 Streamlit 集成时再补 MATLAB 薄封装。
4. **邻近弱目标幅度偏低约 30%**：经典 SVA/最小幅度约束类方法的共性问题，交由
   SVNN（MEC 监督）或 CNN+RSVA（幅度补偿）路线解决。
5. **固定窗未做相干增益补偿**：表中峰值保持为原始二维相干增益；实际工程会归一化，
   但 PSLR/ISLR/W3 均为比值，不受影响。
