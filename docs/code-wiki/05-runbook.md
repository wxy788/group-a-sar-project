# 05 · 运行方式（Runbook）

> 所有命令默认在**仓库根**执行；MATLAB 命令除外，已单独标注。
> Windows PowerShell 环境，路径含中文目录时请保留引号。
>
> **可移植性**：文中的 `D:\study\SAR`、`.venv\Scripts\python.exe`、
> `data/raw/Sentinel-L0条带/.venv/Scripts/python.exe` 均为本机环境示例；
> clone 后把仓库根与解释器路径换成本地实际值，或直接改用符合根
> `requirements.txt` 的 `python`（旁瓣抑制 V0.1 与自聚焦样本脚本均可用通用命令运行）。

---

## 0. 前置检查

```powershell
# 1) 确认三套 Python 可用
.venv\Scripts\python.exe -V                                  # 3.12.x
envs\pafnet\Scripts\python.exe -V                            # 3.11.x
"data\raw\Sentinel-L0条带\.venv\Scripts\python.exe" -V        # 3.12.x

# 2) 确认数据在位
Test-Path "data\raw\S1A_S2_SLC__1SDV_20250303T140022_20250303T140047_058141_072E7E_5C22.SAFE"
Test-Path "data\raw\S1A_S2_RAW__0SDV_20250303T140022_20250303T140047_058141_072E7E_7DD0"

# 3) 确认 MATLAB Engine 可导入
.venv\Scripts\python.exe -c "import matlab.engine; print('engine ok')"
```

---

## 1. 环境准备

```powershell
# 主环境
.venv\Scripts\python.exe -m pip install -r requirements.txt

# 解码环境（若已存在可跳过）
"data\raw\Sentinel-L0条带\.venv\Scripts\python.exe" -m pip install `
  -r src\imaging\sentinel_l0_toolkit\requirements.txt

# PAFnet 环境（Python 3.11）
envs\pafnet\Scripts\python.exe -m pip install torch torchvision
envs\pafnet\Scripts\python.exe -m pip install torchbox==1.1.27 torchsar==1.1.4
```

---

## 2. Level-0 RAW 解码（MATLAB）

```matlab
% 先 cd 到 src/imaging
cd('D:/study/SAR/src/imaging')

% 小块（4000 行，含 IQ 校正 + SWST 对齐 + 3 ROI）
read_level0('RawRoot', ...
  'D:/study/SAR/data/raw/S1A_S2_RAW__0SDV_20250303T140022_20250303T140047_058141_072E7E_7DD0', ...
  'Polarization', 'VV');

% 整景（磁盘模式，约 10 GiB，不做 IQ 校正）
read_level0('RawRoot', ...
  'D:/study/SAR/data/raw/S1A_S2_RAW__0SDV_20250303T140022_20250303T140047_058141_072E7E_7DD0', ...
  'Polarization', 'VV', 'Full', true);

% 自定义 ROI：[row col h w]，相对读出块
read_level0('RawRoot', '...', 'Polarization', 'VV', ...
  'ROIs', {[200 100 1024 1024], [2000 200 1024 1024], [4000 300 1024 1024]});
```

产物：`data/processed/level0/level0_vv_start1_n4000_raw.mat`、`..._corrected.mat`、
`..._params.json`、`roi/roi_k.mat|png`。

---

## 3. Level-1 SLC 读取（Python）

```powershell
"data\raw\Sentinel-L0条带\.venv\Scripts\python.exe" src\imaging\read_slc.py `
  --safe_dir "data/raw/S1A_S2_SLC__1SDV_20250303T140022_20250303T140047_058141_072E7E_5C22.SAFE" `
  --polarization VV --row0 6000 --row1 8048 --col0 6000 --col1 8048
```

Python 内调用：

```python
from read_slc import read_slc
slc, params = read_slc(SAFE, 'VV', row0=6000, row1=8048, col0=6000, col1=8048)
```

> 边缘有零行/零列，取块时避开；demo 从第 6000 行/列开始。

---

## 4. RD 成像 + PSF 基线（MATLAB）

### 4.1 直接运行

```matlab
cd('D:/study/SAR/src/imaging')
week3_imaging
```

### 4.2 经 Python 连共享会话（推荐，绕过 License -5201）

```powershell
# 第 1 步：GUI MATLAB 命令窗口执行一次
#   matlab.engine.shareEngine

# 第 2 步：仓库根执行
.venv\Scripts\python.exe src\imaging\run_week3_engine.py
```

**输出**

| 类别 | 路径 |
|---|---|
| 数据表 | `data/processed/data_description_table.md|.csv` |
| 聚焦图 | `data/processed/real_focused.mat`、`results/figures/real_focused_amplitude.png` |
| 报告 | `data/processed/real_focused_report.json` |
| 仿真 | `data/processed/simulation/sim_single.mat`、`sim_multi.mat` |
| 指标 | `results/figures/metrics_validation.csv` |
| 日志 | `src/imaging/week3_run_diary.txt` |

**验收通过标准**：单点/多点定位误差 ≤ 1 px、主瓣宽度偏差 ≤ 10%。

---

## 5. 自聚焦基线（MATLAB）

```powershell
# GUI MATLAB: matlab.engine.shareEngine
.venv\Scripts\python.exe src\autofocus\run_autofocus_engine.py
# 或指定会话名
.venv\Scripts\python.exe src\autofocus\run_autofocus_engine.py MATLAB_96368
```

MATLAB 内等价：

```matlab
cd('D:/study/SAR/src/autofocus')
week3_autofocus
```

**输出**

| 类别 | 路径 |
|---|---|
| 案例 | `data/processed/autofocus/cases/af_case_E*.mat` |
| 训练/验证样本（96 对，纯仿真） | `data/processed/autofocus/samples/train/`、`val/af_sim_*.mat` |
| test 定性样本（24 对，真实景） | `data/processed/autofocus/samples/test/af_pair_*.mat` |
| 样本索引（含 `scene_id`/`split`/`source`） | `data/processed/autofocus/dataset_index.csv` |
| 报告 | `data/processed/autofocus/autofocus_week3_report.json` |
| 指标 | `results/metrics/autofocus_metrics.csv` |
| 图 | `results/figures/autofocus_*.png` |

**耗时参考**：512×512 下 MEAF ≈ 28.6 s/例，PGA ≈ 0.064 s/例。

---

## 6. 数据划分

```powershell
# 由登记表生成权威划分
.venv\Scripts\python.exe scripts\make_scene_split.py

# 只做完整性/泄漏检查（不写文件）
.venv\Scripts\python.exe scripts\make_scene_split.py --check

# 自定义比例与随机种子
.venv\Scripts\python.exe scripts\make_scene_split.py --ratio 70,15,15 --seed 2020
```

产物：`data/splits/scene_split.json`（当前 `train=[]`、`val=[]`、`test=[S1A_20250303T140022_072E7E]`）。

> 新增场景：在 `data/splits/scene_inventory.csv` 追加一行后重跑；旧分配不会改变。

---

## 7. I/O 契约核验

```powershell
# 划分泄漏
.venv\Scripts\python.exe scripts\verify_io_and_split.py --net split

# SVNN 契约
.venv\Scripts\python.exe scripts\verify_io_and_split.py --net svnn

# PAFnet 契约（必须用 3.11 环境）
envs\pafnet\Scripts\python.exe scripts\verify_io_and_split.py --net pafnet
```

结果写 `data/splits/verify_report_<net>.json`；期望 `split` 无泄漏、`svnn` 5/5、`pafnet` 5/5。

---

## 8. PAFnet 训练 / 测试（第 4 周起）

```powershell
cd third_party\AutofocusSAR\PAFnet

# 训练（data.yaml 指定场景编号；pafnet.yaml 指定级数与卷积配置）
..\..\..\envs\pafnet\Scripts\python.exe train.py --config pafnet.yaml

# 测试
..\..\..\envs\pafnet\Scripts\python.exe test.py --config pafnet.yaml
```

关键超参：AdamW + StepLR、`--loss_type Entropy`、batch 8、1000 epochs、`cuda:1`。
本项目真实数据无 `ca` 真值，评估改用熵/对比度。

---

## 9.0 旁瓣抑制 V0.1 · 经典 SVA 与传统方法同尺度对照（Python + MATLAB，已交付）

```bash
# 一键复现（任一符合根 requirements.txt 的 Python 3.10+ 均可）
python src/sidelobe/run_v01.py
# 快速冒烟 / 跳过真实 SLC
python src/sidelobe/run_v01.py --quick --skip-real
# 21 项独立测试
python -m unittest discover -s tests -p "test_sidelobe_v01.py" -v
```

脚本打印 12 项验收并输出 `results/figures/sidelobe_v01_*.png`、
`results/metrics/sidelobe_v01_{metrics,equal_width}.csv|md|json`、
`data/processed/sidelobe/v01_*.mat`。其中 V0.1 的五张结果图与对照表已随仓库
提交（见根 `.gitignore` 的例外白名单），可用上述命令随时再生。
权威说明见 `src/sidelobe/README.md`，验收记录见 `docs/plan-sidelobe-20261108.md`。

### 9.0.2 MATLAB 函数与实跑核对（规划方案 §六.1）

命令行 `matlab -batch` 在本机报 `License Manager Error -5201`，必须走共享 GUI 会话：

```matlab
% 方式 A：直接在已打开的 GUI MATLAB 命令窗口
cd('D:/study/SAR/src/sidelobe')
sva_selftest                              % 5 项自检 + 与 Python 复数结果逐点比对
[out, aRange, aAz] = sva_2d(img, 'tapStep', 4);
```

```bash
# 方式 B：GUI MATLAB 先执行一次 matlab.engine.shareEngine，再由 Python 连接
python src/sidelobe/run_sva_engine.py
```

`sva_selftest` 输出 `results/metrics/sidelobe_matlab_crosscheck.json`；第 4 项核对
依赖 `data/processed/sidelobe/v01_single.mat`（先跑 `run_v01.py` 生成），缺失时自动跳过。
`run_sva_engine.py` 与 `run_autofocus_engine.py` 同一套调用约定，但**不调用
`eng.quit()`**，避免误关用户 GUI。2026-12-02 已按方式 B 实跑通过（5 项全过、
跨实现 1.63e−10），结果见 `results/metrics/sidelobe_matlab_crosscheck.json` 与
`docs/plan-sidelobe-20261108.md` §七。

故障排查补充：

| 现象 | 可能原因 | 处理 |
|---|---|---|
| SVA 旁瓣几乎没压下去 | `tap_step` 与过采样倍数 Q 不匹配 | 传 `tap_step=Q`；真实 SLC 用 `sva_oversampled(img, Q, decimate=False)` |
| 降采样回原网格后抑制变弱 | 抗混叠低通滤掉了空变滤波带外分量 | 保留 `decimate=False` 的过采样结果做定性适配 |
| 主瓣峰值 α=0.5（α 图中心亮点） | 抽头落在 sinc 第一零点、分母近零 | 保持默认 `null_guard=0.05`；`null_guard=0` 可复现 SVNN 官方行为 |
| 命令行 `matlab -batch` 报 -5201 | 本机许可模式限制，无法批次启动 | 用已打开的 GUI MATLAB 直接跑 `sva_selftest`，或 `shareEngine` 后走 `run_sva_engine.py` |
| MATLAB 版结果与 Python 对不上 | 方位向误用共轭转置 `'`、或 `tapStep` ≠ Q | 用 `.'`；传 `'tapStep', Q`；用 `sva_selftest` 第 4 项逐点核对 |

---

## 9. SVNN 推理 / 训练

```powershell
cd third_party\SVNN

# 用官方预训练权重推理
..\..\.venv\Scripts\python.exe inference.py `
  --model model\CP_epoch25.pth --data <输入.mat> --save <输出目录>

# 训练（数据放在 data/train/sample 与 data/train/gt）
..\..\.venv\Scripts\python.exe train.py
```

推理内部把复数信号按 512 长度分块，实部/虚部分别过网后合成。

---

## 10. GUI（尚未实现）

规划命令（实现后）：

```powershell
.venv\Scripts\streamlit.exe run src\gui\app.py
```

界面通过 MATLAB Engine 调用 `week3_imaging` / `week3_autofocus`，
MATLAB 侧仍需共享 GUI 会话。

---

## 11. 故障排查表

| 现象 | 可能原因 | 处理 |
|---|---|---|
| `RAW decoding failed` | 解码 venv base 失效 / 依赖缺失 | 修 `pyvenv.cfg`；重装 `sentinel_l0_toolkit/requirements.txt` |
| `License Manager Error -5201` | 沙箱直连 MATLAB | GUI MATLAB 执行 `matlab.engine.shareEngine` 后 `connect_matlab()` |
| `FileNotFoundError: *raw*vv*.dat` | 极化未指定（默认 HH） | 显式传 `--polarization VV` 或 `'Polarization','VV'` |
| 内存溢出 / 进程被杀 | 整景载入内存 | `Full=true`，用 `matfile()` 读块 |
| 聚焦图像方位模糊 | V 用了 `mean(v²)` | 改为 `median(sqrt(sum(v.^2)))` |
| 聚焦图像距离向异常 | 又做了一次距离压缩 | 不要用 `Read_Data_RD.m`；用 `week3_imaging.m` |
| PGA 输出被“拒绝” | 熵不劣化守卫触发（分布杂波） | 正常行为；换含孤立强散射体的块 |
| `ModuleNotFoundError: torchbox` | 用错环境 | 切到 `envs\pafnet` |
| `Scene split` 校验报泄漏 | 手工改了 `scene_split.json` | 重新由 `scene_inventory.csv` 生成 |
| MATLAB 脚本找不到函数 | 未 `cd` 到脚本目录 | `cd src/imaging` 或 `cd src/autofocus` |

---

## 12. 一次完整的“从零到结果”顺序

```
① 装环境（§1）
② 解码 L0 → corrected.mat（§2）
③ 跑 week3_imaging（§4）→ 真实聚焦图 + PSF 指标
④ 跑 week3_autofocus（§5）→ 自聚焦案例（不再生成训练样本）
④' 跑 scripts/make_af_samples.py → 纯仿真 train/val 样本 + 真实景归入 test
⑤ 跑 make_scene_split（§6）+ verify_io_and_split（§7）
⑤' 跑旁瓣抑制 V0.1（§9.0）→ SVA 结果图 / 传统方法对照表 / 验收报告
⑥ 用 ④ 的样本训练 PAFnet（§8）
⑦ 用 SLC 块训练/推理 SVNN（§9），网络输出接 `sidelobe.analyze_image` 补齐三列对比
⑧ 汇总 results/ 与 models/ 交付
```
