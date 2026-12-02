# Code Wiki · 哨兵 SAR 图像处理项目（A 组）

> 本目录是面向开发者的**代码百科**，用于回答「这套代码由什么组成、各部分如何协作、
> 关键函数在哪里、依赖什么环境、怎么跑起来」。
>
> 与 `docs/requirements.md`（需求）、`docs/plan-*.md`（任务计划）、
> `src/*/README.md`（模块手册）的分工：那些文档讲**要做什么 / 做得怎样**，
> 本 Wiki 讲**代码怎么组织、怎么调用**。
>
> 注：Wiki 中的绝对路径与 venv 位置是**本机示例**，clone 后按本地环境替换即可，
> 依赖清单以根 `requirements.txt` 为准，详见 `05-runbook.md` 开头的可移植性说明。

---

## 1. 项目速览

一句话：面向 **Sentinel-1 条带模式（SM, Stripmap）** 数据的 SAR 处理工程，
覆盖「Level-0 RAW 解码 → SLC 分块读取 → RD 成像 → 方位自聚焦 → 旁瓣抑制」全链路，
算法侧由 **MATLAB 传统基线** 与 **Python/PyTorch 深度网络** 双线构成。

| 模块 | 语言 / 运行时 | 当前状态 | 代码位置 |
|---|---|---|---|
| 成像与数据 | MATLAB + Python 3.12 | 第 1–3 周已交付，可运行 | `src/imaging/` |
| 深度自聚焦 | MATLAB 基线 + Python/PyTorch(PAFnet) | 传统基线已交付；网络侧待接入 | `src/autofocus/`、`third_party/AutofocusSAR/` |
| 深度旁瓣抑制 | Python/NumPy + **MATLAB 函数** 传统基线 + Python/PyTorch(SVNN) | V0.1 经典 SVA + 同尺度固定窗对照已交付，规划方案 §六.1 的 MATLAB 封装已补齐；网络侧待接入 | `src/sidelobe/`、`third_party/SVNN/` |
| 图形界面 | Streamlit + MATLAB Engine | 目录占位，计划第 8 周 | `src/gui/` |
| 数据管线 | Python 标准库 | 第 2 周已交付 | `scripts/` |

**当前数据现状**：仓库只登记了 **1 景**真实场景 `S1A_20250303T140022_072E7E`
（Sentinel-1A，SM，SDV = VV+VH），按场景固定划分被显式指定为 `test`，
因此 `train` / `val` 为空。所有训练集相关流程要等补充场景后才可用。

---

## 2. 文档地图

建议按顺序阅读；只想跑起来可直接跳 [05-runbook.md](05-runbook.md)。

| 文档 | 内容 | 适合谁 |
|---|---|---|
| [01-architecture.md](01-architecture.md) | 分层架构、三条主数据流、运行时拓扑、关键设计决策 | 想理解全局的人 |
| [02-modules.md](02-modules.md) | 每个目录/模块的职责、文件清单、模块间依赖矩阵 | 接手某一块开发的人 |
| [03-key-apis.md](03-key-apis.md) | 关键类与函数签名、参数、返回值、调用示例 | 要改代码/调接口的人 |
| [04-dependencies.md](04-dependencies.md) | 三套 Python 环境、MATLAB 依赖、第三方仓库、版本坑 | 搭环境/排障的人 |
| [05-runbook.md](05-runbook.md) | 从零到出结果的完整命令清单 + 故障排查表 | 要跑实验的人 |
| [06-data-contracts.md](06-data-contracts.md) | 输入产品、中间产物、MAT 变量、张量形状、指标口径 | 做数据/训练对接的人 |

---

## 3. 仓库快照

```
D:\study\SAR\                     ← 仓库根（Git: main）
├── README.md                     项目总览与周次进展
├── requirements.txt              根 Python 依赖（基础线）
├── .gitignore                    忽略 data/raw、envs、third_party、权重等
├── docs/                         需求、计划、周报、文献、本 Wiki
├── data/
│   ├── raw/                      原始产品（L0/L1/SLC）+ 解码 venv（不入库）
│   ├── processed/                解码块、聚焦图、自聚焦样本、参数 JSON
│   └── splits/                   场景登记表与权威划分
├── src/
│   ├── imaging/                  read_level0.m / read_slc.py / week3_imaging.m
│   │   └── sentinel_l0_toolkit/  助教工具包（MATLAB + Python 解码器）
│   ├── autofocus/                week3_autofocus.m + run_autofocus_engine.py
│   ├── sidelobe/                 Python: sva.py / windows.py / metrics.py / simulate.py / run_v01.py
│   │                             MATLAB: sva_1d.m / sva_2d.m / sva_oversampled.m / sva_selftest.m
│   │                             Engine: run_sva_engine.py（V0.1 双实现）
│   └── gui/                      （占位 .gitkeep）
├── scripts/                      make_scene_split / verify_io_and_split / download_s1_data
├── third_party/                  AutofocusSAR(PAFnet)、SVNN（官方仓库克隆，不入库）
├── envs/pafnet/                  PAFnet 专用 Python 3.11 环境（不入库）
├── models/                       训练权重与配置（权重文件被忽略）
├── results/figures|metrics/      图与指标（产物被忽略）
└── tests/                        （占位 .gitkeep）
```

**交付节奏**：第 1–2 周完成数据读取与场景划分；第 3 周完成 RD 成像与
自聚焦传统基线（MEAF/PGA）；第 4 周起接入 PAFnet / SVNN 网络与 GUI。

---

## 4. 三条最短路径

```powershell
# ① 读 SLC 复数块（最快验证数据链路，仓库根执行）
data/raw/Sentinel-L0条带/.venv/Scripts/python.exe src/imaging/read_slc.py `
  --safe_dir "data/raw/S1A_S2_SLC__1SDV_20250303T140022_20250303T140047_058141_072E7E_5C22.SAFE" `
  --polarization VV --row0 6000 --row1 8048 --col0 6000 --col1 8048

# ② RD 成像 + PSF 基线（MATLAB 中 cd 到 src/imaging 后）
week3_imaging

# ③ 自聚焦基线（先在 GUI MATLAB 执行 matlab.engine.shareEngine，再在仓库根）
.venv\Scripts\python.exe src\autofocus\run_autofocus_engine.py
```

---

## 5. 名词表

| 词 | 含义 |
|---|---|
| SM / Stripmap | Sentinel-1 条带模式，方位向波束固定指向 |
| L0 / RAW | 未聚焦的仪器 I/Q 回波（含标定、噪声、缺失 PRI 的零行） |
| SLC | Single Look Complex，已聚焦的单视复数产品 |
| RD | Range-Doppler 成像：距离压缩 → RCMC → 方位压缩 |
| RCMC / SRC | 距离徙动校正 / 二次距离压缩 |
| MEAF | Minimum Entropy Autofocus，最小熵自聚焦 |
| PGA | Phase Gradient Autofocus，相位梯度自聚焦 |
| PAFnet | 无监督方位相位误差估计网络（本项目自聚焦选型） |
| SVNN | 空间变旁瓣抑制网络（本项目旁瓣抑制选型） |
| PSLR / ISLR | 峰值旁瓣比 / 积分旁瓣比 |
| SDV | 双极化 VV+VH 产品标识（本数据即此类型） |
