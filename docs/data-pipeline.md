# 数据划分与 I/O 契约（第 2 周交付）

> 范围：第二周任务“按场景固定训练、验证和测试划分，核对标签与网络输入”。
> 配套脚本：`scripts/make_scene_split.py`、`scripts/verify_io_and_split.py`。
> 产物：`data/splits/scene_inventory.csv`（登记表）、`data/splits/scene_split.json`（权威划分）、`data/splits/verify_report_*.json`（核对报告）。

---

## 1. 按场景固定划分策略

### 为什么必须“按场景”而不是“按块/按像素”
两个网络都在**整景 SAR 图像**上提取训练样本（PAFnet 取 256×256 散焦块；SVNN 取沿方位/距离的 1D 剖面）。
若把这些块/剖面在 train/val/test 间**随机打散**，同一景的内容会同时出现在多个集合，
造成**数据泄漏**，测试指标虚高。因此划分的最小单元必须是 **scene（一次独立采集）**，
同一景产生的全部样本只能落在同一个集合。这正是 PAFnet 官方 `data.yaml` 的做法
（`trainid/validid/testid` 直接按场景文件编号分配）。

### 划分规则（确定性 + 可追加）
- **数据源**：`data/splits/scene_inventory.csv` —— 每个 scene 一行，含 `assigned_split` 列。
- **显式优先**：`assigned_split` 已填 `train/val/test` 的，生成器原样采用。
- **哈希补全**：留空的 scene 由 `sha256(seed:scene_id)` 按固定比例（默认 70/15/15）桶分配，
  结果完全可复现。
- **append-only**：新增场景时，旧 scene 的分配**永不改动**，只在尾部追加，从根上杜绝泄漏。
- **当前状态**：仅有 1 景真实数据 `S1A_20250303T140022_072E7E`（RAW+SLC 同一次采集），
  已显式保留为 **`test`**（两网络的真实泛化/定性评估集，不参与合成训练）。
  **2026-12-02 已补齐自聚焦合成场景**：追加 `SIM_AF_0001..0012` 共 12 个仿真场景
  （10 train / 2 val，显式分配），由 `scripts/make_af_samples.py` 基于 B1 同源带限 PSF
  生成，每个场景独立随机点目标布局；详见 §4.2。旁瓣抑制线的合成样本仍待第 4 周补充。

### 复现命令
```bash
# 由 inventory 生成 scene_split.json（纯标准库，任意 Python 3.8+）
python scripts/make_scene_split.py

# 仅做完整性/泄漏检查（不写文件）
python scripts/make_scene_split.py --check

# 加景后：在 scene_inventory.csv 追加一行，重新生成即可（旧分配不变）
```

---

## 2. 标签与网络输入契约

### 2.1 SVNN（旁瓣抑制，监督）—— 来自 `third_party/SVNN`
| 项 | 定义 |
|---|---|
| 训练输入 `sample` | 带旁瓣的 1D 幅度剖面（长度 512），`.mat` 键 `sample` |
| 监督标签 `gt` | 同长度、旁瓣被抑制的“干净”幅度剖面，`.mat` 键 `gt` |
| 数据布局 | `data/train/sample/*.mat` + `data/train/gt/*.mat`（val 同理） |
| 网络张量 | `(B, 1, L)`，1D 卷积；输入/输出**长度守恒** |
| 推理（真实 SLC） | 复数 `signal`(Na,Nr)，按 512 长度逐行（方位/距离分别）处理，
  实/虚部分别过网再合成复数输出（`inference.py`） |
| 损失 | `trainLoss`：误差项 `|pre-gt|` + 结构项 + 抑制项（抑制 `sam>gt` 区域） |
| 标签语义核对 | `sample` 旁瓣能量 **>** `gt` 旁瓣能量（输入更“脏”，标签更“净”） |

> 注：仓库 `dataset.py` 的 `BasicDataset` 直接 `net(sample)`，要求喂入 `(B,1,L)`；
> 本项目数据加载器需把每张 `.mat` 的 1D 剖面整理成 `(B,1,L)`，与仓库对接。

### 2.2 PAFnet（自聚焦，无监督）—— 来自 `third_party/AutofocusSAR/PAFnet`
| 项 | 定义 |
|---|---|
| 训练输入 | 散焦复数块 `(Na, Nr, 2)`（实部/虚部双通道），块尺寸 **256×256** |
| 数据文件 | `…_Defocused_Vr(…)_8000x256x256.h5`，键 `SI`(复数)、`ca`(相位系数)、`cr` |
| 训练监督 | **无**：以最小图像熵（Entropy）为损失，自聚焦无需成对标签 |
| 评估标签 `ca` | 真实方位相位误差多项式系数（如 `[2,3]` 次），仅供评估/可视化，
  **不参与训练损失** |
| 网络张量 | 输入 `(N,256,256,2)` → 输出 `(N,256,256,2)`，形状守恒；
  估计的 `ca` 形状 `(N, Ma)` |
| 真实数据说明 | 本项目的 Sentinel-1 真实 SLC 无 `ca` 真值，评估改用熵/对比度等指标 |

---

## 3. 核对结果（可运行验证）

`scripts/verify_io_and_split.py` 三模式，均写出 JSON 报告到 `data/splits/`：

```bash
python scripts/verify_io_and_split.py --net split    # 泄漏检查（纯标准库）
.venv/Scripts/python.exe        scripts/verify_io_and_split.py --net svnn   # SVNN 契约
envs/pafnet/Scripts/python.exe  scripts/verify_io_and_split.py --net pafnet # PAFnet 契约
```

最近一次核对（2026-12-02，`scripts/verify_io_and_split.py --net split`）：
- `split`：✅ 无跨集泄漏；✅ train/val/test 均非空（train=10 / val=2 / test=1 场景）。
- 样本级核对（`scripts/make_af_samples.py --check`）：✅ 索引 120 行与 `scene_split.json`
  逐行一致；train=80 / val=16 全部为 `simulated_b1`；test=24 全部为 `real_slc`。

历史核对（2026-10-29）：
- `split`：✅ 无跨集泄漏；⚠️ 当时 train/val 为空（待补充场景，符合设计）。
- `svnn`：✅ 5/5 —— 形状一致、float 幅度、前向保长、复数推理守恒、标签语义（sample 旁瓣 > gt）。
- `pafnet`：✅ 5/5 —— 输入 `(1,256,256,2)`、输出守恒、`ca(1,2)` 正确、熵为有限标量、聚焦后熵↓。

---

## 4. 后续衔接（第 3–4 周）

### 4.1 造训练样本
1. **自聚焦 ✅ 已完成（2026-12-02）**：`scripts/make_af_samples.py` 以 B1 同源带限 PSF
   生成 12 个独立仿真场景 → 96 对 256×256 散焦-参考样本（train 80 / val 16）。
2. **旁瓣抑制 ✅ 已完成（2026-12-02）**：`scripts/make_svnn_samples.py` 以带限点目标
   1D 剖面生成 12 个独立仿真场景 → **96 对** 512 长 `sample`(sinc 高旁瓣)/`gt`
   (同主瓣宽、保留弱目标的无旁瓣真值)，train 80 / val 16，按 `scene_id` 落集；
   文件名 `0.mat…` 连续编号，已部署到 SVNN 官方 `data/{train,val}/{sample,gt}/`。

### 4.2 样本 → 集合映射（✅ 已落地；原「待样本就绪后批量标注」已完成）
- 权威划分：`data/splits/scene_split.json`（由 `scene_inventory.csv` 经
  `scripts/make_scene_split.py` 生成，append-only，旧分配永不改动）。
- 统一索引：`data/processed/autofocus/dataset_index.csv`，每行带
  `scene_id` / `split` / `source`；`make_af_samples.py --check` 逐行核对两者一致。
- **真实景 24 对**（原 `week3_autofocus.m` 从 SM SLC 切片生成）已迁入
  `samples/test/`，`scene_id=S1A_20250303T140022_072E7E`、`split=test`，
  **只做定性评估，不参与训练**。这修正了此前「24 对用于第 4 周训练」会造成
  场景级泄漏的问题（用户 2026-12-02 选定方案）。
- **朝向归一（2026-12-03）**：这 24 对由 MATLAB v7.3 写出，h5py 读回是**转置**矩阵
  （与原始 SLC 窗口比对：转置后相对误差 3.9e-9、不转置 1.4e+00），方位向落到 `axis 0`，
  与 96 个 Python 仿真样本（方位 = `axis 1`）不一致 —— 混读评估会让 test 的散焦方向与
  训练相反。已用 `scripts/fix_af_real_samples.py` 就地转回并重写（原文件备份在
  `data/processed/autofocus/_legacy_matlab_orientation/`）。
  现在全部 120 对统一满足 `def = ifft(fft(ref, axis=1)·exp(−jφ), axis=1)`，
  `make_af_samples.py --check` 会把「方位是否在 axis 1」作为硬断言逐文件校验。
- `week3_autofocus.m` 第 4 节已改为不再生成训练样本、也不改写索引，避免重跑回退。

### 4.3 指标
3. 传统 PGA/SVA 与两网络的 PSLR/ISLR/熵对比（`results/metrics/`）。
