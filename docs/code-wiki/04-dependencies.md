# 04 · 依赖关系

## 1. 运行时矩阵

| 环境 | 路径 | Python | 用途 | 关键依赖 |
|---|---|---|---|---|
| 主环境 | `.venv/`（仓库根） | 3.12 | SVNN、`read_slc.py`、`scripts/*`、`run_*_engine.py` | `requirements.txt` |
| PAFnet 环境 | `envs/pafnet/` | 3.11 | PAFnet 训练/测试 | `torchbox 1.1.27`、`torchsar 1.1.4` |
| 解码环境 | `data/raw/Sentinel-L0条带/.venv/` | 3.12 | `decode_s1_raw.py` | `sentinel1decoder==2.1.0`、`scipy==1.18.1`、`h5py==3.16.0`、`hdf5storage==0.2.2` |
| MATLAB | 本机安装 | — | 成像、自聚焦基线、RD 参考实现 | MATLAB R2024a/R2024b + MATLAB Engine for Python |

> 三套 Python **不可合并**：解码器锁定旧版 scipy/h5py；PAFnet 依赖 torchbox/torchsar 且按 3.11 验证。

---

## 2. 根 `requirements.txt`

```
# 深度学习
torch>=2.0
torchvision>=0.15

# 科学计算与可视化
numpy>=1.23
scipy>=1.9
matplotlib>=3.6
pandas>=1.5
Pillow>=9.0
tqdm>=4.64
pyyaml>=6.0

# 界面
streamlit>=1.25

# SLC 读取
tifffile>=2023.0
```

注释中列出的**可选/模块专属**（默认未启用）：

- `torchbox`、`torchsar` —— PAFnet 官方依赖；
- SVNN 依赖以官方仓库 `requirements` 为准；
- MATLAB Engine for Python —— 由 MATLAB 安装目录提供，非 pip 安装：

```powershell
<MATLAB>/extern/engines/python> python setup.py install
```

---

## 3. 解码环境 `sentinel_l0_toolkit/requirements.txt`

| 包 | 版本 | 说明 |
|---|---|---|
| `sentinel1decoder` | `==2.1.0` | 与 `decode_s1_raw.py` 的 `REQUIRED_DECODER_VERSION` 严格匹配 |
| `scipy` | `==1.18.1` | 锁定版本（含 cp312 编译包） |
| `h5py` | `==3.16.0` | MAT v7.3 写入 |
| `hdf5storage` | `==0.2.2` | MATLAB 结构体兼容写盘 |

**重建命令**

```powershell
<python3.12> -m venv data/raw/Sentinel-L0条带/.venv
data/raw/Sentinel-L0条带/.venv/Scripts/python.exe -m pip install `
  -r src/imaging/sentinel_l0_toolkit/requirements.txt
```

> 已知坑：原 venv 的 `pyvenv.cfg` 曾指向不存在的 `codex-runtimes` base，
> 导致 `RAW decoding failed`。修复方式是把 `home`/`executable` 重指向本机
> uv 管理的 CPython 3.12.14；版本一致后 cp312 编译包 ABI 兼容，无需重装。

---

## 4. PAFnet 依赖（`envs/pafnet`）

| 项 | 版本/位置 | 说明 |
|---|---|---|
| Python | 3.11 | 官方代码验证版本 |
| `torchbox` | 1.1.27 | 需手动安装 |
| `torchsar` | 1.1.4 | 需手动安装 |
| 代码 | `third_party/AutofocusSAR/PAFnet/` | 官方仓库克隆（不入库） |
| 权重/日志 | 训练时写入 | `models/`、`results/` |

安装顺序建议：先装 CPU 版 torch，再手动装 torchbox/torchsar，最后跑
`scripts/verify_io_and_split.py --net pafnet` 验证导入与张量契约。

---

## 5. SVNN 依赖（`.venv`）

| 项 | 位置 | 说明 |
|---|---|---|
| 代码 | `third_party/SVNN/` | 官方仓库克隆 |
| 预训练权重 | `third_party/SVNN/model/CP_epoch25.pth` | 可直接推理 |
| 数据 | `third_party/SVNN/data/train/sample|gt/*.mat` | `BasicDataset` 约定 |
| 依赖 | 官方 `requirements` | 以仓库为准 |

依赖 `numpy`、`torch`、`scipy`（读 `.mat`）、`Pillow`/`matplotlib`（可视化）。

---

## 6. MATLAB 依赖

| 脚本 | 依赖 |
|---|---|
| `week3_imaging.m` | 仅内置：`fft2/ifft2/imagesc/jsondecode/save/jsonencode` 等，**无工具箱** |
| `week3_autofocus.m` | 仅内置：`fft/ifft/fminsearch/optimset/imagesc/jsonencode`，**无工具箱** |
| `src/sidelobe/sva_*.m` | 仅内置：`fft2/ifft2/fftshift/inputParser/complex/jsonencode/assert`，**无工具箱**；复数 double 计算，与 Python complex128 对齐 |
| `read_level0.m` | `read_s1_raw` 及工具包 `.m`，间接依赖 Python 解码环境 |
| `doppler_geo_parameter.m` | 需 `readstruct`（R2020b+）与 `interp1/vecnorm` |
| `Read_Data_RD.m` | 需 `SARPara` 参数模板（`设置SAR系统参数和成像参数.txt`） |

**MATLAB Engine 版本**：必须与本机 MATLAB 版本一致；本项目实测 R2024a/R2024b。

---

## 7. 依赖关系图

```
                        ┌────────────────────┐
                        │ MATLAB R2024a/b    │
                        │  + Engine for Python│
                        └─────────┬──────────┘
                                  │
        ┌─────────────────────────┼──────────────────────────┐
        │                         │                          │
┌───────▼────────┐      ┌─────────▼──────────┐     ┌─────────▼─────────┐
│ week3_imaging  │      │ week3_autofocus    │     │ gui (计划)        │
│ week3_imaging  │      │ run_autofocus_     │     │ Streamlit         │
│ + toolkit .m   │      │ engine.py          │     │ + Engine          │
└───────┬────────┘      └─────────┬──────────┘     └───────────────────┘
        │                         │
        │ 调用                     │ 调用
┌───────▼────────┐      ┌─────────▼──────────┐
│ decode_s1_raw  │      │ data/processed/    │
│ (3.12 venv)    │      │ autofocus/samples  │
└───────┬────────┘      └─────────┬──────────┘
        │                         │ 读样本
        │ 写 MAT                   │
┌───────▼────────┐      ┌─────────▼──────────┐
│ data/processed │      │ PAFnet (3.11 venv) │
│ /level0        │      │ + torchbox/torchsar│
└───────┬────────┘      └─────────┬──────────┘
        │                         │
        │ 读块                     │ 输出
┌───────▼────────┐      ┌─────────▼──────────┐
│ read_slc.py    │      │ results/ models/   │
│ (3.12 venv)    │      └────────────────────┘
└───────┬────────┘
        │ 输出块
┌───────▼────────┐      ┌────────────────────┐
│ SVNN (3.12)    │◀─────│ data/processed/slc │
│ + tools.py     │      └────────────────────┘
└────────────────┘
```

---

## 8. 版本兼容与已知坑

| 坑 | 现象 | 处理 |
|---|---|---|
| 解码 venv base 失效 | `RAW decoding failed` | 修 `pyvenv.cfg` 的 `home`/`executable` 指向真实 3.12 |
| Python 版本混用 | `ModuleNotFoundError` / ABI 错误 | 严格按 §1 矩阵：PAFnet 用 3.11，其余 3.12 |
| MATLAB License -5201 | 直连 `matlab.engine.start_matlab()` 失败 | GUI MATLAB 执行 `matlab.engine.shareEngine`，Python `connect_matlab()` |
| 整景 L0 载入内存 | 约 10.27 GiB 溢出 | `Full=true` 走磁盘模式（`LoadIntoMemory=false`） |
| `Read_Data_RD.m` 二次压缩 | 图像散焦/错误 | 本数据已距离压缩，改用 `week3_imaging.m` |
| `mean(v²)` 求速度 | V≈4385 m/s，方位失焦 | 用 `median(sqrt(sum(v.^2)))`（≈7594 m/s） |
| 极化默认 HH | 找不到 measurement 文件 | SDV 产品必须显式传 `VV`/`VH` |
| `torchbox`/`torchsar` 缺失 | PAFnet 导入失败 | 在 `envs/pafnet` 中手动安装指定版本 |
| `Chunk` 选项 | PAFnet 输入时间轴断裂 | 该选项已禁用，勿使用 |
