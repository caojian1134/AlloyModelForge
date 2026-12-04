# AlloyModelForge

[![English](https://img.shields.io/badge/English-0969DA?style=flat-square)](https://github.com/caojian1134/AlloyModelForge#readme) · **简体中文**

**面向 MD、DFT 与高通量工作流的合金原子计算模型构建与验证平台**

[![PyPI](https://img.shields.io/pypi/v/alloy-model-forge)](https://pypi.org/project/alloy-model-forge/)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-blue)](https://pypi.org/project/alloy-model-forge/)
[![Scientific validation](https://github.com/caojian1134/AlloyModelForge/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/caojian1134/AlloyModelForge/actions/workflows/tests.yml?query=branch%3Amain)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

AlloyModelForge 是一个本地优先（local-first）的开源科学软件，用于构建可供后续分子动力学（MD）、密度泛函理论（DFT）或其他原子模拟使用的初始合金结构。软件将单晶、多晶、多相、析出相、核–壳颗粒、缺陷、化学无序和短程有序（SRO/SQS）放在统一、可验证、可复现的模型规范中。

## 从 PyPI 安装

当前正式版为 **1.0.1**，要求 **Python 3.11 或以上**。以下命令均从正式 PyPI 安装或升级到当前 Python 环境可用的最新稳定版。发布文件和版本信息可在 [PyPI 项目页](https://pypi.org/project/alloy-model-forge/) 查看。

### 安装 Web、命令行和 Python API

```bash
python -m pip install --upgrade --index-url https://pypi.org/simple "alloy-model-forge[web]"
alloy-model-forge-web
```

在浏览器访问 [http://127.0.0.1:8765](http://127.0.0.1:8765)，从八个内置结构模板中选择一个开始建模。

### 安装命令行和 Python API

```bash
python -m pip install --upgrade --index-url https://pypi.org/simple alloy-model-forge
alloy-model-forge --help
```

用 `python -m pip show alloy-model-forge` 查看已安装版本。论文复现及 icet、OVITO 完整环境见 [科学环境与复现指纹](ENVIRONMENT.md)。

> [!IMPORTANT]
> AlloyModelForge 研究和验证的是**初始原子模型的构建**。势函数选择、能量最小化、退火、相稳定性、动力学演化和电子结构计算不属于本软件的研究范围。多晶界面和异相界面通常仍需在后续 MD/DFT 工作流中弛豫。

## 目录

- [从 PyPI 安装](#从-pypi-安装)
- [主要能力](#主要能力)
- [方法定位](#方法定位)
- [使用方式](#使用方式)
- [示例模型](#示例模型)
- [YAML 配置说明](#yaml-配置说明)
- [输出文件](#输出文件)
- [测试与科学验证](#测试与科学验证)
- [常见问题](#常见问题)
- [项目结构](#项目结构)
- [引用、贡献与许可证](#引用贡献与许可证)

## 主要能力

### 几何与微结构

- FCC、BCC、HCP 单晶；
- 任意正交长方体计算盒，不局限于正方体；
- 周期性 Voronoi 多晶与可复现随机取向；
- FCC/BCC 等按晶粒分配的多相多晶；
- 球、椭球、长方体、圆柱和层状析出区域；
- 同中心嵌套区域构建核–壳颗粒；
- 空位、指定位置间隙原子和三叉区标记；
- CIF、POSCAR 或其他 ASE 可读结构作为自定义晶胞模板。

### 化学无序与 SQS

- 严格整数元素数目的随机占位；
- AlloyModelForge Native SQS；
- 多近邻壳层 pair SRO/Warren–Cowley 优化；
- 晶粒、晶内、晶界、相界和三叉区的区域组成/SRO 约束；
- 任意方向性 SRO 约束；
- triplet 目标；
- 自适应退火温度、多次独立启动和提前停止；
- MILP 联合区域组成可行性检查；
- 可选 icet 和 sqsgenerator 后端，且不会静默替换算法。

### 验证与可视化

- 原子数、元素组成、相分数和区域分布；
- 最近邻距离、配位数、数密度、局部密度和 RDF；
- 周期接缝、短近邻、界面比例和晶粒统计；
- 核–壳径向相分数与结构有效性指标；
- OVITO CNA/PTM 分析；
- 按元素、晶粒、相、区域、界面、CNA 或 PTM 着色；
- OVITO Tachyon 高分辨率渲染和 OVITO Desktop 打开功能；
- EXTXYZ、LAMMPS data、POSCAR 和 CIF 往返读取检查；
- 随机种子、软件版本、依赖版本和结构 SHA-256 指纹记录。

## 方法定位

AlloyModelForge 使用统一的 YAML 规范构建复杂初始合金模型，并在构建时报告组成、几何、区域约束和结构验证结果。各组件承担以下功能。

| 组件 | 在 AlloyModelForge 中的作用 |
|---|---|
| ASE | 原子结构数据模型、晶体操作和格式读写 |
| OVITO | 独立 CNA/PTM 分析及期刊级渲染 |
| icet | 规则晶格 cluster-space SQS 可选后端 |
| sqsgenerator | 多组元规则晶格 SQS 可选后端 |
| Native SQS | 面向真实几何邻居、区域约束、多晶界面和核壳区域的内置优化方法 |

## 使用方式

### Web：适合新手与交互建模

Web 默认显示中文，右上角 `EN / 中文` 按钮可即时切换语言。推荐的新手流程为：

1. 从顶部载入一个结构模板；
2. 选择单晶、多晶或双相模型；
3. 设置长方体尺寸、周期方向、晶粒数量和随机种子；
4. 编辑晶体结构、晶格参数、元素组成和析出/核壳区域；
5. 选择 Random 或 Native SQS。安装相应依赖后也可选择 icet 或 sqsgenerator；
6. 设置几何清理、RDF 和输出格式。安装 OVITO 后可启用 CNA/PTM；
7. 构建模型并检查三维预览、验证指标和输出文件。

在“完整高级配置”中可生成、编辑并重新应用 YAML。通过这里配置的区域 SQS、方向性 SRO、triplet 和缺陷字段会保存在 YAML 中，同一个文件可用于命令行建模。

Web 任务默认保存在用户主目录下的 `.alloymodelforge/jobs`。在 PowerShell 中可指定其他目录：

```powershell
$env:ALLOYMODELFORGE_DATA_DIR="D:\alloy-model-forge-jobs"
alloy-model-forge-web --host 127.0.0.1 --port 8765 --no-browser
```

默认只监听 `127.0.0.1`，不会向公网提供服务。如果需要局域网访问，应自行配置主机防火墙和可信网络，不建议将当前本地服务直接暴露到互联网。

### CLI：适合复现、批处理和自动化

将 [fcc_rectangular_cell.yaml](https://raw.githubusercontent.com/caojian1134/AlloyModelForge/v1.0.1/examples/fcc_rectangular_cell.yaml) 保存到当前目录，然后运行：

```bash
# 估算模型规模
alloy-model-forge estimate fcc_rectangular_cell.yaml

# 构建模型
alloy-model-forge build fcc_rectangular_cell.yaml --output output/rectangular

# 独立验证已有模型
alloy-model-forge validate output/rectangular/model.extxyz output/rectangular/specification.yaml

# 查看工程元数据
alloy-model-forge project-info output/rectangular
```

当前参考结果包含 480 个原子，验证状态为 `PASS`，最近邻距离约为 2.546 Å。其他子命令和参数可用 `alloy-model-forge --help` 查询。

### Python API

```python
from alloymodelforge import build_model, load_specification

specification = load_specification("fcc_rectangular_cell.yaml")
result = build_model(specification)
result.write_outputs("output/rectangular-cell")
```

## 示例模型

从 [1.0.1 示例目录](https://github.com/caojian1134/AlloyModelForge/tree/v1.0.1/examples) 获取与当前正式版对应的 YAML。

| 文件 | 内容 | 适合用途 |
|---|---|---|
| `fcc_rectangular_cell.yaml` | 14.4 × 18.0 × 21.6 Å³ 标准 FCC 长方体 | 安装和格式检查 |
| `hcp_ti_single_crystal.yaml` | HCP Ti 单晶 | HCP 几何与 c/a 检查 |
| `fcc_polycrystal.yaml` | FCC 多晶 | 晶粒、晶界和随机取向 |
| `fcc_bcc_dual_phase.yaml` | FCC/BCC 双相多晶 | 相分配与相界验证 |
| `fcc_bcc_spherical_precipitate.yaml` | FCC 基体中的 BCC 球形析出相 | 析出区域验证 |
| `fcc_bcc_hcp_core_shell.yaml` | FCC 基体/BCC 壳/HCP 核 | 核–壳径向验证 |
| `fcc_cocrfeni_native_sqs.yaml` | CoCrFeNi FCC Native SQS | SRO 优化基准 |
| `fcc_polycrystal_region_sqs.yaml` | 多晶区域约束 SQS | 晶内/晶界联合约束 |
| `fcc_bcc_hcp_core_shell_directional_sqs.yaml` | 核壳、方向性和 triplet 联合案例 | 高级方法验证 |

## YAML 配置说明

最小配置示例：

```yaml
name: CoCrFeNi FCC example
random_seed: 19
box:
  lengths: [14.36, 14.36, 14.36]
  periodic: [true, true, true]
phases:
  - name: FCC
    structure: fcc
    lattice_parameter: 3.59
    fraction: 1.0
    composition: {Co: 0.25, Cr: 0.25, Fe: 0.25, Ni: 0.25}
grains:
  number: 1
  orientations: identity
chemistry:
  method: native_sqs
  neighbor_shells: 2
  steps: 10000
  restarts: 1
analysis:
  ovito_enabled: true
  methods: [cna, ptm]
  rdf_enabled: true
output:
  formats: [extxyz, lammps-data, vasp, cif]
```

关键原则：

- `box.lengths` 为三个正数，单位是 Å；
- 所有相的 `fraction` 之和必须为 1；
- 每个相的 `composition` 之和必须为 1；
- 相名必须唯一，析出区域通过相名引用目标相；
- 使用同一输入、软件版本和随机种子可复现模型；
- 对 SQS 方法，应保存优化前后目标值，而不应只根据元素着色图判断质量。

完整字段和高级约束可参考 [`examples/`](examples) 以及 [`docs/SRO_ALGORITHM_RESEARCH.md`](docs/SRO_ALGORITHM_RESEARCH.md)。

## 输出文件

| 文件 | 内容 |
|---|---|
| `model.extxyz` | 保留元素、晶粒、相、区域和结构标签的主结构文件 |
| `model.data` | LAMMPS data 文件 |
| `POSCAR` | VASP 结构文件 |
| `model.cif` | CIF 结构文件 |
| `specification.yaml` | 标准化后的完整输入规范 |
| `specification.json` | Web 任务的 JSON 输入规范 |
| `metadata.json` | 软件版本、结构指纹、SQS、OVITO 和验证元数据 |
| `validation.json` | 独立结构有效性报告 |
| `optimization-history.csv` | SQS 优化轨迹（启用时） |
| `output-roundtrip.json` | 各输出格式重新读取后的完整性检查 |

验证状态含义：

- `PASS`：所有预声明构建指标通过；
- `WARNING`：模型成功生成且没有结构错误，但存在需要解释的科学限制；
- `FAIL`：存在不可接受的组成、几何、输出或结构问题。

小尺寸随机取向多晶常因正交周期盒不完全共格、界面占比高或少量短近邻得到 `WARNING`。不要为了得到 `PASS` 而随意放宽阈值；论文模型应增大尺寸，并完整报告警告和后续弛豫要求。

## 测试与科学验证

以下脚本和自动化测试用于源码验证。请先按 [科学环境与复现指纹](ENVIRONMENT.md) 创建完整 Conda 环境。

### 快速回归测试

```powershell
conda run -n alloymodelforge-dev pytest -q
```

从 `v1.0.1` 标签发布时，GitHub Actions 在 Ubuntu（Python 3.11）与 Windows（Python 3.13）上均通过了 wheel 安装与建模检查。[发布验证记录](https://github.com/caojian1134/AlloyModelForge/actions/runs/47265634154)

### 固定结构复现检查

```powershell
conda run -n alloymodelforge-dev python scripts\reproducibility_check.py
```

该检查比较固定输入的原子数、组成、最小距离、验证状态和 SHA-256 结构指纹，可用于判断另一台电脑是否得到相同结果。

### Web 真实端到端测试

先在一个终端启动 Web：

```powershell
powershell -ExecutionPolicy Bypass -File scripts\run-web.ps1
```

再在另一个终端运行：

```powershell
conda run -n alloymodelforge-dev python scripts\validate_web_workflows.py
```

该脚本通过 Web API 提交八类结构，等待每个任务完成，并检查必需输出、原子预览、报告一致性和结构错误。报告写入 `validation-output/web-e2e/report.json`。

### 科学与期刊基准

```powershell
conda run -n alloymodelforge-dev python scripts\scientific_validation.py --output scientific-validation.json
conda run -n alloymodelforge-dev python scripts\ovito_gold_standard.py
conda run -n alloymodelforge-dev python scripts\publication_benchmark.py
conda run -n alloymodelforge-dev python scripts\journal_validation.py
```

这些脚本分别覆盖理想 FCC/BCC/HCP、SQS、CNA/PTM、复杂结构、文件往返、图像和性能数据。详细发表边界见 [`docs/PUBLICATION_WORKFLOW.md`](docs/PUBLICATION_WORKFLOW.md)。

### GitHub Actions

仓库包含 [`.github/workflows/tests.yml`](.github/workflows/tests.yml)。每次 push 和 pull request 会在 Windows 与 Ubuntu 创建 Conda 环境，执行无图形依赖的自动化测试、科学验证和期刊验证，并保存验证产物。真实 OVITO Tachyon 渲染测试需要兼容的 Vulkan/图形后端，因此不在 GitHub 托管运行器中执行，而保留在本地图形环境的完整验收链中。发布前应在 GitHub 仓库的 **Actions** 页面确认两个操作系统均通过。

## 常见问题

### Conda 环境创建较慢或依赖冲突

确认使用 `environment.yml`，不要混用 base、`.venv` 和项目环境。必要时可删除失败的 Conda 环境后重建：

```powershell
conda env remove -n alloymodelforge-dev
conda env create -f environment.yml
```

该命令会删除 Conda 环境，执行前确认环境名正确。

### Windows CLI 帮助文字出现乱码

```powershell
$env:PYTHONUTF8="1"
$env:PYTHONIOENCODING="utf-8"
alloy-model-forge --help
```

项目提供的 PowerShell 脚本已经设置这两个变量。

### Web 页面打不开

确认终端仍在运行，并检查：

```powershell
Invoke-RestMethod http://127.0.0.1:8765/api/health
```

端口被占用时使用 `alloy-model-forge-web --host 127.0.0.1 --port 8766 --no-browser`。

### 3D 查看器没有显示

先确认任务已完成并存在 `model.extxyz`，然后检查浏览器 WebGL、网络资源和控制台。即使交互组件不可用，结构文件、验证报告和 OVITO 离线渲染仍可独立使用。

### OVITO 分析不可用

```powershell
conda run -n alloymodelforge-dev python -c "import ovito; print(ovito.version_string)"
```

不要在同一环境混用 PyPI OVITO wheel 和 Conda OVITO，否则 Windows 可能出现 Qt/DLL 冲突。

### 为什么模型是 WARNING？

`WARNING` 通常表示模型可输出，但存在需要判断的条件，例如随机取向与正交周期盒不完全共格、模型太小、界面占比高或未弛豫界面有少量短近邻。建议增大模型、检查 OVITO 图像和数值指标，并在后续模拟前弛豫；不要只为消除警告而放宽科学阈值。

## 项目结构

```text
alloy-model-forge/
├── src/alloyforge/          # 核心模型、构建器、SQS、验证和 CLI
├── src/alloymodelforge/     # 公共 Python API
├── src/alloyforge_web/      # FastAPI 服务与中英文 Web 界面
├── examples/                # 可直接运行的 YAML 示例
├── tests/                   # 单元、集成和科学不变量测试
├── scripts/                 # 复现、Web E2E 和期刊验证脚本
├── benchmarks/              # 基准定义与结果规范
├── docs/                    # 方法、发表工作流和研究说明
├── .github/workflows/       # Windows/Linux 持续集成
├── environment.yml          # 权威 Conda 科学环境
├── pyproject.toml           # Python 打包与命令入口
├── CITATION.cff             # GitHub 引用元数据
├── CONTRIBUTING.md          # 贡献规范
└── LICENSE                  # MIT License
```

## 引用、贡献与许可证

如果 AlloyModelForge 对研究工作有帮助，请引用 [`CITATION.cff`](CITATION.cff)。论文正式发表或归档到 Zenodo 后，应将真实作者、版本、URL 和 DOI 写入该文件。

欢迎提交 issue 和 pull request。科学方法改动必须同时提供物理不变量、独立参考结果或可解释的数值基准；仅检查函数不报错或文件存在不足以证明模型科学有效。详细要求见 [`CONTRIBUTING.md`](CONTRIBUTING.md)。

AlloyModelForge 使用 [MIT License](https://github.com/caojian1134/AlloyModelForge/blob/main/LICENSE)。随 Web 界面分发的 [3Dmol.js 2.5.5](https://www.npmjs.com/package/3dmol/v/2.5.5) 许可证和打包声明位于 `src/alloyforge_web/static/`。

## 延伸文档

- [科学环境与复现指纹](ENVIRONMENT.md)
- [Native SQS 方法说明（英文）](docs/NATIVE_SQS_METHOD.md)
- [SRO 与 Native SQS 方法研究](docs/SRO_ALGORITHM_RESEARCH.md)
- [论文工作流与验收边界](docs/PUBLICATION_WORKFLOW.md)
- [版本发布记录](https://github.com/caojian1134/AlloyModelForge/releases/latest)
- [历史变更记录](CHANGELOG.md)
