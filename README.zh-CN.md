# 跨数据库晶体结构分析流程

[English](README.md) · **简体中文**

本工作流从稀土合金及氢化物的标准化晶体结构出发，完成来源内去重、跨库重叠分析、储氢材料家族识别、母相与氢化物配对及能量比较。使用者可以用自己的结构记录和参考原型独立运行。

稀土合金及氢化物研究案例涵盖 15 个晶体结构数据库和 3 个实验合金数据集。[研究案例结果](#研究案例结果)单独存放在 `RE_census.sql` 中。运行工作流无需该文件。

开发工作流代码时使用了 DeepSeek-V4.1-Flash 作为辅助工具。

## 工作流

结构记录 → 来源内聚类与跨库匹配 → 骨架判型与母相配对 → 覆盖统计和能量审计

| 阶段 | 脚本 | 分析内容 |
|---|---|---|
| A | `workflow.py`、`structure_matching.py` | 元素范围、实际占位、合金与氢化物分类 |
| B | `structure_matching.py` | 维度判定、周期结构匹配、按组成划分校准集和完全链接聚类 |
| C | `prototypes.py`、`framework.py`、`analyze.py` | 位点角色、结构家族、母相配对、元素共现、H/M、实验覆盖和原生凸包分层 |
| D | `structure_matching.py`、`energy.py` | 跨库联合聚类、分元素形成能偏移和 Yb 计算协议比较 |

### 运行方法

推荐使用 **Python 3.12**。在仓库根目录依次执行以下命令，安装依赖并运行 12 项晶体学对照测试。

```sh
python -m pip install -r requirements.txt
python analysis/structure_matching.py
```

本仓库包含分析代码、参考模板和晶体学对照测试，不随附原始数据库记录或数据下载脚本。请自行获取并标准化源数据，准备结构文件 `blocks.jsonl.gz` 和本地参考原型目录 `aflow_catalog`，并指定尚不存在的工作目录 `work`。

```sh
python analysis/workflow.py blocks.jsonl.gz aflow_catalog work
python analysis/analyze.py work --output analysis_tables
```

`workflow.py` 将每簇的代表记录、家族判定和配对证据写入 `work/`。`analyze.py` 直接读取该目录，在 `analysis_tables/` 生成统计表。能量审计只使用来源报告的形成能，排除 `derived=true` 的补算值。大规模组成分组内的逐对匹配可能需要较长时间和较多磁盘空间。

### 研究案例的运行参数

以下命令加入实验合金记录和标注结构对，用于实验覆盖分析和匹配阈值校准。

```sh
python analysis/workflow.py blocks.jsonl.gz aflow_catalog study_work --experiments alloys.jsonl.gz --benchmark pairs.jsonl.gz
python analysis/analyze.py study_work --output study_tables --census-fraction-decimals 10
```

两个附加输入均可选。上述示例在计算化学计量距离时，将计算库一侧的原子分数保留 10 位小数。省略 `--census-fraction-decimals` 可使用完整浮点精度。

### 分析规则

- **结构代表。** 默认的 `--representative medoid` 在每个来源内的结构簇中，选取与其他成员的 RMS 距离之和最小的成员。并列时按输入顺序决定。可选的 `--representative energy` 模式仅在全簇能量齐全且可比时按 `selection_energy`（eV/atom）取最低值。能量缺失，或几何代表与最低值相差不超过 1e-8 eV/atom 时，保留几何代表。每次运行每簇只导出一个代表。
- **Yb 能量审计。** 选定结构代表后，将 Alexandria 记录按 2017–2019 年和 2021–2025 年分组，无日期的 1D、2D 记录归入后一组。核验各 Yb 位点的 Bader 电子数后，在每组内按约分化学式选取来源报告的最低形成能，再对共享化学式比较原生凸包分类。
- **氢化物家族。** 优先保留去氢骨架的独立判型证据。缺乏独立证据时，仅当通过几何验证的母相所识别出的结构原型一致且归属唯一，才继承衍生家族标签。例如，母相同时直接匹配 GaRh3Y2 时，单凭 MgCu2 衍生关系无法认定氢化物属于 Laves 家族。几何配对单独判定。富镁分类按金属位点的组成计算。

### 输入格式

- **晶体结构。** `blocks.jsonl.gz` 每行是一个 JSON 数组，包含所有来源中约分组成相同的终态记录。同一来源的不同发布批次需合并，并保持稳定的输入顺序。ELEMENTA 和 OMat24 的各优化任务取最后一个可用帧。每条记录包含 `source`、`id`、可为空的 `formation_energy`、布尔值 `derived`、晶格长度 `a,b,c`（Å）、晶格角 `alpha,beta,gamma`（度）、位点标签 `els` 和三维分数坐标 `frac`。混合占位示例为 `Ni:0.75,Co:0.25`。使用能量选取模式时，仅对已核实身份且能量可比的终态记录填写 `selection_energy`。同一来源的名称应保持一致，例如 `Materials Project`、`OMat24` 和 `JARVIS-DFT`。
- **能量。** Alexandria、OQMD、CAMD2022 和 Materials Project 需提供 `native_hull`（eV/atom）。Alexandria 中含 Yb 的结构还需提供逐位点的 Bader 电子数 `yb_charges`、年份 `year`（无日期的低维批次可为空）、维度 `dimension`（`3D`、`2D` 或 `1D`）和整数空间群编号 `space_group`。同空间群、同位点数的比较按化学式、空间群和位点数联合分组后取最低形成能。
- **参考结构。** AFLOW Prototype Encyclopedia 的子目录以原型标签命名，每个目录提供 `aflow.cif` 和含 `prototype`、`space_group_number` 的 `info.json`。所需标签见 `analysis/prototypes.py` 中的 `reference_pool`、`PARENT_RELATIONS`、`SUPERLATTICE` 和 `COMPETING_REFERENCES`。程序另用两组来自文献的结构参数和两种理想堆垛模型构建四个参考模板。也可用 JSON 文件按标签提供 `lattice`（3 × 3，Å）、`species`、`frac_coords` 和包含 `prototype`、`sg` 的 `meta`。
- **实验合金。** 每条符合范围且可解析的测量记录占一行 JSON，包含数据集名称 `collection` 和元素到正化学计量数的映射 `counts`。先展开括号内的基团。实验匹配将计量数保留 10 位小数后约分。母相检索则先去除 H，再以最小系数归一化并保留 4 位小数。距离阈值包含等号，数值容差为 1e-12。
- **匹配校准。** 每行 JSON 包含一对按来源证据标注的结构，字段为 `domain`、规范组成键 `key`、`label`（`positive`、`negative` 或 `uncertain`）以及两个结构对象 `first`、`second`。校准时跳过标为 `uncertain` 的结构对。同一组成键的结构对划入同一子集。程序计算 12 个阈值的校准曲线和对照结果，正式分析采用 RMS = 0.020。

## 研究案例结果

`RE_census.sql` 保存稀土合金及氢化物研究案例的结构清单，共 3,559,427 条记录，每条记录包含七个字段。

## 用于其他材料体系

研究人员可修改代码，用于自己关注的其他材料体系。建议根据研究对象调整元素筛选和组成判定规则，选择合适的参考原型与位点角色，并用代表性结构重新校准匹配阈值。

## 许可证

本项目代码采用 [MIT 许可证](LICENSE)。复制全部或实质性部分代码时，请保留原版权声明和许可声明。

原始数据和参考结构仍遵循各自来源的使用条款。
