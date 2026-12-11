# `spin2k` 开发规格说明书（SPEC.md）

## 1. 项目目标与定位

开发一个轻量级 Python 命令行工具 `spin2k`，专门辅助 CP2K 磁性体系的原子初始猜测设置。用户提供结构文件并指定离子/自旋信息，spin2k 生成 CP2K 的 `MAGNETIZATION` 或 `&BS` 配置，减少手动查原子序号、拆分磁性子晶格和计算 `NEL` 的工作量。

项目边界：spin2k 负责结构读取、磁序候选生成、初猜数值计算、输入片段/模板生成与必要校验；CP2K 负责实际 DFT 计算。任务调度、自动电子结构分析和磁基态预测不属于项目目标。

核心能力覆盖：
1. **自动磁序拆分**：从 `.cif` / `POSCAR` / `.xyz` 等晶体结构出发，自动枚举或按规则拆分铁磁（FM）、反铁磁（AFM）及自定义亚晶格，并重命名原子别名（如 `Fe_A`、`Fe_B`）。
2. **双模式初猜生成**：同时支持 CP2K 的 **`MAGNETIZATION` 模式**（默认主力）与 **`&BS`（Broken Symmetry）模式**（精细控价态/自旋态）。
3. **初猜与输入校验**：按 CP2K 的初始猜测定义计算 `NEL`、`MAGNETIZATION` 和全局 `MULTIPLICITY`，避免手工填写导致的语法冲突或数学错误。
4. **模块化输出**：支持输出独立的 CP2K `@INCLUDE` 片段、注入用户骨架模板、或纯终端计算器模式（快速查询 `&BS` 写法）。

---

## 2. 技术栈与项目结构

* **Python 版本**：`>= 3.10`
* **包管理与构建**：`uv` + `pyproject.toml`（Hatchling 构建后端），配置 CLI 入口 `spin2k`
* **核心依赖**：
  * `pymatgen`：晶体结构读取、对称性分析与 `MagneticStructureEnumerator` 磁序枚举
  * `typer` + `rich`：现代 CLI 参数解析与终端表格美化输出
  * `pytest`：自动化单元测试

建议目录结构：

```text
spin2k/
├── pyproject.toml
├── README.md
├── src/
│   └── spin2k/
│       ├── __init__.py
│       ├── cli.py           # Typer 命令行入口
│       ├── ions.py          # 中性原子参考电子排布与常用离子/配体预设库
│       ├── calculator.py    # &BS NEL、MAGNETIZATION 初猜值、全局 MULTIPLICITY 计算
│       ├── sublattice.py    # 磁序亚晶格划分（enumerate / fm / axis-layers / indices）
│       └── writer.py        # CP2K 语法块（&KIND / &COORD / &CELL / &DFT 片段）与模板渲染
└── tests/
    ├── test_calculator.py   # &BS、MAGNETIZATION、MULTIPLICITY 核心数值测试
    ├── test_sublattice.py   # 亚晶格划分与别名重命名测试
    └── test_writer.py       # 生成文本语法约束与互斥校验测试
```

---

## 3. CP2K 磁性初猜物理与语法硬约束（开发必读）

代码实现必须严格遵守以下 CP2K 底层规则，**不得凭经验臆测**：

### 3.1 `MAGNETIZATION` 与 `&BS` 严格互斥
* 在同一个 `&KIND` 代码块中，`MAGNETIZATION` 与 `&BS ... &END BS` **绝对不能同时出现**（CP2K 运行时会直接报错）。
* 程序必须在最终渲染前执行断言检查，确保任何 `&KIND` 块最多只启用其中之一。

### 3.2 `&BS` 块的精确数学定义
CP2K 在生成 UKS 初猜时，对 `&ALPHA` 和 `&BETA` 分别基于“中性原子该亚层的**总电子数**”执行闭壳层计算，最后将结果除以 2 赋给对应自旋通道。因此，对于任意电子亚层 $(N, L)$（主量子数 $N$，角量子数 $L \in \{0:s, 1:p, 2:d, 3:f\}$）：

* **计算公式**：
  $$\text{NEL}_{\alpha} = 2 \times N_{\text{target}, \alpha} - N_{\text{neutral}}$$
  $$\text{NEL}_{\beta} = 2 \times N_{\text{target}, \beta} - N_{\text{neutral}}$$
* **反向自检恒等式**（代码必须内置校验）：
  $$\frac{N_{\text{neutral}} + \text{NEL}_{\alpha}}{2} = N_{\text{target}, \alpha}, \quad \frac{N_{\text{neutral}} + \text{NEL}_{\beta}}{2} = N_{\text{target}, \beta}$$
* **反铁磁相反自旋（Spin-Down）处理**：将目标电子数中的 $N_{\text{target}, \alpha}$ 与 $N_{\text{target}, \beta}$ 互换即可（等价于将 `&ALPHA` 与 `&BETA` 块的 `NEL` 列表互换）。
* **反常基态与奇数亚层**：中性参考电子数 $N_{\text{neutral}}$ 必须遵循中性原子实际基态（例如 `Cr` 为 $3d^5 4s^1$、`Cu` 为 $3d^{10} 4s^1$、`Mn` 为 $3d^5 4s^2$）。由于公式中乘以 2，即便 $N_{\text{neutral}}$ 为奇数（如 `Mn` 的 $3d^5$），只要目标电子数为整数，算出的 `NEL` 依然是精确整数（如 $+5$ / $-5$）。
* **配体离子支持**：在 `&BS` 模式下，允许可选地同时为配体（如 `O2-`：$2p^4 \to 3\alpha + 3\beta$，即 `ALPHA/BETA` 均填 `NEL +2, L 1, N 2`）生成 `&BS` 块，也可以通过参数关闭（仅对磁性金属设置 `&BS`）。
* **中性参考与赝势一致**：CP2K 实际使用赝势文件头的 `elec_conf` 作为中性参考。内置表与 `GTH_POTENTIALS` 一致；`POTENTIAL_UZH` 中 Cr（q14：$3d^4 4s^2$）、Cu（q11：$3d^9 4s^2$）不同，需在文档中提示。
* **语法**：每个 `&ALPHA`/`&BETA` 必须以对应的 `&END ALPHA`/`&END BETA` 结束，渲染后的文本需通过节配对校验（CP2K 遇到不匹配的 `&END` 会直接终止）。

### 3.3 `MAGNETIZATION` 模式的初猜规则
* CP2K 的 `KIND/MAGNETIZATION` 是原子初始猜测参数：设置值为 $M$ 时，向 alpha 通道增加 $M/2$ 个电子，并从 beta 通道移除 $M/2$ 个电子。
* spin2k 对内置离子预设使用：
  $$\text{MAGNETIZATION} = \text{direction} \times M_{\text{true}}$$
  其中 $\text{direction} \in \{+1,-1,0\}$，$M_{\text{true}}$ 为预设中的未成对电子数。不执行中性原子最大未成对电子数截断。
* 该值只用于构造原子初始猜测，不约束 SCF 收敛后的局域磁矩。
* `MAGNETIZATION` 与 `&BS` 均依赖 `SCF_GUESS ATOMIC`。若模板显式指定其他 `SCF_GUESS`，程序应提示用户；`RESTART` 模式仅在没有可用重启文件、回退到原子初猜时才会使用这些设置。
* CP2K 按 s→p→d→f 顺序，把 $\pm M/2$ 放进中性参考中第一个“电子数与空穴数都大于 $|M|/2$”的未满壳层。若该壳层不是预设中携带自旋的壳层（如 `Cu2+` 落在 4s），程序应提示改用 `&BS`；若找不到这样的壳层，CP2K 会报错。
* 在 `MAGNETIZATION` 模式下，非磁性闭壳层配体（如 O、S、Cl）无需生成任何磁矩设置。

### 3.4 全局 `MULTIPLICITY` 与 `UKS` 规则
* **计算公式**：
  $$\text{MULTIPLICITY} = \left\vert{} \sum_{i \in \text{cell}} \text{direction}_i \times M_{\text{true}, i} \right\vert{} + 1$$
* 全局 `MULTIPLICITY` 根据用户指定的离子预设和磁序方向计算，与 CP2K 初猜关键词的具体写法无关。
  * 示例：铁磁（FM）$\text{Fe}_2\text{O}_3$（12 个 $\text{Fe}^{3+}$，18 个 $\text{O}^{2-}$），每个 Fe 使用 `MAGNETIZATION +5` 时，全局 `MULTIPLICITY` 为 $\vert{}12 \times 5\vert{} + 1 = 61$。
  * 示例：反铁磁（AFM）$\text{Fe}_2\text{O}_3$（6 个 `Fe_A` 朝上 + 6 个 `Fe_B` 朝下），全局 `MULTIPLICITY` 为 $\vert{}6 \times 5 - 6 \times 5\vert{} + 1 = 1$。
* 只要体系包含磁性原子，即使全局 `MULTIPLICITY == 1`（反铁磁开壳层单重态），`&DFT` 中也必须显式写入 `UKS .TRUE.`。

### 3.5 `&KIND` 别名与 `&COORD` 一致性
* 不同自旋方向的同种元素必须拆分为不同别名（默认命名规范：`{El}_A` 表示自旋朝上、`{El}_B` 表示自旋朝下；若存在多价态或多亚晶格，可扩展为 `{El}_1_A` 等）。
* 每个重命名后的 `&KIND {Alias}` 块内，**必须显式包含 `ELEMENT {El}`**（例如 `&KIND Fe_A` 下必须写 `ELEMENT Fe`），否则 CP2K 无法识别元素类型。
* `&COORD` 中的每行元素符号必须与 `&KIND` 别名严格一一对应。

---

## 4. 核心模块详细设计

### 4.1 `ions.py`：内置电子组态与预设库
定义数据结构 `IonPreset`（使用 `dataclass` 或 `pydantic`）：
* `name: str`（如 `"Fe3+_HS"`）
* `element: str`（如 `"Fe"`）
* `formal_charge: int`（如 `+3`）
* `true_unpaired: int`（预设的自旋极化大小，如 `5`）
* `neutral_shells: dict[tuple[int, int], int]`（中性参考亚层，如 `{(3, 2): 6, (4, 0): 2}`）
* `target_up_shells: dict[tuple[int, int], tuple[int, int]]`（自旋朝上时的 `(alpha, beta)` 目标占据，如 `{(3, 2): (5, 0), (4, 0): (0, 0)}`）

**至少内置以下常见预设**：
* **3d 过渡金属**：`Ti3+`, `V3+`, `V4+`, `Cr3+`, `Mn2+_HS`, `Mn3+_HS`, `Mn4+`, `Fe2+_HS`, `Fe2+_LS`, `Fe3+_HS`, `Fe3+_LS`, `Co2+_HS`, `Co2+_LS`, `Co3+_HS`, `Co3+_LS`, `Ni2+`, `Ni3+_LS`, `Ni3+_HS`, `Cu2+`
* **常见配体（用于 `&BS` 可选配体电荷初猜）**：`O2-`, `S2-`, `F-`, `Cl-`, `N3-`
* `MAGNETIZATION` 初猜值由 `direction × true_unpaired` 直接给出；不需要单独维护中性原子磁矩上限表。

**自定义解析器**：
支持用户通过字符串覆盖或定义库外离子，例如：
`--custom-bs "Fe:3d=5/0,4s=0/0"`（自动解析 `s/p/d/f -> L=0/1/2/3`，并从内置中性表查 `neutral_shells` 计算 `NEL` 与 `true_unpaired`）。

### 4.2 `sublattice.py`：磁序亚晶格划分策略
输入 `pymatgen.core.Structure`，输出一个或多个带位点磁矩标签的 `MagneticOrdering` 对象（包含名称如 `FM`、`AFM_1`、带别名的原子列表与方向 `+1/-1/0`）。支持 4 种策略：

1. **`fm`**：将所有指定磁性元素全部设为 `+1`（不拆分 `_A`/`_B`，或统一使用原元素名）。
2. **`enumerate`（基于 `pymatgen.analysis.magnetism.MagneticStructureEnumerator`）**：
   * 传入目标磁性元素的初始磁矩，自动枚举对称性不等价的 FM 与 AFM 磁序。
   * 暴露参数 `--max-orderings`（默认 `5`）和 `--no-supercell`（通过 `transformation_kwargs` 控制是否允许扩胞，避免默认扩出超大晶胞）。
   * 兼容 `pymatgen` 不同版本下 `ordered_structures` 属性及 `magmom` 站点属性读取。
3. **`axis-layers`（按晶轴分层交替，极适合层状氧化物与赤铁矿等体系）**：
   * 指定晶轴 `--axis c`（或 `a`/`b`）与层间距容差 `--layer-tol`（默认 `0.05` 分数坐标或按 Å 指定），先将磁性原子沿该轴聚类成层，再支持按周期性边界合并首尾半层（或按 `--pattern "+-"` / `"++--"` 交替赋值）。
4. **`indices`（手动指定序号）**：
   * 接收 1-based（默认，对齐 GaussView/VESTA/Multiwfn）或 0-based 的原子索引字符串（支持区间语法如 `1,3,5,28-30`），显式指定 `--up` 和 `--down` 两组原子序号。
   * 校验：两组序号不得重叠，且所选索引必须全部属于目标磁性元素，否则报错。

### 4.3 `writer.py`：CP2K 文件渲染与模板注入
支持两种输出模式：

1. **`snippet` 模式（默认，推荐搭配 CP2K `@INCLUDE`）**：
   * 为每种磁序生成独立目录（如 `out/FM/`、`out/AFM_1/`），内含：
     * `dft_spin.inc`：`UKS .TRUE.` 与 `MULTIPLICITY <val>`
     * `subsys_spin.inc`：完整的 `&CELL`、`&COORD`（使用重命名后的别名）、以及所有 `&KIND` 块（包含 `ELEMENT`、可配置的 `BASIS_SET` 和 `POTENTIAL` 占位符或用户传入值，以及 `MAGNETIZATION` 或 `&BS`）。
     * `summary.json` / `summary.md`：记录该磁序的原子映射表（原始序号 -> 新别名 -> 方向）、`NEL` 验算过程、全局 `MULTIPLICITY`。
2. **`template` 模式（`--template base.inp`）**：
   * 读取用户现有的 CP2K 输入骨架文件，支持替换占位符：`{{UKS}}`、`{{MULTIPLICITY}}`、`{{CELL}}`、`{{COORD}}`、`{{KINDS}}`，直接生成可提交的完整 `.inp` 文件。
   * 同时支持通过 `--basis`（如 `--basis Fe=DZVP-MOLOPT-SR-GTH,O=DZVP-MOLOPT-SR-GTH`）和 `--potential`（如 `--potential Fe=GTH-PBE-q16,O=GTH-PBE-q6`）自动填充 `&KIND` 中的基组与赝势。

---

## 5. CLI 命令接口设计

### 5.1 `spin2k calc-bs`（纯终端 `&BS` 计算器）
无需结构文件，直接计算并打印 `&BS` 代码块与数学验算过程：
```bash
# 使用内置预设（默认同时输出自旋朝上与朝下）
spin2k calc-bs Fe3+_HS --both
spin2k calc-bs O2-

# 使用自定义轨道占据
spin2k calc-bs --custom "Mn:3d=5/0,4s=0/0"
```

### 5.2 `spin2k inspect`（结构与原子编号检视）
快速查看 `.cif` / `POSCAR` 展开后的 1-based 原子编号、分数坐标及沿 $c$ 轴的分层预览，替代“Multiwfn 转 `.gjf` + GaussView 查号”：
```bash
spin2k inspect Fe2O3_Hematite.cif --element Fe --sort-axis c
```

### 5.3 `spin2k generate`（端到端生成输入文件）
```bash
# 1. 自动枚举 FM / AFM 并用 MAGNETIZATION 模式生成（推荐日常默认）
spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --strategy enumerate \
  --mode mag \
  --out ./runs_mag

# 2. 切换为 &BS 模式，同时为 O2- 生成 &BS 块，并注入个人模板
spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --ligand O=O2- \
  --strategy enumerate \
  --mode bs \
  --template my_pbe.inp \
  --out ./runs_bs

# 3. 手动指定 1-based 原子序号生成特定反铁磁构型
spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --strategy indices \
  --up "1,3,5,28-30" \
  --down "7,9,11,13,15,17" \
  --mode bs \
  --out ./afm_manual
```

### 5.4 `spin2k list-ions`
以 Rich 表格列出所有内置离子/配体预设、中性参考电子组态、目标占据和对应 `NEL`。

---

## 6. 验收标准与必须通过的单元测试（Golden Test Cases）

在 `tests/` 中必须编写并全部通过以下核心用例（`pytest` 全绿）：

1. **`test_bs_o2_minus`**：
   * 输入：`O2-`（中性 $2p^4$，目标 $3\alpha, 3\beta$）
   * 期望：`&ALPHA` 与 `&BETA` 均为 `NEL +2`, `L 1`, `N 2`，验算 `(4+2)/2 == 3`。
2. **`test_bs_fe3_hs_up_and_down`**：
   * 输入：`Fe3+_HS`（中性 $3d^6 4s^2$，目标 $3d: 5\alpha/0\beta, 4s: 0\alpha/0\beta$）
   * 期望 `Fe_A`（朝上）：`&ALPHA` 为 `NEL +4 -2`, `L 2 0`, `N 3 4`；`&BETA` 为 `NEL -6 -2`, `L 2 0`, `N 3 4`。
   * 期望 `Fe_B`（朝下）：`&ALPHA` 为 `NEL -6 -2`；`&BETA` 为 `NEL +4 -2`。
3. **`test_bs_odd_neutral_shell_mn2_hs`**：
   * 输入：`Mn2+_HS`（中性奇数 $3d^5 4s^2$，目标 $3d: 5\alpha/0\beta, 4s: 0\alpha/0\beta$）
   * 期望朝上：`&ALPHA` 为 `NEL +5 -2`；`&BETA` 为 `NEL -5 -2`（全部为精确整数，无浮点误差）。
4. **`test_bs_anomalous_neutral_cr3`**：
   * 输入：`Cr3+`（反常中性基态 $3d^5 4s^1$，目标 $3d: 3\alpha/0\beta, 4s: 0\alpha/0\beta$）
   * 期望朝上：`&ALPHA` 为 `NEL +1 -1`；`&BETA` 为 `NEL -5 -1`。
5. **`test_magnetization_and_multiplicity`**：
   * 测试 `Fe3+_HS` 在 `mag` 模式下输出 `MAGNETIZATION +5` / `-5`。
   * 测试 `Co3+_HS` 在 `mag` 模式下输出 `MAGNETIZATION +4` / `-4`。
   * 测试 12 个 `Fe3+_HS` + 18 个 `O` 晶胞：FM 构型 `MULTIPLICITY 61`，AFM 构型 `MULTIPLICITY 1` 且包含 `UKS .TRUE.`。

6. **`test_mutual_exclusivity_and_element_tag`**：
   * 解析所有渲染输出的 `&KIND` 块，断言：
     * 绝不同时包含 `MAGNETIZATION` 与 `&BS`。
     * 所有重命名别名（如 `&KIND Fe_A`、`&KIND Fe_B`）内部均显式包含 `ELEMENT Fe`。
     * `&COORD` 中出现的全部原子标签均在 `&KIND` 块中有定义。
7. **`test_indices_parser_validation`**：
   * 验证 `"1,3,5,28-30"` 正确解析为 1-based `[1, 3, 5, 28, 29, 30]`。
   * 验证 `--up` 与 `--down` 存在交集或选到非目标元素（如选到 O）时抛出明确异常。

---

## 7. 给开发 Agent 的执行约束

1. **优先保证核心计算逻辑纯净无副作用**：`ions.py` 与 `calculator.py` 不应强依赖 `pymatgen`，确保即使纯 Python 环境下也能导入计算 `&BS`。
2. **明确类型注解**：所有核心函数与数据类均需完整添加 Python Type Hints。
3. **验证闭环**：完成代码编写后，必须运行 `uv run pytest -v` 确保全部测试通过，并实际运行一遍 `spin2k list-ions` 和 `spin2k calc-bs Fe3+_HS --both` 检查终端输出格式无误。
