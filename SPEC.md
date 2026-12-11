# spin2k 规格说明（SPEC.md）

## 定位

小脚本：只生成 CP2K 的 `&BS` 原子初猜。不处理 `MAGNETIZATION`、基组/赝势、输入模板，也不自动枚举磁序。

用法（单一命令，无子命令）：

```text
spin2k Fe3+_HS                      打印朝上、朝下两个 &BS 块
spin2k POSCAR Fe3+_HS               全部 Fe 朝上，写 spin_bs.inc
spin2k POSCAR Fe3+_HS --down 7-12   7-12 号 Fe 朝下，其余 Fe 朝上
spin2k --list                       列出全部离子预设
```

第一个参数是已存在的文件时视为结构文件，其后的参数都是离子预设（`Fe3+_HS`、`O2-`，或自定义 `Fe:3d=5/0,4s=0/0`）。
输出：改名后的 `&COORD`（`SCALED .TRUE.`，标签 `Fe_up`/`Fe_down`）、每个标签一个 `&KIND`（只含 `ELEMENT` 和 `&BS`），头部注释给出 `MULTIPLICITY`。

## 代码结构

```text
src/spin2k/
├── ions.py   # 中性参考组态表、离子预设、自定义占据解析
├── bs.py     # NEL 计算、&BS 渲染、MULTIPLICITY
└── cli.py    # 单一命令：打印 &BS / 写结构文件 / --list
```

## 物理规则

1. **NEL**：CP2K 对每个亚层、每个自旋通道取 $(N_\text{neutral}+\text{NEL})/2$ 个电子构造原子初猜，所以
   $\text{NEL}_\alpha = 2N_\alpha - N_\text{neutral}$，$\text{NEL}_\beta = 2N_\beta - N_\text{neutral}$。
   自旋朝下的原子交换 α、β。两个通道 NEL 都为 0 的亚层省略。
2. **语法**：`&BS` 内 `&ALPHA`、`&BETA` 都必须以对应的 `&END ALPHA`、`&END BETA` 结束；CP2K 遇到不匹配的 `&END` 会终止。
3. **MULTIPLICITY** $= |\sum_i s_i\, n_{\text{unpaired},i}| + 1$，$s_i=\pm1$。AFM 单重态也要 `UKS .TRUE.`。CP2K 会按 MULTIPLICITY 把初猜缩放到对应的 α/β 电子数。
4. **中性参考**：CP2K 实际用赝势文件头的 `elec_conf`。内置表与 `GTH_POTENTIALS` 一致（含 Cr $3d^5 4s^1$、Cu $3d^{10} 4s^1$）；`POTENTIAL_UZH` 中 Cr q14 为 $3d^4 4s^2$、Cu q11 为 $3d^9 4s^2$，需在文档中提示。

## 校验

- `--down` 的编号不能重复、不能越界，只能选磁性元素的原子；未列出的磁性原子一律朝上。
- 同一元素只能给一个预设；结构模式下至少要有一个磁性离子。

## 必须通过的测试

- `O2-`：α、β 均为 `NEL +2`（2p）。
- `Fe3+_HS` 朝上：α `NEL +4 -2`，β `NEL -6 -2`（`L 2 0`，`N 3 4`）；朝下交换。
- `Mn2+_HS`：α `+5 -2`，β `-5 -2`。`Cr3+`：α `+1 -1`，β `-5 -1`。
- 赤铁矿 12 Fe：FM 的 MULTIPLICITY 为 61，6 上 6 下为 1；输出的所有节都正确闭合。
