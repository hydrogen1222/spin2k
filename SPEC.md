# spin2k 规格说明（SPEC.md）

## 定位

小脚本：只生成 CP2K 的 `&BS` 原子初猜。不处理 `MAGNETIZATION`、基组/赝势、输入模板，也不自动枚举磁序。

输入：结构文件、磁性离子预设（`--ion Fe=Fe3+_HS`）、自旋朝上/朝下的原子编号（`--up`/`--down`，1-based，按文件顺序）。
输出：改名后的 `&COORD`（`SCALED .TRUE.`，标签 `Fe_up`/`Fe_down`）、每个标签一个 `&KIND`（只含 `ELEMENT` 和 `&BS`），以及头部注释中的 `MULTIPLICITY`。

## 代码结构

```text
src/spin2k/
├── ions.py   # 中性参考组态表、离子预设、自定义占据解析
├── bs.py     # NEL 计算、&BS 渲染、MULTIPLICITY
└── cli.py    # list-ions / bs / generate
```

## 物理规则

1. **NEL**：CP2K 对每个亚层、每个自旋通道取 $(N_\text{neutral}+\text{NEL})/2$ 个电子构造原子初猜，所以
   $\text{NEL}_\alpha = 2N_\alpha - N_\text{neutral}$，$\text{NEL}_\beta = 2N_\beta - N_\text{neutral}$。
   自旋朝下的原子交换 α、β。两个通道 NEL 都为 0 的亚层省略。
2. **语法**：`&BS` 内 `&ALPHA`、`&BETA` 都必须以对应的 `&END ALPHA`、`&END BETA` 结束；CP2K 遇到不匹配的 `&END` 会终止。
3. **MULTIPLICITY** $= |\sum_i s_i\, n_{\text{unpaired},i}| + 1$，$s_i=\pm1$。AFM 单重态也要 `UKS .TRUE.`。CP2K 会按 MULTIPLICITY 把初猜缩放到对应的 α/β 电子数。
4. **中性参考**：CP2K 实际用赝势文件头的 `elec_conf`。内置表与 `GTH_POTENTIALS` 一致（含 Cr $3d^5 4s^1$、Cu $3d^{10} 4s^1$）；`POTENTIAL_UZH` 中 Cr q14 为 $3d^4 4s^2$、Cu q11 为 $3d^9 4s^2$，需在文档中提示。

## 校验

- `--up`、`--down` 不重叠、不越界，只能选磁性元素的原子。
- 给了 `--up`/`--down` 时，磁性元素的每个原子都必须被指定；都不给时全部朝上（FM）。
- 同一元素不能给两次 `--ion`。

## 必须通过的测试

- `O2-`：α、β 均为 `NEL +2`（2p）。
- `Fe3+_HS` 朝上：α `NEL +4 -2`，β `NEL -6 -2`（`L 2 0`，`N 3 4`）；朝下交换。
- `Mn2+_HS`：α `+5 -2`，β `-5 -2`。`Cr3+`：α `+1 -1`，β `-5 -1`。
- 赤铁矿 12 Fe：FM 的 MULTIPLICITY 为 61，6 上 6 下为 1；输出的所有节都正确闭合。
