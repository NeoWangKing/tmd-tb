# AGENT.md

给接手这个仓库的智能体看的工作手册。**先读完这一份再动手**，里面写的坑基本都是踩过的。

---

## 1. 这个项目在做什么

单层 MoS₂ 的电子结构与光学性质，全部自己写 C 实现，不依赖 LAPACK / numpy。
三个目标，按顺序推进：

1. **GW 能级的三能带紧束缚模型**：模型结构不动，只把 19 个参数重新拟合到 GW 准粒子能带。
2. **实现论文式 (6) 的 BSE 核**：
   `W^(d)_{cvk,c'vk'} = u(k−k') · I*_{c'k',ck} · I_{v'k',vk}`
3. **解式 (5) 得激子能级**：`E_cvk A + (1/V) Σ W A = E_M A`，与 VASP 的 BSE 结果（`MoS2-GWBSE-data/BSEEIGS.dat`）对照。

参照的论文是 Ridolfi, Lewenkopf, Pereira, PRB **97**, 205409 (2018)。
中文翻译在 `reference/PhysRevB.97.205409/`（不进仓库，见 `.gitignore`）。

**当前进度**：目标 1 已完成；目标 2 的代码写完但自检未通过（见第 7 节）；目标 3 未开始。

---

## 2. 仓库结构

```
build.sh            一把梭脚本：编译 + 算 + 作图，约 10 秒
Makefile            与 build.sh 等价，可按目标触发（make bands / fitting / kernel / plots）
compile_flags.txt   给 clangd 用（-Iinclude + PARAM_SET=2），改编译宏时同步改这里

include/            库（不是只放头文件，实现也在里面）
  tb.c/h            三能带紧束缚模型：H(k)、跳跃矩阵、SOC 块
  herm3.c/h          3×3 复厄米矩阵 Jacobi 对角化，返回本征值与本征矢
  mat.c/h            小型复数矩阵工具
  kpath.c/h          k 路径（M-Γ-K-M'-K' 与 Γ-K-M-Γ）
  gwdata.c/h         读 wannier90 能带 / VASP 数据
  strap.c/h          能带数据层：读写、排序、锚点、最小曲率拼接、粗糙度
  params.h           19 个模型参数。PARAM_SET=2 是 GW 拟合那一套，默认是文献那套
  config.h           全局开关（PATH_MODE / TRACK_BANDS 等）

src/                可执行程序
  main.c             算能带（宏切模型：NN / NNN / TNN / SOC / PATH_MODE）
  main_fitting.c     在 GW 能带上重拟合 19 个参数（坐标下降 + 步长减半）
  main_residual.c    拟合诊断：逐带 RMS、平移量、高对称点残差
  main_bse_kernel.c  式 (6) 的核矩阵（目标 2）
  main_soc_check.c   拼接算法在 SOC 简并数据上的验证

tools/
  main_reconnect_pbe.c   独立小工具：读一份能带表 → 最小曲率拼接 → 写出（可命令行指定锚点）

doc/
  theory.tex         理论文档（中文，ctexart），第七节就是目标 2 的完整推导
  fig/               文档插图脚本与产物

gnuplot/ img/        作图脚本与产物，按 TB / TB-reconnected / GW 分组
data/                程序输出的数据表与报告（**是跟踪的**，不是纯产物）
reference/           论文、翻译、组会幻灯片
```

---

## 3. 怎么跑

```sh
./build.sh              # 全部：编译 + 算能带 + 拼接 + 拟合 + 核矩阵 + 作图
make                    # 同上
make bands              # 只算能带
make fitting            # 只跑残差与拟合
make kernel             # 只跑式 (6)
make plots              # 只作图
make clean              # 清产物
```

单独编译某个程序（LSP / 调试用）：

```sh
clang -Wall -Wextra -std=c99 -O2 -I. -Iinclude -o bin/xxx src/xxx.c \
      include/mat.c include/tb.c include/herm3.c include/kpath.c \
      include/gwdata.c include/strap.c -lm
```

改完代码的验收标准：`./build.sh` 退出码 0、无 `[ERROR]`，且 `data/` 下关键表的数值没有意外变化。

---

## 4. 代码约定（务必遵守）

- 函数定义 Allman（`{` 另起一行），控制流 K&R（`if (...) {` 同行）。
- 循环写 `for (int i = 0; i < n; ++i)`，需要时用 `size_t`。
- 命名 snake_case 带模块前缀：`tb_init`、`strap_reconnect`、`gw_read`。
- 结构体 `typedef struct { ... } X;`，头文件 `#ifndef X_H_` 守卫。
- 错误一律 `fprintf(stderr, "[ERROR] <where>: <what>\n")`，然后返回非 0。
- 注释用中文、短、贴在代码上方讲"为什么"。**不要写大段块注释**，也不要给显而易见的东西加注释。

---

## 5. 物理与数值上的关键约定（容易错的地方）

- **k 的单位**：`tb_frac_to_cart_k()` 返回的是 **1/a 单位**（a = 1），要换成 Å⁻¹ 得除以 `A_ANG`（= 3.182164 Å）。核矩阵里 `q = |k−k'|/a` 这一步经常漏。
- **网格间距**：沿 b₁/b₂ 铺网格时，间距是 `|b₁|/N_k`，**不是** `2π/(aN_k)`，两者差 `2/√3 ≈ 1.155`。
- **能量零点**：GW 拟合那套参数（`PARAM_SET=2`）的能量零点跟着 GW 数据（DFT 费米能级），和文献那套参数的绝对值不同，不能混用。
- **初值**：拟合从"文献参数整体平移 −0.987 eV"出发，不要从零开始。
- **能带身份**：wannier90 和 TB 自己的本征值都是每点按能量排序输出的，交叉处两条带会互换身份。所有比较物理能带的地方都必须先做最小曲率拼接（`strap_reconnect` / `strap_reconnect_array`），否则残差会假性变大。
- **拼接锚点**：一般取 K 点，`strap_find_anchor()` 会挑"相邻能级分得最开"的列。
- **规范固定**：交叠积分 `I` 不是规范不变量，做 BSE 前必须固定本征矢相位（要求 Σ_α C 为实数，见 doc 7.4 节）；`|ΣC|` 接近 0 的点要改用平行移动。

---

## 6. 关键数字（改代码后应当保持不变）

| 量 | 值 |
|---|---|
| 拟合 RMS | 0.0334 eV（初值 0.5531） |
| 分带 RMS | 价带 0.0356 / 导带1 0.0385 / 导带2 0.0242 eV |
| K 点带隙 | TB 2.6548 eV（GW 参考 2.6416，差 13 meV） |
| 粗糙度 | 排序块 0.02694 → 拼接后 0.01544 |
| 导带配对 | 模型带2 ↔ 物理带1，模型带3 ↔ 物理带3 |
| Keldysh | r₀ = 13.55 Å，ε_d = 2.5，2πr₀/a ≈ 26.9 |
| 原胞面积 | A_c = √3a²/2 = 8.77 Å² |

---

## 7. 当前未解决的问题（接手后先看这里）

**核矩阵的自检未通过**（`data/report_bse_kernel.txt` 的"结论"一栏）：

1. **规范固定退化**：`min|Σ_α C|` 低到 0.013。3 个轨道时本征矢容易出现分量反号，ΣC ≈ 0，辐角无意义。
   退路：改用平行移动逐点定相位（doc 7.4 节写了做法）。
2. **导带在网格上换位**：相邻 k 点 `|I|` 最低 0.21（应 > 0.9）。两条导带交叉后按能量排序身份互换。
   需要像 GW 那边一样做导带配对。

**重要认识**：这两条都**不改变 BSE 矩阵的本征值**（它们等价于基矢的酉变换），
只影响波函数在 k 空间的形状与振子强度。所以目标 3 的能级可以先做，但算光学响应前必须修掉。

**验证核矩阵是否正确的硬判据**：给每个 (k,n) 加随机相位重新组装，比较两次的本征值——
应当完全一致。这个测试还没做（需要一个复数厄米矩阵的本征值求解器）。

---

## 8. 提交与仓库策略

- 提交信息用中文，以「修正：/新增：/收尾：/阶段二…」开头，正文说清为什么。
- `reference/` 里的论文 PDF、中文翻译、出版社插图**不进仓库**（仓库是公开的，版权原因）。
  组会幻灯片 `reference/presentation1/` 是**进**仓库的（tex + pdf + 自绘图）。
- `data/`、`img/`、`doc/fig/` 的产物是跟踪的：重跑 build 后如果有变化，要一起提交。
- 远程：`https://github.com/NeoWangKing/tmd-tb.git`。
  本机 SSH 因 `/etc/ssh/ssh_config.d` 权限被改成 nobody 而不可用，暂用 HTTPS + `gh` 凭据。
