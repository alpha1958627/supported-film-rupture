# supported-film-rupture —— 无滑移固壁液膜的随机润滑方程求解

本仓库求解**附壁液膜**（单气液界面 + 无滑移固壁）的随机润滑方程（SLE），
研究噪声驱动的厚度涨落、线性失稳与破裂。

> 与 [free-film-rupture](https://github.com/alpha1958627/free-film-rupture) 的关键区别在**迁移率**：
> free-film 的迁移率是 Fourier 空间常系数乘子 `M(q) = q²(1/(12μ_g) + 1/(4μ_ℓ q))`；
> 本仓库用**实空间局部迁移率** `m = h³`，压力与噪声都按面通量散度离散。

## 物理问题

- 无滑移固壁上的液膜，热噪声激发厚度涨落。
- 线性不稳定区内，分离压吸引使长波扰动增长直至破裂。
- 线性稳定区内，热毛细波（TCW）谱随时间趋向平衡，与解析解对照以验证求解器。

## 控制方程

无量纲 SLE：

```
∂_t h = ∇·( m(h) ∇μ ) + (√(2φ)/Δx) ∇·( √m(h_face) · ξ )
μ     = −∇²h + A/h³
m(h)  = h³ + slip · h²
```

- `μ` 为化学势，`m(h)` 为迁移率。
- `slip = 0` 即无滑移固壁（本仓库的默认与验证设置）。
- **无排斥项**：C 源码明确注明 repulsive van der Waals term 已移除。

### 离散形式

| 项 | 离散 |
|---|---|
| 确定性通量 | `J_{i+½} = m_face · (μ_{i+1} − μ_i) / Δx` |
| 噪声通量 | `(√(2φ)/Δx) · √(m_face) · ΔW` |
| 面高度 | `f = (h_i + h_{i+1}) / 2`（算术平均） |

### 无量纲化

| 体系 | 取值 |
|---|---|
| unit box | `L = 1`、`A = 13.159`、`φ = 0.01` |
| 原生变量 | `H = h/h_i`（初值 1）、`L = 100/r`、`A_nat = 0.0013159/r²`、`φ_nat = 0.01/r²` |
| 换算 | `u = rH`、`τ = r · t_native / 1e8` |

## 数值方法

仓库内有**两条独立路线**，时间格式、空间离散与 `A` 的取法都不同。

### `basilisk_midpoint/` —— 保守随机隐式中点

```
h^{n+1} − h^n = Δt · F(mid) + S(mid, ΔW),   mid = (h^n + h^{n+1}) / 2
```

| 环节 | 做法 |
|---|---|
| 外层 | Newton 迭代，≤ 15 次，残差最大范数 `≤ 1e-10` |
| 内层 | 左预条件重启动 GMRES，`m = 25`，≤ 8 个 cycle |
| 线搜索 | 回溯，α 减半，≤ 15 次 |
| 预条件 | FFT **仅作预条件**，符号为常系数 FV 符号 `1 + ½dt(1+slip) λ(λ − 3A)` |
| 空间 | Basilisk `grid/multigrid.h` 均匀周期网格 + 守恒通量散度 |
| 并行 | MPI，4 ranks，Allreduce |
| 噪声 | Brownian 增量由 **Python 冻结传入**，C 侧不生成随机数 |

### `be/` —— 随机后向 Euler（Backward Euler）

> `be` 是 Backward Euler，**不是** branching entropy。

| 环节 | 做法 |
|---|---|
| 外层 | 非线性迭代，≤ 10 次，判据 `max|h − h_prev| < 1e-8` |
| 内层 | Basilisk `mg_solve` 多重网格（自定义 `residual_layer` / `relax_layer`，`grid/tree.h`） |
| 并行 | OpenMP，4 线程 |
| 网格 | `grid_level 6 → 64²`，dt 上限 `2.1e-9` |

与中点路线的另一处差异：BE 路线的吸引项**不走 `μ` 差分**，而用面链式近似
`β = −3A · ff^(n−m−1)`（`n = m = 3` 时即 `−3A/ff`）。

### 噪声生成

- **`BrownianTape`**：可重放的二进制树 Lévy 构造（depth 12 / 22，SeedSequence 熵源）。
  拒步时沿**同一条路径**细分，保证路径一致性。
- **`colored.py`**：OU 相关噪声实现，但 `worker.py` 断言 `noise == 'white'`，
  因此**当前不参与生产**，仅作备选。

### TCW 理论对照

`tcw_mode.py` 给出线性稳定区的解析参照：

- 线性增长率 `g = m q² (3A/h⁴ − q²)`
- 噪声注入 `Q = 2φ m q²`
- 方差 `Σ = Q (e^{2gt} − 1) / (2g)`
- 匹配条件 `d(v)/2v = ω_max` 定 switch 时刻，幅值取 `C √var(switch)`

两套参数不同：

| 路线 | 网格 | 幅值 C | 滤波 |
|---|---|---|---|
| 中点 | 64² | 5 | 无，连续 Fourier 谱 |
| BE | 256² | 3.5 | 带 sinc⁴ 传递函数 |

## 关键假设

- **无滑移**：`bm_slip = 0`，`validate` 中有断言。
- **无排斥项**：分离压只含吸引的 `A/h³`。
- 润滑 / 长波近似。
- 二维周期高度场。
- 乘性时空白噪声；面平均使 Itô → Stratonovich 漂移消失。
- 初始为**均匀平膜** `h = 1`，**无初始扰动**（`np.ones((n,n))`）。
- 无 floor、无裁剪、无补质量；出现非正或非有限值即**拒步**。

## 程序清单

### `basilisk_midpoint/`

| 文件 | 作用 |
|---|---|
| `basilisk_midpoint.c` | 数值内核 |
| `midpoint_candidate.py` | NumPy 参考实现 |
| `basilisk_midpoint_candidate.py` | ctypes 绑定 + 指纹检查点 |
| `adaptive_runner.py` | 布朗树、自适应步长、事件细化、检查点 |
| `driver.py` | MPI 运行端与历史输出 |
| `validate.py` | 算子 / 重启 / 步长筛查 |
| `tcw_mode.py` | 64² TCW 对照 |
| `build.sh` | 编译 |
| `campaign.json` | 工况表（中点，25 例，`stop_u = 0.4`） |

### `be/`

| 文件 | 作用 |
|---|---|
| `wall_native.c` | 数值内核 |
| `noise.py` | 白噪声树 |
| `colored.py` | OU 相关噪声（当前未用于生产） |
| `worker.py` | 自适应推进与检查点 |
| `launch.py` | 重启门 + 启动 |
| `validate.py` | 验证 |
| `tcw_mode.py` | 256² TCW 对照 |
| `build.sh` | 编译 |

### 其他

| 路径 | 作用 |
|---|---|
| `tools/be/cluster.py` | BE 路线调度器（`prepare` / `watch`，SIPF 优先竞速） |
| `tools/basilisk_midpoint/cluster.py` | 中点路线调度器 |
| `tools/plot_rupture.py` | 从私有快照画结果图 |
| `config/be_sites.example.json` | 站点占位模板，复制为私有 `sites.json` |
| `postprocess/academic_style.py` | 绘图样式 |
| `campaign.json` | BE 工况表（25 例，阈值 `h_min/h0 = 0.005`） |

> 两个 `campaign.json` 只存参数、种子与验证策略，**不含**轨迹与结果。
> 真实站点配置、场数据、检查点与验证回执**均不入库**。

## 运行

### 依赖

- Python：`numpy`、`scipy`、`matplotlib`、`pillow`
- Basilisk 源码（`$BASILISK`）与 `qcc`

### 编译

```sh
# BE 路线：4 个 OpenMP 线程
qcc -disable-dimensions -O2 -fopenmp -shared ...

# 中点路线：CC99 指向 MPI C 编译器
export CC99=mpicc
qcc -D_MPI=1 -O3 -ffp-contract=off -shared ...
# 产物 compiled/basilisk_midpoint.so，运行时 4 个 MPI rank
```

### 调度与出图

```sh
python tools/be/cluster.py                --workspace <私有目录> prepare
python tools/basilisk_midpoint/cluster.py --workspace <私有目录> watch
python tools/plot_rupture.py --snapshot <私有目录>/bm_snapshot.json
```

## 结果：破碎时间与初始厚度

![破碎时间与初始厚度](results/rupture_time_vs_h0.png)

## 相关仓库

| 仓库 | 关系 |
|---|---|
| [free-film-rupture](https://github.com/alpha1958627/free-film-rupture) | 自由膜，迁移率为 Fourier 常系数乘子 |
| [sle-tcw](https://github.com/alpha1958627/sle-tcw) | 附壁膜的另一套实现（SPLIT / SMID），含液滴与稀有事件 |
| [interf-extract-md](https://github.com/alpha1958627/interf-extract-md) | 从 MD 轨迹提取界面并算涨落谱 |
