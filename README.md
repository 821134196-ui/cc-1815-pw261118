# 薄板缺测面热流反算与高阶导热求解器（C++20 / MSVC）

## 交付内容

| 目标 | 文件 | 说明 |
|------|------|------|
| 高阶导热正问题求解器 | `src/heat1d.hpp` | 1D 瞬态导热，2 阶/4 阶空间离散（4 阶为五点中心 + 满足 Neumann 的四阶单侧边界模板），时间方向经典 RK4；另含 Crank–Nicolson 隐式求解器供六十万格级网格使用 |
| 热流反算工具 | `src/inverse.hpp`, `src/inverse_cli.cpp` | 由已知面热流 + 板内两支探针读数，在时间窗内反算缺测面（右面 x=L）的分段热流 |
| 造数脚本 | `src/gen_data.cpp`, `src/scenario.hpp` | 独立细网格正向生成两支探针带噪温度；换向真值只写入 `data/truth/`，反算器不读取 |
| 收敛核对 | `src/test_convergence.cpp` | 光滑制造解（MMS）空间收敛阶；另含热流符号/能量 sanity |
| 验收核对 | `src/test_verify.cpp` | 换向时刻/方向、0.5% 累计热量误差、遮探针“无法确认”提示 |
| 内存核对 | `src/test_memory.cpp` | 60 万格双面量热 + 反算同进程，峰值 RSS ≤ 144 MiB |
| 构建/运行 | `build.bat`, `build_asan.bat`, `run_all.bat`, `run_asan_check.bat` | Windows cmd.exe 一键复跑 |

## 坐标系与符号约定

板厚 `L=0.02 m`，坐标 `x∈[0,L]`。左面 `x=0` 为**已知面**（热流连续记录），
右面 `x=L` 为**缺测面**（短时停报后由反算恢复）。

热流符号统一为**进入板内为正**：

```
左面:  -k dT/dx(0) = q_L   (q_L>0 该面向板内吸热)
右面:   k dT/dx(L) = q_R   (q_R>0 该面向板内吸热，q_R<0 该面散热)
```

因此 `q_R` 由负转正即“从散热转为吸热”（复热换向）。

两支测温探针：编号 1 在 `x=L/4`，编号 2 在 `x=3L/4`（靠近缺测面，信息更强）。

## 反算方法要点

1. 以观测的已知面热流 `q_L(t)` 为边界，在**独立反算网格**（默认 101 节点、4 阶）上跑基线正问题（`q_R=0`）。
2. 对 `M` 个分段常数段逐段施加单位热流脉冲，由线性叠加得到“探针温度 ~ 分段热流”的设计矩阵 `A`（W/m² 脉冲响应）。
3. 对缩放后的 `A` 做 SVD，用**噪声尺度截断**（TSVD，保留 `s_k > sigma`）求伪逆解——不引入额外平滑偏差，保留真实分段跳变。
4. 由伪逆协方差 `sigma^2 V S^{-2} V^T` 给出每段热流的 `sigma_q`，`z=|q|/sigma_q`。
   `z < zGate(默认2)` 的段判为**无法确认**（探针数据无法把该段符号与相反热流区分）。
5. **仅当换向两侧相邻段都 `z≥zGate`** 时才报告换向时刻与方向；否则输出
   `reversal_status=unconfirmed / none_detected`、`t_reversal_s=NA`，**不补一条看似完整的曲线**。
6. 用反算分段热流重跑温度场，输出逐面累计热量、板内储热差与能量平衡残差。

## 交付场景（`src/scenario.hpp`）

- 时间窗 `0–90 s`，采样间隔 1 s，初始 300 K。
- 已知左面热流 `q_L = 1500 + 600 sin(π t / 60)` W/m²（光滑，不含换向信息）。
- 缺测右面真值：`q_R = -1600 W/m² (t<84 s)`，`q_R = +2200 W/m² (t≥84 s)`，即 **84 s 处一次净换向**。
- 噪声：固定种子 PCG32 + Box–Muller，`sigma=0.05 K`，两支探头独立流。
- 反算分段数 `M=15`（段宽 6 s，换向恰落段边界；复热段仅 6 s，使遮掉近缺测面探头后该段不可辨识）。
- 造数细网格 `301` 节点 / 4 阶；反算网格 `101` 节点 / 4 阶（两者独立）。

## Windows 构建与运行

### 一键复跑（推荐）

在项目根目录的 `cmd.exe` 中：

```
run_all.bat
```

依次执行：构建 → 造数 → MMS 收敛 → 双探针反算 → 遮探针反算 → 验收核对 → 60 万格 RSS。

### 分步命令

```
build\gen_data.exe --outdir data
build\test_convergence.exe
build\inverse.exe --obs data\obs_dual.csv          --outdir results\dual   --segments 15
build\inverse.exe --obs data\obs_masked_probe2.csv --outdir results\masked --segments 15
build\test_verify.exe
build\test_memory.exe
```

`build.bat` 内部使用：

```
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
cl /nologo /std:c++20 /EHsc /O2 /W4 /utf-8 /Isrc ...
```

### AddressSanitizer

```
run_asan_check.bat
```

（`/Zi /fsanitize=address`，仅跑收敛与小规模反算；60 万格 RSS 门必须用非 ASan 的 `build\` 产物，
因为 ASan 影子内存会抬高工作集，使 RSS 阈值失去意义。）

## 输出文件

`results/dual/`、`results/masked/` 下：

- `segments.csv`：分段号、时间区间、反算 `q_R`、`sigma_q`、`z`、`status(confirmed/unconfirmed)`。
- `reconstructed_series.csv`：时间、两支探针温度、截面平均温度、已知面热流、反算面热流、
  逐面累计热量 `Q_L/Q_R`、板内储热差 `dU`、能量平衡残差。
- `summary.txt`：SVD 秩/保留模态、残差、换向状态与时刻、逐面总量与储热差、SVD 截断阈值。

`data/`：

- `obs_dual.csv`、`obs_masked_probe2.csv`：观测（`time_s,probe_id,temperature_K,q_known_Wm2`），
  不含任何换向信息。
- `dataset_meta.txt`：观测侧元数据。
- `truth/truth_heat.csv`、`truth/truth_scenario.txt`：换向真值与精确累计热量，**仅核对端读取**。

## 已运行的核对与本机结果

| 核对 | 结果 |
|------|------|
| MMS 空间收敛，order=2 | 实测 p=2.000（PASS，≥2） |
| MMS 空间收敛，order=4 | 实测 p≈4.000（PASS，≥2） |
| 热流符号/能量 sanity | 相对误差 ~3.6e-5（PASS） |
| 双探针换向（复热后第一次） | 确认 84 s，方向 cooling→heating（PASS） |
| 双探针累计热量误差 `(|ΔQ_L|+|ΔQ_R|)/(|Q_L|+|Q_R|)` | **0.345%** ≤ 0.5%（PASS） |
| 重建场能量平衡残差 | 1.7 J/m²，相对 <1%（PASS） |
| 遮掉 3L/4 探针 | `reversal_status=none_detected`，`t_reversal_s=NA`，多段 `unconfirmed`（PASS） |
| 60 万格双面量热 + 反算 峰值 RSS | **36.3 MiB** ≤ 144 MiB（PASS） |
| ASan（收敛 + 双/遮探针反算） | 无内存错误（PASS） |

## 未运行的检查说明

本机已配置可用的 MSVC（`cl`）与 AddressSanitizer，上述构建与核对**均已实际执行并为本机结果**；
未临时安装任何工具，未使用 Docker 或 WSL。若在缺少 VS2022 BuildTools 或 ASan 运行时的机器上复跑，
`build.bat` 会明确报 `vcvars64.bat not found`；`run_asan_check.bat` 需 vcvars 提供 ASan 运行时 DLL，
否则该组内存安全检查视为“未运行”，其余核对不受影响。
