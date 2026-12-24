# T004 a001 预注册（任何新实验运行之前）

## 目的

核验长稿 Appendix B.1 / `\subsection{One scalar command and local energy conversion}` 的局部驱动方程与连续能量恒等式在作者 `atomlab.material.internal` 上的最小可复现行为。只研究 dilation 律、固定粒子位置、无接触、无外部边界移动、无驱动控制器、无场景。不实现生产求解器，不修改长稿、协议、作者代码或旧尝试。

## 来源与只读输入

- 长稿：`Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`，sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`
- 协议参数：`.../protocol.json`，sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`
- 作者 kernel：`.../atomlab/material.py`，sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`
- 作者对势：`.../atomlab/substrates.py`，sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`
- 测试：`atomicRobotics/tests/test_pair_physics.py`，sha256 `0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`
- 源码审计笔记：`data/source_audit.md`（已在预注册前生成，只读引用）。

## 解释器与运行方式

- 解释器固定为 `runs/T002/a003/.venv/Scripts/python.exe`，只读复用，不新建/修改环境。
- 运行脚本时加 `-B` 防止写入 `__pycache__`；从 `runs/T004/a001` 运行。
- 作者包从 `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit` 路径导入；运行脚本时把该路径插入 `sys.path`，不修改它。
- 先运行 `src/verify_inputs.py` 检查 Python 3.13.14、NumPy 2.3.5、SciPy 1.17.0 和源码摘要；不匹配立即停，不运行后续实验。
- 所有命令、stdout、stderr、退出码保存在 `logs/`；输出数字用普通十进制可回读格式（`repr(float(...))` 或等价）。

## 输入参数（冻结）

取自 `protocol.json`：`h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`。

材料系数默认 `b=1.0, chi=1.0, eta=1.0, kappa=1.0`，`gamma=1.0`；均在长稿规定范围 `b,chi∈[0,1], eta∈[0.25,4], kappa∈[0.5,2]` 内。体积 `v_h=4*pi*h^3/3`。

几何：方向 `n=(0.6,0.8,0.0)`。单粒子位于原点；双粒子 `x0=(0,0,0)`，`x1=d*n`，`d=2*h*q`（`z=0` 时），近对 `q=1.1`，远对 `q=1.5`。所有测试中 `x`、`v=0`、`spin=0` 全程固定。

时间：`T=2.0`。两档时间步长 `dt_coarse=0.04`（50 步）、`dt_fine=0.02`（100 步）；均为偶数步，Composite Simpson 可用。

## 诊断积分器（明确不是生产求解器）

由于 `material.internal()` 只返回速率，不积分时间，本轮实现一个小型**固定位置诊断积分器** `src/local_drive.py`：

- 只积分内部状态 `z`；每次阶段求值调用作者 `material.internal(x, 0, 0, z_stage, c, u, gamma, p)`，固定位置、速度、自旋为零。
- 采用经典四阶 Runge–Kutta，将每个阶段的状态先裁剪到 `[-1,1]` 再调用 kernel；每个整步结束后再次裁剪 `[-1,1]`，并记录裁剪次数和裁剪总量 `clip_total`。
- 这不同于论文要求的 coupled implicit midpoint 或 pairwise discrete-gradient 生产求解器；不计算 `x,v,ω` 更新，不实现接触、边界或控制器；不得把本积分器结果称为完整求解器验收。
- 主能量恒等式测试要求 `clip_count==0`；只有明确标注的边界推挤测试允许裁剪，且只用于核对约束，不把投影耗散计入驱动功。
- 每个节点用 `material.internal()` 记录能量、速率、`power=Σp_iż_i`、`loss` 接触耗散（预期 0）、以及由 `v_h*eta_i*rate_i^2` 计算的内部阻尼耗散。
- 驱动功 `W_drive=∫Σp_iż_i dt` 与阻尼耗散 `D_mat=∫Σ v_h η_i ż_i² dt` 用节点值的复合 Simpson 公式积分；接触耗散 `D_contact=∫loss dt` 同样积分。
- 定义残差 `R = [E(T)-E(0)] - W_drive + D_mat + D_contact`；连续恒等式要求 `R=0`。

## 预注册检查项与通过标准

### A. 单步 kernel 静态检查（无时间积分）

1. `K_zero`：单粒子 `z=0,u=0`。预期 `rate=0, power=0, energy=0, grad=0, loss=0`；绝对误差 ≤ `1e-15`。
2. `K_plus`：单粒子 `z=0,u=+1`。解析 `rate=+1`（因为 `v_h η rate = v_h χ γ u - v_h κ z`），`power=+v_h`；绝对误差 ≤ `1e-12`。
3. `K_minus`：单粒子 `z=0,u=-1`。解析 `rate=-1`，`power=+v_h`（驱动功率仍为正：`p` 与 `ż` 同号）；绝对误差 ≤ `1e-12`。
4. `K_boundary`：单粒子在 `(z,u)=(+1,+1),(+1,-1),(-1,-1),(-1,+1)`。预期速率分别为 `0,-2,0,+2`，`power` 分别为 `0,+2v_h,0,+2v_h`（`z=+1,u=-1`: `drive=-v_h, grad=+v_h, rate=-2`, `power=(-v_h)(-2)=+2v_h`；`z=-1,u=+1`: `drive=+v_h, grad=-v_h, rate=+2`, `power=+2v_h`）；绝对误差 ≤ `1e-12`。
5. `K_validation`：`u=1.0000001` 或 `|z|=1.0000001` 应触发 `ValueError`；`u=±1.0` 合法。只记录是否触发，不修改源码。

### B. 时间积分主测试（所有 A 都通过后）

对 `S0, Splus, Sminus, S05, Pnear05, Pfar05` 各运行 `dt_coarse` 与 `dt_fine`：

- `Splus` 解析解 `z(t)=1-e^{-t}`，预期 `z(2)=0.8646647167633873`；`Sminus` 为负值。
- `S0` 预期 `z(t)≡0`，`ΔE=0`，`W_drive=D_mat=0`。
- `S05` 解析解 `z(t)=0.5(1-e^{-t})`，预期 `z(2)=0.43233235838169365`。
- `Pnear05` 与 `Pfar05` 无解析闭式解；不必有解析值。
- 所有主测试要求无裁剪 `clip_count==0`、所有 `|z|≤1`、`max|loss|≤1e-15`。
- 单粒子精确解误差要求：`Splus/Sminus` 两个 dt 均 `|z_T-z_exact|≤1e-5`，且 fine 误差小于 coarse；`S05` 同。
- 能量恒等式残差要求：每个主测试的 `|R|≤1e-8`；对 `Splus,Sminus,S05,Pnear05` 另外要求 `|R_fine| < |R_coarse| / 4`（即观察到的收敛比至少 4 倍；预期约 16 倍，若高于门槛也如实报告）。
- `Pfar05` 应与 `S05` 的两个独立单粒子副本一致：`max_t |z_pair_i(t)-z_S05(t)| ≤ 1e-12`，且 `max_t |U_pair(0)|≤1e-15`（远对在整段轨迹应无对势贡献）。`Pnear05` 应显示与单粒子的明确差异（预期 `z` 轨迹不同，且 `U_pair` 变化非零），并报告差值；仅记录，不设“必须相等”。
- 对称性 `Pnear05`、`Pfar05` 两粒子 `z1-z2` 最大绝对值 ≤ `1e-12`。

### C. 边界/近边界积分测试（只用 `dt_fine=0.02`）

- `Snearplus`：单粒子 `z0=0.99,u=+1,kappa=1`；解析 `z(t)=1-0.01e^{-t}`，`z(2)=0.9986466471676339`。要求所有 `|z|≤1`、`clip_count==0`、`|z_T-解析|≤1e-8`。
- `Snearminus`：`z0=-0.99,u=-1`；解析负值；同门槛。
- `Spush`：单粒子 `z0=0.99,u=+1,kappa=0.5`（无约束平衡点 2，超过 +1）。要求所有 `|z|≤1`、`clip_count≥1`、最终 `z_T` 在 `1±1e-12` 内、最终 `rate_T=0`；记录首次裁剪步号/时间。该测试只用来说明约束和投影，不纳入能量恒等式残差门槛。

### D. 失败判据与停止条件

出现以下任一情况，保留原始输出和最小复现，停止后续未经批准的调整，并在账本记 FAIL/如实报告：

- 环境版本或源码摘要与预注册不符；
- `material.internal` 返回非有限值、抛出未预期的异常、或任意主测试 `|z|>1`；
- 主测试出现裁剪、接触耗散 `max|loss|>1e-15`；
- 单步 kernel 静态检查超过门槛；
- 单粒子精确解误差超门槛，或 fine 误差不小于 coarse；
- 能量恒等式 `|R|>1e-8`，或指定四个主测试的残差未至少缩小 4 倍；
- `Pfar05` 与单粒子差异超过 `1e-12` 或远对势能非零超 `1e-15`；
- 边界测试越出 `[-1,1]` 或 `Spush` 未裁剪/未停在 +1。

不得在看到结果后放宽门槛、改时间步长、改参数或改物理公式。若失败，报告实际值、残差随步长行为，并分类为 Implementation difference / Integration error / Theoretical issue / Undetermined；不自行修正作者物理。

## 输出文件

- `data/kernel_checks.csv`, `data/kernel_validation.json`
- `data/trajectory_<case>_<dt>.csv`（逐时刻原始状态与功率/耗散/能量）
- `data/residuals.csv`（每个主测试 case×dt 的 W_drive、D_mat、D_contact、ΔE、残差、误差、裁剪、收敛比）
- `data/boundary_summary.csv`
- `data/summary.json`
- `logs/`：环境、源码摘要、命令、stdout、stderr、退出码
- `src/`：所有运行脚本和模块
- `params/t004_params.json`
- `pre_registration.md`, `data/source_audit.md`, `handoff.md`, `SHA256SUMS.txt`

## 预期与不确定性（运行前）

- 预期：受约束的线性单粒子情形与公式完全一致；两档步长下残差呈约 4 阶收敛；`Pnear` 中会出现对势对 `W` 的耦合，能量差不能全部归因于局部驱动注入。
- 不确定性：两粒子近对的非线性程度、残差是否刚好被浮点舍入主导、以及 `Spush` 的首次裁剪时刻；这些都必须由实际运行结果决定，不能先写成结论。
