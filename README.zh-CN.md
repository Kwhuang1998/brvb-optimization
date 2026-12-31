# 正方晶格玻色 RVB 基态变分优化

研究对象是自旋 1/2 的正方晶格 J₁–J₂–J₃ 海森堡模型。取 J₁ = 1，能量按每格点报告。数值计算、梯度和数值测试均使用 Fortran。Make 与 Bash 负责编译和启动算例。

## 从平均场到完全投影

| 计算 | 程序位置 | 适合研究的问题 |
| --- | --- | --- |
| 平均场 | [meanfield](meanfield) | 由 Néel、条纹、轴向螺旋和对角螺旋四族构造拟设。有限网格上优化 Wick 能量，连续动量下计算凝聚密度、母态隙并局部优化 |
| 团簇投影 | [cluster](cluster) | 在周期母态中对开放 3×3 窗口做单占据投影，用中心键估算能量。另含柱状、方块和混合 VBC |
| 全格点投影，拟设优化 | [ansatz/permanent](ansatz/permanent) · [ansatz/loopgas](ansatz/loopgas) | 优化 Néel 母态的三个参数 |
| 全格点投影，壳层振幅优化 | [amplitude/permanent](amplitude/permanent) · [amplitude/loopgas](amplitude/loopgas) | 直接更新平移及正方晶格点群对称的 A–B 键振幅 |
| 全格点投影，独立键振幅优化 | [amplitude/permanent/full](amplitude/permanent/full) · [amplitude/loopgas/full](amplitude/loopgas/full) | 分别包含最多 36 格点的 permanent 程序和 8×8 LoopGas 程序，允许平移对称性破缺 |

全格点投影规定每个格点都满足单占据约束。允许哪些键独立变化，由变分空间决定。要研究 VBC 键序，使用两个 `full/` 程序。仅由平均场的凝聚密度为零或有限团簇能量排序，无法确定热力学极限的自旋液体相。

## 编译

使用 GNU Make、GNU Fortran、OpenMP、MPI 的 Fortran 封装器和 BLAS/LAPACK。macOS 默认链接 Accelerate。仓库根目录下执行

```sh
make -j 3
make test
```

单独使用时可运行 `make meanfield`、`make cluster`、`make four`、`make full` 或 `make full64`。仅编译平均场和 C9 不需要 MPI。测试默认使用两个 MPI 进程，输出存入新建的 `build/test.*` 目录。

## 平均场和 C9

```sh
(cd meanfield && mkdir -p out && OMP_NUM_THREADS=2 bin/sqphase configs/smoke.nml)
meanfield/bin/bz_scan meanfield/configs/continuum.in
(cd cluster && mkdir -p out && bin/scan_central configs/smoke.nml)
```

两个目录的 `configs/fine161_L48.nml` 都覆盖 0 至 0.8，步长 0.005，背景边长 L = 48。C9 每次投影 9 个格点。大网格只提供配置，测试不会启动全图扫描。重复运行前请更换输出前缀，避免覆盖。平均场输入使用 q/π，C9 螺旋族使用以弧度表示的 q。

## 全格点投影的四个入口

```sh
mkdir -p runs
mpirun -n 2 bin/ansatz-permanent     ansatz/permanent/example.in    runs/ansatz-permanent
mpirun -n 2 bin/ansatz-loopgas-L6    ansatz/loopgas/example.in      runs/ansatz-loopgas
mpirun -n 2 bin/amplitude-permanent  amplitude/permanent/example.in runs/amplitude-permanent
mpirun -n 2 bin/amplitude-loopgas-L6 amplitude/loopgas/example.in   runs/amplitude-loopgas
```

输入第一行 `control` 依次为每批总采样数、每个进程热化步数、训练批次上限、随机种子和梯度容差。四个示例的 512 次采样为所有进程合计。每行 `point` 指定一组 J₂/J₁ 和 J₃/J₁。下一点沿用上一点的振幅或拟设参数，重置 L-BFGS 历史。

- `parent` 后依次填写 F₂/ξΓ、F₃/ξΓ、ωΓ/ξΓ。拟设优化持续更新这三个坐标。振幅优化只用它们生成初态。
- 振幅优化也可以输入 `bonds`。最近邻 a₁₀ 固定为 1，6×6 的其余壳层依次为 a₂₁、a₃₀、a₃₂。
- 对称壳层的 permanent 入口固定为 6×6。LoopGas 支持偶数 L ≥ 6，可用 `make L=8 ansatz/loopgas amplitude/loopgas` 切换尺寸。改变尺寸后用 `parent` 输入自动生成相应振幅。
- `trace.csv` 保存逐批结果，`scan.csv` 保存各点独立复测。出现 `limit_unconfirmed` 表示当前预算内未确认收敛。见[输出列说明](docs/outputs.md)。
- 两个对称壳层 LoopGas 入口遇到负覆盖权重时写出 `STOP_*` 并以状态码 3 停止。8×8 独立键程序采用有符号重加权，判据单独列在其目录中。

两个独立键程序使用各自的 Fortran namelist。运行前请查阅 [4×4 示例与 6×6 适用范围](amplitude/permanent/full) 和 [8×8 示例](amplitude/loopgas/full)。仓库不含大矩阵、集群脚本或生产轨迹。数值对照见[验证记录](docs/validation.md)。
