# Mini Electromagnetic Wave（迷你电磁波）

**从零开始、零依赖的 C 语言实现**，涵盖大学级电磁波理论与微波工程。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的公式转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|------------|--------|-------------|
| [mini-antenna-theory](mini-antenna-theory/) | 天线阵列、波束成形、阻抗匹配、MoM/FDTD 数值方法、偶极子/贴片/喇叭/反射面天线 | MIT 6.630, Stanford EE359, Berkeley EE117 |
| [mini-em-simulation-fem](mini-em-simulation-fem/) | 有限元网格与组装、形函数、吸收边界条件/PML、稀疏求解器、S 参数提取 | MIT 6.630, Stanford EE256, Georgia Tech ECE 6350 |
| [mini-maxwell-equation](mini-maxwell-equation/) | 麦克斯韦方程组、矢量微积分与场、电磁源与边界条件、坡印廷定理、平面波解 | MIT 6.630, Berkeley EE117, Illinois ECE 451 |
| [mini-microwave-circuit](mini-microwave-circuit/) | 匹配网络、微带线/带状线/共面波导分析、滤波器设计、功分器/耦合器、S 参数、史密斯圆图 | MIT 6.630, UMich EECS 411, Stanford EE359 |
| [mini-plane-wave](mini-plane-wave/) | 界面边界条件、菲涅尔方程、多层介质传输矩阵法、偏振（Jones & Stokes）、波传播 | MIT 6.630, Stanford EE247, Berkeley EE117 |
| [mini-static-field](mini-static-field/) | 边值问题、静电学、静磁学、格林函数、多极展开、数值方法 | MIT 6.630, Illinois ECE 451, Berkeley EE117 |
| [mini-transmission-line](mini-transmission-line/) | 阻抗变换与匹配、分布参数、S 参数、史密斯圆图、时域反射分析 | MIT 6.630, UMich EECS 411, Stanford EE359 |
| [mini-waveguide-cavity](mini-waveguide-cavity/) | 矩形与圆形波导、谐振腔、色散图、模式分析、品质因数 | MIT 6.630, Stanford EE247, Berkeley EE117 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明
- **实用演示程序** — 天线方向图计算、FEM 场求解器、史密斯圆图可视化、波导模式分析

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-antenna-theory
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-electromagnetic-wave/
├── mini-antenna-theory/           # 天线阵列、波束成形、阻抗匹配、MoM/FDTD、典型天线类型
├── mini-em-simulation-fem/        # FEM 网格、形函数、吸收边界条件、稀疏求解器
├── mini-maxwell-equation/         # 麦克斯韦方程组、矢量微积分、源与边界
├── mini-microwave-circuit/        # 匹配网络、微带线、滤波器、S 参数、史密斯圆图
├── mini-plane-wave/               # 菲涅尔方程、多层介质 TMM、偏振形式体系
├── mini-static-field/             # 静电学、静磁学、格林函数、多极展开
├── mini-transmission-line/        # 传输线参数、阻抗匹配、S 参数、时域 TDR
└── mini-waveguide-cavity/         # 矩形与圆形波导、谐振腔分析
```

## 许可证

MIT
