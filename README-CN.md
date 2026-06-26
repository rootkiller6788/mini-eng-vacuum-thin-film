# 真空与薄膜物理

**从零开始、零依赖的 C 语言实现**，涵盖半导体工艺、MEMS 制造和材料科学所需的真空技术与薄膜物理。每个模块对应 MIT 和 Stanford 的经典课程，将教科书中的公式转化为可运行的 C 代码。

## 子模块

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-kinetic-theory-mean-free-path](mini-kinetic-theory-mean-free-path/) | 麦克斯韦-玻尔兹曼统计、碰撞理论、克努森数、分子通量、输运系数、真空区域 | MIT 22.63, MIT 5.62 |
| [mini-sputtering-evaporation-deposition](mini-sputtering-evaporation-deposition/) | Sigmund 线性级联溅射、Hertz-Knudsen 蒸发理论、沉积速率与均匀性、薄膜厚度分布、台阶覆盖、QCM 速率监测 | MIT 6.152J/3.155J, Stanford MSE 318 |
| [mini-stress-adhesion-film-properties](mini-stress-adhesion-film-properties/) | Stoney 方程、热应力、附着力学、界面断裂、纳米压痕、薄膜硬度/模量、应力测量（XRD、曲率法、拉曼） | Stanford MSE 318, MIT 3.14 |
| [mini-thin-film-nucleation-growth](mini-thin-film-nucleation-growth/) | 经典形核理论、原子级形核、生长模式（层状/岛状/SK）、聚结、外延（Matthews-Blakeslee）、表面扩散 | Stanford MSE 321, MIT 3.14 |
| [mini-vacuum-leak-detection-contamination](mini-vacuum-leak-detection-contamination/) | 检漏策略、漏率统计与趋势分析、表面洁净度（IEST-STD-CC1246）、污染控制、系统完整性 | MIT 22.63 |
| [mini-vacuum-technology-pump-gauge](mini-vacuum-technology-pump-gauge/) | 真空泵（旋片泵、涡轮分子泵、低温泵、离子泵）、真空计（皮拉尼、电离、电容式）、气体流动/流导、抽空分析、系统设计 | MIT 22.63 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明和参考文献
- **工程实践工具** — 溅射产额计算器、抽空模拟器、应力分析器、形核率模型等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-kinetic-theory-mean-free-path
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-eng-vacuum-thin-film/
├── mini-kinetic-theory-mean-free-path/    # 气体动理学、平均自由程、输运系数
├── mini-sputtering-evaporation-deposition/ # 物理气相沉积：溅射、蒸发、速率监测
├── mini-stress-adhesion-film-properties/   # 薄膜应力、附着、力学性能
├── mini-thin-film-nucleation-growth/       # 形核理论、生长模式、外延
├── mini-vacuum-leak-detection-contamination/ # 检漏、污染控制
└── mini-vacuum-technology-pump-gauge/      # 真空泵、真空计、系统设计
```

## 许可证

MIT
