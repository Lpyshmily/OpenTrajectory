# OpenTrajectory 项目进度

本文档用于持续记录项目当前状态。每次完成代码、工程配置或验证相关修改后，都应同步更新本文档的“更新记录”和对应的完成/待完善条目。

## 项目定位

OpenTrajectory 面向轨道转移与低推力轨迹设计，当前主要包含：

- 脉冲轨道转移与借力计算；
- 低推力时间最优和燃料最优轨迹计算；
- 基础数学、数值积分、非线性优化和轨道力学公共功能。

## 当前已完成

### 工程结构

- 已建立 `BasicMath` 公共数学库。
- 已建立 `BasicOrbit` 公共轨道计算库。
- 已建立 `LowThrustBasic` 低推力计算库。
- 已建立 `LowThrustBasicEx` 低推力示例应用。
- 已将工程按 `Core`、`Examples`、`Papers` 组织到 Visual Studio 解决方案中。

### 低推力功能

- 已实现地球到金星示例的基础参数设置和轨道状态转换。
- 已实现低推力燃料最优末端状态求解流程。
- 已实现燃料最优末端状态求解的同伦推进流程。
- 已将末端状态同伦算法抽取为通用接口：
  - `BasicMath/include/Homotopy.h`
  - `BasicMath/src/Homotopy.cpp`
- 通用同伦接口支持求解回调、自适应步长和失败后二分回退。

### 优化功能

- 已集成 NLopt，并提供 `LN_SBPLX` 优化器调用流程。
- 已配置变量边界、目标函数、绝对变量收敛精度、目标函数收敛精度和最大迭代次数。

### 验证情况

- `BasicMath`：`Debug|x64` 构建通过。
- `BasicMath`：`Release|x64` 构建通过。
- `LowThrustBasic`：`Debug|x64` 构建通过。
- `LowThrustBasic`：`Release|x64` 构建通过。

## 当前已知问题

- `LowThrustBasicEx` 当前没有在工程文件中添加对 `LowThrustBasic`、`BasicOrbit` 和 `BasicMath` 的项目引用，直接链接示例程序会产生 `LNK2019` 未解析外部符号错误。
- 当前示例程序的 `main()` 只直接执行地球到金星案例，尚未实现运行时选择案例的菜单。
- `LowThrustBasicEx` 尚未完成独立的 Debug/Release 构建验证。
- 项目中部分已有源文件使用本地代码页编码，Visual Studio 构建时存在 `C4819` 编码警告。
- `PSO_DE_NLOPT.cpp` 中的 `opter.set_force_stop(1e-8)` 参数类型为 `int`，`1e-8` 会转换为 `0`，因此没有达到设置数值容差的目的，应进一步确认并修正。

## 待完善事项

### 高优先级

- 修复 `LowThrustBasicEx` 的项目引用和链接配置。
- 为 `LowThrustBasicEx` 增加可交互的案例选择菜单。
- 完成 `LowThrustBasicEx` 的 Debug/Release 双配置构建和运行验证。

### 中优先级

- 将地球到金星、GTO 到 GEO 等案例拆分为独立的案例函数或案例模块，但保持一个统一的示例可执行项目。
- 为每个案例整理输入参数、收敛条件、输出文件和运行结果。
- 为同伦接口增加独立的边界条件、失败重试和参数方向测试。
- 修正 `set_force_stop` 的误用，并补充 NLopt 停止条件说明。
- 逐步统一新增文件的编码，减少构建时的编码警告。

### 长期规划

- 完善多次脉冲和借力轨道计算。
- 扩展低推力时间最优和燃料最优算法的适用场景。
- 增加自动化测试和可重复的数值实验入口。
- 为论文复现实验建立独立的案例目录和结果记录。

## 后续更新规则

每次修改项目后，至少更新以下内容：

1. 在“当前已完成”中记录新完成的功能或验证结果。
2. 在“当前已知问题”中删除已经解决的问题，并补充新发现的问题。
3. 在“待完善事项”中调整优先级和完成状态。
4. 在下方“更新记录”中追加日期、修改内容和验证结果。

## 更新记录

### 2026-08-31

- 抽取通用同伦求解接口，并接入 `homotopy_ee_fop_rend`。
- 完成 `BasicMath` 和 `LowThrustBasic` 的 Debug/Release x64 构建验证。
- 发现 `LowThrustBasicEx` 缺少公共库项目引用，导致链接失败。
- 发现 `PSO_DE_NLOPT.cpp` 中 `set_force_stop(1e-8)` 存在整数参数转换问题。
- 对地球到金星示例的原有控制台输出做了轻量整理，仅增加任务分组标题和更明确的状态标签，保留底层求解过程输出。
- 将 `solve_ee_fop_tran_best` 的过程输出单独划分为 `[Best Transfer Search]` 区域。
- 建立本项目进度文档。
