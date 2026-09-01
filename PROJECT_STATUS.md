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
- 已将时间最优轨道转移、交会和定点搜索代码迁移到 `LowThrustBasic`，并纳入 Visual Studio 工程。
- 已实现 `output_ee_top_14d`，按照与燃料最优轨迹一致的数据列输出时间最优轨迹的状态、协态、位置速度、哈密顿函数、开关函数、节流系数和 RTN 推力方向。
- 已实现 `output_ee_fop_14d`，可按每圈约 1000 个离散节点输出归一化时间、14 维状态、位置速度、哈密顿函数、开关函数、节流系数和 RTN 推力方向；每个节点均从初始时刻独立积分得到。
- 已将末端状态同伦算法抽取为通用接口：
  - `BasicMath/include/Homotopy.h`
  - `BasicMath/src/Homotopy.cpp`
- 通用同伦接口支持求解回调、自适应步长和失败后二分回退。
- 燃料最优转移、燃料最优交会、时间最优推力和时间最优定点经度同伦函数均已统一调用 `solve_homotopy`。
- 已完成地球到 Flora 时间最优轨道转移与交会示例，并生成对应轨迹结果文件。
- 已完成 GTO 到 GEO 全局时间最优转移示例，并在求解成功后输出 `output/GTO2GEO_top_tran_global.txt` 轨迹结果文件。
- 已新增 `GTO2GEO_top_tran_global.m`，可读取 GTO 到 GEO 结果文件并绘制二维和三维轨迹图，同时标记起点和终点。

### 优化功能

- 已集成 NLopt，并提供 `LN_SBPLX` 优化器调用流程。
- 已配置变量边界、目标函数、绝对变量收敛精度、目标函数收敛精度和最大迭代次数。

### 验证情况

- `BasicMath`：`Debug|x64` 构建通过。
- `BasicMath`：`Release|x64` 构建通过。
- `LowThrustBasic`：`Debug|x64` 构建通过。
- `LowThrustBasic`：`Release|x64` 构建通过。
- `LowThrustBasicEx`：`Debug|x64` 构建和链接通过。
- `LowThrustBasicEx`：`Release|x64` 构建和链接通过。
- 地球到金星 MATLAB 绘图程序可通过切换一行相对路径，单独读取转移、最优转移或交会结果文件，并绘制原有结果图。
- 地球到 Flora MATLAB 绘图程序可读取时间最优转移或交会结果，绘制完整开机轨迹、哈密顿函数、开关函数、节流系数、状态量和协态量，并已通过 MATLAB R2021b 运行验证。
- GTO 到 GEO 示例修改已通过 `Debug|x64` 和 `Release|x64` 构建与链接验证。

## 当前已知问题

- 当前示例程序的 `main()` 仍通过注释代码选择并直接执行单个案例，目前默认执行 GTO 到 GEO 案例，尚未实现运行时选择菜单。
- 项目中部分已有源文件使用本地代码页编码，Visual Studio 构建时存在 `C4819` 编码警告。
- `PSO_DE_NLOPT.cpp` 中的 `opter.set_force_stop(1e-8)` 参数类型为 `int`，`1e-8` 会转换为 `0`，因此没有达到设置数值容差的目的，应进一步确认并修正。

## 待完善事项

### 高优先级

- 为 `LowThrustBasicEx` 增加可交互的案例选择菜单。
- 为时间最优转移、交会和定点搜索流程补充可重复的数值回归测试。

### 中优先级

- 继续将地球到金星、地球到 Flora、GTO 到 GEO 等案例整理为独立案例函数或模块，同时保持一个统一的示例可执行项目。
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

### 2026-09-01

- 将 `ee_top.cpp`、`ee_top_tran.cpp`、`ee_top_rend.cpp` 和 `ee_top_fixed.cpp` 从旧 `GLTOT` 结构迁移到当前 `LowThrustBasic` 项目，移除旧头文件路径和全局 ODE 适配器，并加入工程及筛选器。
- 补齐时间最优求解所需成员参数，统一打靶容差设置和 14 维轨迹输出格式；`LowThrustBasic` 已通过 Debug/Release x64 构建验证。
- 将 `homotopy_ee_fop_tran`、`homotopy_ee_fop_rend`、`homotopy_Tmax_ee_top_tran` 和 `homotopy_Longitude_ee_top_fixed` 统一改为调用 `solve_homotopy`，并保留原有参数阈值、日志和推力同伦飞行时间缩放逻辑。
- 将 `ee_fop_tran.cpp` 从本地代码页转换为 UTF-8，保留原有中文注释内容。
- 将 `Earth2Flora_top.cpp` 适配到当前 `LowThrustBasicEx`，保留原有函数和变量命名，加入示例工程，并生成时间最优转移和交会轨迹结果。
- 确认 `LowThrustBasicEx` 对 `BasicMath`、`BasicOrbit` 和 `LowThrustBasic` 的项目引用有效；示例项目已通过 Debug/Release x64 构建和链接验证。
- 按照 `Earth2Venus_fop.m` 的数据读取与绘图风格更新 `Earth2Flora_top.m`；时间最优轨迹按全程开机统一绘制，不再识别或区分开机段和关机段，并已通过 MATLAB R2021b 运行验证。
- 更新 `Earth2Venus_fop.m`，直接列出三个结果文件的完整相对路径，每次通过取消注释其中一行选择一个文件绘图。
- 绘图内容保持为原有的轨迹、哈密顿函数、开关函数、节流系数、状态量和协态量，不再增加多结果对比图或额外数据校验。
- 美化地球到金星结果图，统一图窗尺寸、字体、线宽、颜色和网格样式，并补充图题、坐标名称、图例以及状态量和协态量标签；已通过 MATLAB R2021b 运行验证。
- 将地球到金星结果图的横纵坐标变量及刻度统一改为 LaTeX 格式，并通过 MATLAB R2021b 解释器验证。
- 为 `test_GTO2GEO_top_tran_global` 增加求解成功后的 14 维轨迹文件输出，结果写入 `output/GTO2GEO_top_tran_global.txt`；示例项目已通过 Debug/Release x64 构建和链接验证。
- 新增 `GTO2GEO_top_tran_global.m`，仿照地球到金星示例绘制 GTO 到 GEO 的二维轨迹，并追加三维轨迹图；脚本不绘制其他状态或性能曲线。

### 2026-08-31

- 抽取通用同伦求解接口，并接入 `homotopy_ee_fop_rend`。
- 完成 `BasicMath` 和 `LowThrustBasic` 的 Debug/Release x64 构建验证。
- 发现 `LowThrustBasicEx` 缺少公共库项目引用，导致链接失败。
- 发现 `PSO_DE_NLOPT.cpp` 中 `set_force_stop(1e-8)` 存在整数参数转换问题。
- 对地球到金星示例的原有控制台输出做了轻量整理，仅增加任务分组标题和更明确的状态标签，保留底层求解过程输出。
- 将 `solve_ee_fop_tran_best` 的过程输出单独划分为 `[Best Transfer Search]` 区域。
- 完成 `output_ee_fop_14d` 的离散轨迹输出实现，并通过 Debug/Release x64 构建验证。
- 调整燃料最优轨迹输出格式为归一化量，并增加哈密顿函数输出。
- 将轨迹输出改为按瞬时轨道周期设置节点，并让每个节点从初始状态独立积分，避免连续分段积分造成末端偏差。
- 建立本项目进度文档。
