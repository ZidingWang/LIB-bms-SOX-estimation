# Lithium-Ion Battery SOX Estimation

[English](#lithium-ion-battery-sox-estimation) | [中文](#锂离子电池-sox-状态估计)

This project estimates four states used by a vehicle battery management system (BMS) for a lithium-ion cell. MATLAB and Simulink share the same estimation functions, first-order RC model, and SOC–temperature calibration maps. Each update uses cell current, terminal voltage, and temperature.

## Requirements

The Simulink model was saved in R2023b. Use MATLAB and Simulink R2023b to run the model. The script entry point also supports MATLAB-only replay.

## Quick Start

Set the project folder as the current folder in MATLAB. Replay the bundled HPPC work cycle in lookup mode.

```matlab
run_sox('hppc.mat')
```

Calling `run_sox` with no arguments uses the same MAT file. The overview figure shows SOC, capacity SOH, standard SOE, and 30 s charge and discharge SOP. Use `run_sox('hppc.mat', true)` to enable online identification. The Simulink model uses the same default file. [HPPC work cycle](hppc.mat) · [MATLAB entry point](run_sox.m) · [Simulink model](SOX_JointEstimator.slx)

## Joint State Estimation

The cell model calculates terminal voltage as `V = OCV - I*R0 - Up`. Current is positive on discharge, and the RC branch models polarization voltage `Up` with time constant `tau = R1*C1`.

Each sample updates SOC and SOH before calculating SOE and SOP. The updated capacity is available to SOE and SOP immediately and enters the next SOC prediction.

### SOC · State of charge

Integrate the previous sample's held current over `Ts` using the estimated capacity `Q` in Ah. Apply the charge efficiency to charging current. Propagate polarization with `a = exp(-Ts/tau)` and `Up_pred = a*Up + (1-a)*R1*I_prev`. At the current sample, evaluate OCV and R0 at the predicted SOC and measured temperature. An extended Kalman filter (EKF) uses the difference between measured and predicted terminal voltage to correct both SOC and polarization.

### SOH · State of health

In lookup mode, use terminal voltage after a qualified rest of 150 s by default as an OCV anchor. In RLS mode, use qualified OCV estimates from identification. Invert each anchor's OCV at its own temperature to get SOC. The default settings require the two SOC values to differ by at least 25 percentage points and screen out anchors where the OCV curve is too flat. Compute `Q_candidate = net_Ah / (SOC1 - SOC2)` using the signed net discharge between the anchors. Smooth candidates within the configured capacity range and report `SOH = Q / Q_fresh`.

### SOP · State of power

For each constant-current pulse, hold R0, R1 and C1 at the starting operating point while SOC, OCV and polarization evolve. Apply the hardware and SOC current limits first. If the voltage predicted over the pulse crosses a limit, bisect the current until the minimum discharge voltage or maximum charge voltage meets its bound. Multiply the resulting signed current by the lowest voltage over the pulse to report sustained power. The estimate covers 0, 1, 10, 30 and 60 s, with 0 s using the immediate ohmic response. Charging is disabled at and below the configured temperature threshold.

### SOE · State of energy

- **Standard SOE (%)** uses a fixed discharge current of 10 A by default. Compute `V = OCV - I*(R0+R1)` along the SOC curve at the measured temperature. Divide the usable energy from the current SOC by the usable energy from full charge under the same conditions.
- **Forecast remaining energy (Wh)** uses signed historical power `P = V*I` to update the expected discharge power in net-discharge windows of 3 Wh by default. At the measured temperature, solve `P = I*(OCV - I*R0)` for the higher-voltage operating point as SOC decreases. Integrate terminal voltage over discharge ampere-hours up to the first discharge limit and use bisection when the final interval crosses the voltage cutoff.

## Online Parameter Identification

Set `cfg.p.enableRLS = true` to use forgetting-factor recursive least squares (FFRLS). Within the active SOC–temperature node, the OCV baseline is advanced by current integration and evaluated on the calibration map. The estimator fits `[c, a, b0, b1]` to the terminal voltage after subtracting that baseline, with a zero-order hold on current. The default forgetting factor is 0.98 for a sampling interval of 1 s.

```text
y[k]   = V[k] - OCV_base[k]
y[k]   = c + a*y[k-1] + b0*I[k] + b1*I[k-1]
OCV[k] = OCV_base[k] + c/(1-a)
R0     = -b0
R1     = (a*R0 - b1)/(1-a)
C1     = -Ts/(R1*log(a))
```

FFRLS accumulates regression data within the active node. A fit must pass dwell-time, current-excitation, and voltage-residual checks. For a valid fit, R0, R1, and C1 are screened individually using `cfg.p.rlsMaxRelativeChange` (0.5 by default). Each parameter keeps its previous value when its own change exceeds the threshold. The first comparison uses the calibrated node values.

OCV from a valid fit is screened separately for the SOH anchors. For SOC, the default `cfg.p.alphaR = 0.9` applies **0.9 × calibration + 0.1 × identification** to each accepted parameter at the active node. The next EKF update uses the effective parameter maps for its voltage prediction, with `tau = R1*C1` calculated after lookup. Capacity updates when two qualified anchors span enough SOC and yield a candidate within the configured range.

## Calibration and Data Replay

Keep the four calibration CSVs in one folder on the same grid. Use `soc` as the first column, with values from 0 to 1, and numeric temperature headers in °C for the remaining columns. The bundled header is `soc,-20,-10,0,15,25,45`. Valid OCV entries in each column must be contiguous and increase with SOC.

**OCV interpolation follows SOC first, then temperature.** Construct an SOC–OCV curve with PCHIP at each of the two calibration temperatures bracketing the measured temperature. At the same SOC, linearly interpolate between the two OCV values according to the measured temperature's fractional position between those calibration temperatures. This preserves monotonicity within the SOC range shared by both curves, and the same curve is used to look up OCV from SOC or invert OCV to SOC. R0, R1 and C1 use PCHIP along temperature first and SOC second.

| Map | Parameter | Unit |
|---|---|---|
| [ocv.csv](cell_maps/ocv.csv) | Open-circuit voltage | V |
| [r0.csv](cell_maps/r0.csv) | Ohmic resistance | Ω |
| [r1.csv](cell_maps/r1.csv) | Polarization resistance | Ω |
| [c1.csv](cell_maps/c1.csv) | Polarization capacitance | F |

Use `sox.config('path/to/cell_maps')` to load a cell's calibration folder. Set `cfg.p.fresh_Ah`, `cfg.p.initial_Ah`, and the operating limits for that cell. [Configuration](+sox/config.m)

For another work cycle, save a table named `measurement` in a MAT file. Use synchronized `current_A` and `voltage_V` columns, with optional `time_s` and `temperature_C` columns. Use uniform sampling and set `cfg.inputCurrentSign = -1` for charge-positive records. If timestamps or temperature are omitted, set `cfg.p.Ts` or `cfg.temperature_C`, respectively.

```matlab
cfg = sox.config();
cfg.p.enableRLS = true;
cfg.p.initialSOC = 0.80;
r = run_sox('hppc.mat', cfg, 'results');
```

Set `cfg.p.initialSOC` to the initial SOC of the record. Use `r = run_sox('hppc.mat', cfg, false, false)` for MATLAB-only replay. For interactive Simulink replay, use `mdl = run_sox('model', 'hppc.mat', cfg)` to load the measurements, calibration maps, and settings into the model workspace. Then call `open_system(mdl)` and select **Run**.

With default Simulink settings, `run_sox` uses `tempdir/LIB-bms-SOX-estimation/<release>` as the build directory when you run it from the project folder.

## Outputs

| Output | Contents |
|---|---|
| `r.states` | Four state trajectories, forecast remaining energy, and 30 s charge and discharge power |
| `r.trace` | Voltage predictions, identified OCV, `r0_id_Ohm`, `r1_id_Ohm`, `c1_id_F`, capacity anchors, and power limits for all horizons |
| `r.onlineMap` | Effective and identified R0, R1, C1, derived time constants, and per-node update counts |
| `r.metrics` | Error summary |

The third argument sets the output folder. The example above saves `states.csv`, `metrics.csv`, and the overview figure `sox_overview.png` in `results`. The estimation and map lookup functions live in [+sox](+sox/).

## License

The MIT License applies to the MATLAB code, Simulink model, and project documentation. Redistribution rights for the calibration CSVs in `cell_maps/` are handled separately. [MIT License](LICENSE)

# 锂离子电池 SOX 状态估计

[English](#lithium-ion-battery-sox-estimation) | [中文](#锂离子电池-sox-状态估计)

本项目面向车用锂离子电芯，使用电流、端电压和温度估计电池管理系统（BMS）所需的四项状态。MATLAB 与 Simulink 共用一阶 RC 等效电路、SOC–温度标定表和状态估计函数。

## 运行环境

Simulink 模型保存于 R2023b。运行模型使用 MATLAB 和 Simulink R2023b。纯脚本回放可仅使用 MATLAB。

## 快速开始

将项目目录设为 MATLAB 当前文件夹，按默认查表模式回放随附的 HPPC 工况。

```matlab
run_sox('hppc.mat')
```

直接运行 `run_sox` 也会读取同一个 MAT 文件，并弹出 SOC、容量 SOH、标准 SOE 和 30 秒充放电 SOP 四联图。运行 `run_sox('hppc.mat', true)` 可启用在线辨识。Simulink 模型默认读取同一个文件。[HPPC 工况](hppc.mat) · [MATLAB 入口](run_sox.m) · [Simulink 模型](SOX_JointEstimator.slx)

## SOX 联合估计

一阶 RC 模型按 `V = OCV - I*R0 - Up` 计算端电压，放电电流为正。RC 支路描述极化电压 `Up`，其时间常数为 `tau = R1*C1`。

每一拍先更新 SOC 和 SOH，再计算 SOE 和 SOP。更新后的容量当拍用于 SOE 和 SOP，并反馈给下一拍的 SOC 预测。

### SOC · 荷电状态

将上一拍的保持电流按采样周期 `Ts` 做安时积分，用估计容量 `Q` 换算 SOC 变化量，充电电流按库仑效率折算。极化电压按 `a = exp(-Ts/tau)` 和 `Up_pred = a*Up + (1-a)*R1*I_prev` 递推。用预测 SOC 和本拍温度查得 OCV、R0，计算预测端电压。扩展卡尔曼滤波（EKF）根据本拍实测电压与预测值的差，同时修正 SOC 和极化电压。

### SOH · 健康状态

查表模式用静置达到设定时长（默认 150 秒）后的端电压作为 OCV 锚点，在线辨识模式用通过筛选的辨识 OCV。将两个锚点按各自温度反查为 SOC。默认要求两点相差至少 25 个百分点，并排除 OCV 曲线过平的锚点。用两点间的净放电安时量计算 `Q_candidate = net_Ah / (SOC1 - SOC2)`，对落在配置范围内的容量候选值做平滑更新，最后输出 `SOH = Q / Q_fresh`。

### SOP · 功率状态

假设脉冲内电流恒定，R0、R1、C1 固定在起始工作点，SOC、OCV 和极化电压随脉冲演化。先按硬件电流上限和 SOC 边界限流。若预测的脉冲端电压越界，再二分搜索电流，使整段脉冲的最低放电电压或最高充电电压满足限值。用最终的有符号电流乘以脉冲内最低端电压，得到可持续功率。输出瞬时及 1、10、30、60 s 的充放电功率。瞬时功率使用欧姆压降，电芯温度达到或低于配置门槛时禁用充电。

### SOE · 能量状态

- **标准 SOE（%）** 默认用 10 A 恒流。在实测温度下沿 SOC 计算 `V = OCV - I*(R0+R1)`，分别积分得到当前 SOC 和满充状态的可用能量，取两者之比。
- **工况预计剩余能量（Wh）** 用 `P = V*I` 计算带充放电符号的历史功率，默认每累计 3 Wh 净放电能量更新未来平均功率。在实测温度下，随 SOC 下降用 `P = I*(OCV - I*R0)` 求负载端电压，取高电压解。对截止前的放电安时量做电压积分，最后一个步长若跨过截止电压，则用二分法定位截止点并计入可放电量。

## 在线参数辨识

设置 `cfg.p.enableRLS = true` 后，启用带遗忘因子的递归最小二乘（FFRLS）。在当前 SOC–温度节点内，先用电流积分推进 SOC 基准，再查表得到 OCV 基准。用扣除基准后的端电压和零阶保持的电流拟合四个系数 `[c, a, b0, b1]`。采样周期为 1 s 时，默认遗忘因子为 0.98。

```text
y[k]   = V[k] - OCV_base[k]
y[k]   = c + a*y[k-1] + b0*I[k] + b1*I[k-1]
OCV[k] = OCV_base[k] + c/(1-a)
R0     = -b0
R1     = (a*R0 - b1)/(1-a)
C1     = -Ts/(R1*log(a))
```

FFRLS 在当前节点内持续积累回归数据。回归结果需通过最短停留时间、电流激励和电压残差检查。R0、R1、C1 再分别用 `cfg.p.rlsMaxRelativeChange`（默认 0.5）筛选。某项相对上一有效值的变化超过门限时，该项沿用原值，其余合格项继续更新。各项首次比较使用节点标定值。

SOH 对辨识 OCV 单独检查，通过后用于反查容量锚点。SOC 使用融合后的电路参数表。默认 `cfg.p.alphaR = 0.9`，当前节点的每个合格参数按 **0.9 × 标定值 + 0.1 × 辨识值** 更新。新表参与下一拍 EKF 的电压预测，先查得生效的 R1、C1，再计算 `tau = R1*C1`。两个合格锚点的 SOC 间隔达标，且容量候选值落在设定范围内时，才更新容量。

## 标定与工况回放

将四张标定 CSV 放在同一目录，并使用相同的 SOC 和温度节点。首列为 `soc`，取值为 0 到 1 的小数，其余列的表头为摄氏温度数值。随附表头为 `soc,-20,-10,0,15,25,45`。OCV 表每列的有效值需连续递增。

**OCV 先沿 SOC 插值，再沿温度插值。** 找到实测温度两侧的标定温度，在各自温度下沿 SOC 做 PCHIP，得到两条 SOC–OCV 曲线。对同一个 SOC，再按实测温度在两个 OCV 值之间做线性插值。插值限定在两条曲线共同有效的 SOC 区间内，以保持 OCV 随 SOC 单调。由 SOC 查 OCV 和由 OCV 反查 SOC 使用同一条曲线。R0、R1 和 C1 按先温度、后 SOC 的顺序做 PCHIP。

| 标定表 | 参数 | 单位 |
|---|---|---|
| [ocv.csv](cell_maps/ocv.csv) | 开路电压 | V |
| [r0.csv](cell_maps/r0.csv) | 欧姆内阻 | Ω |
| [r1.csv](cell_maps/r1.csv) | 极化电阻 | Ω |
| [c1.csv](cell_maps/c1.csv) | 极化电容 | F |

使用 `sox.config('path/to/cell_maps')` 加载电芯的四张标定表。按电芯设置新鲜容量 `cfg.p.fresh_Ah`、初始容量 `cfg.p.initial_Ah` 和运行限值。[参数配置](+sox/config.m)

回放其他工况时，将名为 `measurement` 的表格保存到 MAT 文件。表格包含同步的 `current_A` 和 `voltage_V` 列，也可提供 `time_s` 和 `temperature_C` 列。数据需等间隔采样。以充电为正的记录请设置 `cfg.inputCurrentSign = -1`。没有时间或温度列时，分别用 `cfg.p.Ts` 和 `cfg.temperature_C` 指定。

```matlab
cfg = sox.config();
cfg.p.enableRLS = true;
cfg.p.initialSOC = 0.80;
r = run_sox('hppc.mat', cfg, 'results');
```

将 `cfg.p.initialSOC` 设为工况起点的 SOC。仅用 MATLAB 回放时，运行 `r = run_sox('hppc.mat', cfg, false, false)`。在 Simulink 中交互回放时，运行 `mdl = run_sox('model', 'hppc.mat', cfg)`，将工况数据、标定表和配置加载到模型工作区。随后运行 `open_system(mdl)` 并点击 **Run**。

在默认 Simulink 设置下，从项目目录运行 `run_sox` 时，构建缓存位于 `tempdir/LIB-bms-SOX-estimation/<release>`。

## 输出

| 输出 | 内容 |
|---|---|
| `r.states` | 四项状态时序、预计剩余能量和 30 s 充放电功率 |
| `r.trace` | 端电压预测、辨识的 OCV、`r0_id_Ohm`、`r1_id_Ohm`、`c1_id_F`、容量锚点及各时长的功率限值 |
| `r.onlineMap` | 生效与辨识的 R0、R1、C1、相应的时间常数及各节点更新次数 |
| `r.metrics` | 误差统计 |

第三个参数指定输出目录。上面的示例会在 `results` 中生成 `states.csv`、`metrics.csv` 和四联图 `sox_overview.png`。状态估计和标定查表函数位于 [+sox](+sox/)。

## 许可证

MIT 许可适用于 MATLAB 代码、Simulink 模型和项目文档。`cell_maps/` 内标定数据的再发布权限单独确认。[MIT 许可证](LICENSE)
