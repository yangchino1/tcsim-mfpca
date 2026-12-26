# TCsim：基于多元函数主成分分析的热带气旋全路径模拟

[English](README.md) | **简体中文**

> 本文件是 [README.md](README.md) 的中文版本；如中英文内容不一致，以英文版本和代码为准。

本项目实现了 Yang et al. (2021) 提出的基于多元函数主成分分析（MFPCA）的热带气旋全路径模拟方法：

> Yang, C., Xu, J., & Yin, J. (2021). Stochastic simulation of tropical cyclones
> for risk assessment at one go: A multivariate functional PCA approach.
> *Earth and Space Science*, 8, e2021EA001748.
> https://doi.org/10.1029/2021EA001748

每条风暴用生命期内的要素函数表示：经度、纬度、最大风速、最低气压（若有）、年积日的正弦/余弦、纬向和经向平移分量、相对生命期，以及可选的最大风速半径（RMW）。MFPCA 给出有限维的 Karhunen–Loève 表示。前 `d` 个主成分得分作为固定效应，取自一条历史风暴；其余得分为随机正态效应。年风暴频次由 Conway–Maxwell–Poisson（CMP）回归生成，模拟路径再经过后处理，得到类似最佳路径资料的记录。

## 环境要求

R（在 R 4.6.2 下测试）及以下 R 包：

```r
install.packages(c(
  "MFPCA", "funData", "fda", "foreach", "Matrix", "mice",
  "COMPoissonReg", "geosphere", "ncdf4", "maps"
))
```

`maps` 只用于绘制路径对比图；其余包用于模拟流程。

## 依赖包许可

本流程调用的是单独安装的 R 包，仓库中不包含这些包的源代码。当前测试版本的 `License` 字段如下：

| 软件包 | 许可证字段 |
|---|---|
| MFPCA | GPL-2 |
| funData | GPL-2 |
| fda | GPL (>= 2) |
| foreach | Apache License 2.0 |
| Matrix | GPL (>= 2) |
| mice | GPL (>= 2) |
| COMPoissonReg | GPL-2 或 GPL-3 |
| geosphere | GPL (>= 3) |
| ncdf4 | GPL (>= 3) |
| maps | GPL-2 |

R 本身按 GPL-2 或 GPL-3 分发。上述依赖中既有仅 GPL-2 的包（`MFPCA`、`funData`、`maps`），也有 GPL-3 或更高版本的包（`geosphere`、`ncdf4`）。如果把这些包与项目代码一起打包成一个整体作品，GPL-2 和 GPL-3 的条款将无法相互兼容。因此本仓库保持依赖独立：用户从 CRAN 自行安装，项目代码单独分发。发布前请检查 CRAN 的当前元数据；如果复制或修改了依赖包或补充材料中的代码，还需核对这些来源的许可。

## 代码结构

```text
bt_sim.R              程序入口和命令行接口
R/config.R            默认配置、海域覆盖和气压策略
R/data-prep.R         IBTrACS 读取、质控、插补和填充
R/mfpca-fit.R         MFPCA 拟合和自动确定秩
R/ladle.R             ladle 阶数选择
R/occurrence.R        CMP 年频次模型
R/simulation.R        主成分得分模拟和路径后处理
R/netcdf-io.R         NetCDF 输出
R/plot-tracks.R       Figure 3 风格路径绘图函数
R/workflow.R          端到端流程
scripts/plot_fig3.R   Figure 3 风格绘图脚本
tests/test-helpers.R  基础 R 单元测试
figures/              README 中使用的对比图
output/               生成的模拟结果和诊断文件（不纳入版本管理）
```

## 海域覆盖范围

默认使用美国 HURDAT2 和 JTWC 最佳路径资料合并覆盖的海域。海域由 `USA_ATCF_ID` 的前两个字母选择（即 IBTrACS 的 ATCF 标识符）；代码用 IBTrACS 中的 `USA_AGENCY` 值核对所请求的海域是否属于这一覆盖范围。下表只描述美国资料的覆盖。此外，`agency = "cma"` 支持中国气象局（CMA）的西北太平洋最佳路径字段（见下文"数据来源"）：CMA 记录按 `BASIN == "WP"` 选取、以 `SID` 为风暴标识。

| 海域 | ATCF 前缀 | IBTrACS 中的美国资料 | `USA_AGENCY` 取值 | 完整 `USA_PRES` 起始年 | `USA_RMW` 起始年 |
|---|---|---|---|---|---|
| 北大西洋 | `AL` | HURDAT2 | `hurdat_atl` | 1992 | 2001 |
| 东北太平洋 | `EP` | HURDAT2 / JTWC | `hurdat_epa`、`jtwc_ep` | 2001 | 2001 |
| 中北太平洋 | `CP` | HURDAT2 / JTWC | `hurdat_epa`、`jtwc_cp` | 2001 | 2001 |
| 西北太平洋 | `WP` | JTWC | `jtwc_wp` | 2002 | 2001 |
| 北印度洋 | `IO` | JTWC | `jtwc_io` | 2002 | 2001 |
| 南半球 | `SH` | JTWC | `jtwc_sh` | 2002 | 2002 |

`agency = "usa"` 时，`USA_PRES` 完整覆盖的起始年取自 v04r01 文件（6 小时 main-track 记录，2025 年 4 月版本），不在此表内的海域（例如 `SL`）会被拒绝。IBTrACS 中个别片段的 `USA_AGENCY` 可能是 `atcf` 或 `cphc`，这些仍属于美国来源，代码予以保留。3 小时插值记录的 `USA_AGENCY` 常有缺测，因此代码不会因为该字段缺失而删除记录；海域选择仍按 ATCF 前缀进行。

### 气压（`PRS`）策略

`use_pressure` 控制最低中心气压是否进入 MFPCA：

* `use_pressure = NULL`（默认）：只有当 `season_start` 不早于该海域的完整气压起始年时，才纳入 `PRS`；否则不纳入 `PRS`，并打印提示。
* `use_pressure = TRUE`：要求 `season_start >= pressure_start`；起始年过早会报错。
* `use_pressure = FALSE`：不纳入 `PRS`。

因此，默认情况下 AL 从 2001 年开始的模拟包含气压，而 WP 从 2001 年开始的模拟有 8 个要素函数、不含气压。若要在 WP 中加入气压，应使用 `--season_start=2002`（或更晚）并设置 `--use_pressure=TRUE`。

`agency = "cma"` 时，`CMA_PRES` 自 1980 年起有值、逐年缺测由插补补齐，`season_start >= 1980` 即纳入 `PRS`（见下文"数据来源"）。

### 最大风速半径（`RMW`）策略

`USA_RMW` 是可选变量，默认**不纳入**（`use_rmw = FALSE`）。`USA_RMW` 的单位是海里（nmile），只在有美国气压资料的时段有值，但缺测更多。第一个可用的 `USA_RMW` 年份见上表。若 `use_rmw = TRUE`，`season_start` 必须不早于该年份，否则程序会报错并提示改用更晚的起始年或 `use_rmw = FALSE`。

启用 RMW 时：

* RMW 的缺测与其余模型变量（`PRS`、`VX`/`VY`）一起插补；风速与位置的缺测从不插补（见下文"缺测处理"）。插补使用 `mice` 的 `method = "rf"`，生成 `m` 组插补（默认 5 组），并对所有完成数据取平均；最大风速以及（若纳入模型的）气压变量作为预测变量，从而利用 RMW 与风速之间大致成反比的关系。
* 风暴消亡后，较短路径用 `rmw_fill` 填充。默认值为 `"last"`：延续该风暴最后一条观测（或插补）记录的 RMW，因此不会给所有风暴施加同一个统一上限。也可以指定固定值（单位为海里，例如 `1000`）。这体现了风暴减弱、路径结束附近半径趋于增大的特点。
* 默认把整个 RMW 流程放到对数尺度（`rmw_transform = "log"`）：插补、填充、MFPCA 和模拟都使用 `log(RMW)`，模拟结束后再取指数还原。对数尺度能保证 RMW 恒为正、无需截断，使严重右偏的半径分布接近对称，并更直接地表达 RMW 与风速的乘性反比关系。`rmw_transform = "identity"` 则在原始海里尺度上运行同一流程。默认输出文件名会记录尺度：log 尺度为 `_rmw`，identity 尺度为 `_rmw_identity`（例如 `output/tc_sim_AL_6h_rmw.nc` 与 `output/tc_sim_AL_6h_rmw_identity.nc`）。
* 模拟的 RMW 取最接近的整数，并用 `rmw_min`（默认 5 nmile）设置下限；**默认不设上限**（`rmw_max = NULL`）。`rmw_max = "auto"` 表示按该海域插补后的最大 RMW 截断，也可指定固定海里数值。不设上限时，对数尺度流程偶尔会产生超过观测最大值的 RMW（例如 WP 3 小时、5000 年运行中出现 377 nmile，而观测最大为 230 nmile）；需要严格保持在观测范围内时，请使用 `"auto"` 或指定数值。所有变量的单位与最佳路径资料保持一致：`rmw` 及 `rmw_min`/`rmw_max` 为海里，`mws` 为节，`pres` 为 hPa，`lon`/`lat` 为度。若模型不含 RMW，则输出中不写入 `rmw` 变量。

常用命令：

```r
Rscript bt_sim.R --use_rmw=TRUE
Rscript bt_sim.R --use_rmw=TRUE --rmw_fill=last --impute_m=5
Rscript bt_sim.R --use_rmw=TRUE --rmw_transform=identity
Rscript bt_sim.R --use_rmw=TRUE --rmw_fill=1000 --rmw_transform=log
Rscript bt_sim.R --use_rmw=TRUE --rmw_max=auto
Rscript bt_sim.R --use_rmw=TRUE --rmw_max=230
```

### 缺测处理（插补规则）

对所有 `agency` 一致：**风速与位置从不插补**——`USA_WIND`（或 `CMA_WIND`）、`LON`、`LAT` 任一缺测的记录在数据准备阶段整行删除；若这类缺测意外进入插补步骤，程序直接报错。其余模型变量（`PRS`、`RMW`、`VX`/`VY`）的缺测用 `mice`（`method = "rf"`，`m` 组取平均，默认 5 组）插补，且**只改写缺测单元格**：插补后观测值保持不变。模型变量全部无缺测时，插补步骤自动跳过。

美国资料中这类风速缺测只出现在路径尾部，删行仅缩短路径、不破坏等间隔时间网格；CMA 资料中个别风暴存在路径中间的风速缺测，删行会打开时间空洞（当前样本 2 条风暴、缺口 18/60 小时）——这类不规则间距的风暴整条删除，因为 MFPCA 以记录序号作为时间轴。

## 数据来源（`agency`）

`agency` 选择最佳路径资料的来源。默认 `usa` 使用美国来源字段（HURDAT2/JTWC，即上文各节描述的默认行为）；`agency = "cma"` 使用中国气象局（CMA）的最佳路径字段，仅适用于西北太平洋（`basin` 强制为 `WP`）：

* 提取字段为 `SID`、`TRACK_TYPE`、`SEASON`、`ISO_TIME`、`LON`、`LAT`、`CMA_CAT`、`CMA_WIND`、`CMA_PRES`、`STORM_SPEED`、`STORM_DIR`；风暴标识用 `SID` 取代 `USA_ATCF_ID`。
* 建模样本取 `TRACK_TYPE == "main"` 且生命史中 `CMA_CAT` 至少达到 2 的风暴；`CMA_CAT = 9`（级别不明）不计入该筛选。
* CMA 风速为 2 分钟平均，单位仍是节。两个风速阈值由数据确定而非沿用美国常数：`mws_min` = 建模样本中 `CMA_WIND` 的最小值（当前样本为 15 kt）；模拟分段的 LMI 阈值 = `CMA_CAT == 2` 记录的最小风速（当前样本为 26 kt），作为"生命史达到 2 级"的风速代理。模拟风速不取 5 的倍数，按最接近整数输出（`mws_round = 1`）。
* CMA 没有 RMW：`use_rmw = TRUE` 与 `agency = "cma"` 同用会报错。
* `CMA_PRES` 自 1980 年（输入文件起始年）起有值，但逐年有缺测：`use_pressure` 默认在 `season_start >= 1980` 时纳入 `PRS`，缺测由插补补齐（模型变量无缺测时自动跳过插补）。
* 默认输出文件名带 `_cma` 标记，例如 `output/tc_sim_WP_6h_cma.nc`；`--obs_output` 写出 `..._cma_obs.nc`，其中 `mws`/`pres`/`cat` 分别为 `CMA_WIND`/`CMA_PRES`/`CMA_CAT` 的原始值。

```r
Rscript bt_sim.R --agency=cma
```

## 时间分辨率

`time_resolution` 选择 3 小时或 6 小时记录，默认 6 小时。IBTrACS 的 3 小时数据主要由 6 小时源记录插值得到：位置用样条插值，风速、气压等非位置变量用线性插值；WMO 的风速和气压报告不做插值（IBTrACS v04r01 Technical Details 第 3、6 节）。因此 3 小时模拟的每条路径记录数约为 6 小时的两倍，B 样条基更大，MFPCA 和 bootstrap 计算明显更慢。只有在确实需要更高时间分辨率时才使用。3 小时数据下 MFPCA 可能提示单变量特征函数超过 1000 个，这是正常现象。

## 快速开始

在仓库根目录放置 IBTrACS CSV（或通过 `--input` 指定路径），然后运行：

```r
Rscript bt_sim.R
```

默认输出为 `output/tc_sim_AL_6h.nc`（文件名包含海域和时间分辨率；若启用 RMW，默认 log 尺度后缀为 `_rmw`，`--rmw_transform=identity` 时为 `_rmw_identity`，例如 `output/tc_sim_AL_6h_rmw.nc`）。示例：

```r
# 100 年测试，20 次 ladle bootstrap
Rscript bt_sim.R --nyears=100 --nboot=20 --output=output/tc_sim_AL_6h_test.nc

# 3 小时数据（更慢）
Rscript bt_sim.R --time_resolution=3

# WP，不含气压（与论文的 WNP 设置一致）
Rscript bt_sim.R --basin=WP --season_start=1980 --season_end=2018 --use_pressure=FALSE

# WP，从 2002 年起加入气压
Rscript bt_sim.R --basin=WP --season_start=2002 --use_pressure=TRUE

# 可选的 USA_RMW 变量
Rscript bt_sim.R --basin=AL --use_rmw=TRUE

# CMA 数据（仅 WP，生命史达到 CMA_CAT >= 2）
Rscript bt_sim.R --agency=cma
```

## 命令行选项

Option 列给出的是示例值；省略某个选项时，使用 Default 列中的默认值（与 `R/config.R` 中 `default_config()` 一致）。

| 选项（示例） | 默认值 | 含义 |
|---|---|---|
| `--input=PATH` | `ibtracs.since1980.list.v04r01.csv` | IBTrACS CSV 路径 |
| `--output=PATH` | `output/tc_sim_<BASIN>_<res>h[_rmw|_rmw_identity].nc` | NetCDF 输出路径 |
| `--obs_output=auto` | `NULL`（不写出） | 纯观测 NetCDF 路径；`auto` 表示 `output/tc_sim_<BASIN>_<res>h[_rmw]_obs.nc` |
| `--basin=AL` | `AL` | 海域前缀：`AL`、`EP`、`CP`、`WP`、`IO`、`SH` |
| `--agency=usa` | `usa` | 数据来源：`usa`（HURDAT2/JTWC）或 `cma`（仅 WP，见"数据来源"一节） |
| `--season_start=2001` | `2001` | 起始年份 |
| `--season_end=2025` | `NULL`（使用最新可用年份） | 结束年份 |
| `--use_pressure=TRUE` | `NULL`（自动判断） | 纳入/要求 `PRS`（`FALSE` 表示排除） |
| `--use_rmw=TRUE` | `FALSE` | 纳入 `USA_RMW` 作为 MFPCA 变量 |
| `--time_resolution=6` | `6` | 3 小时或 6 小时记录 |
| `--min_track_length=2` | `2` | 观测路径在首个有效风速后的最少记录数 |
| `--min_segment_length=2` | `2` | 模拟分段的最少记录数 |
| `--nyears=1000` | `1000` | 模拟年数 |
| `--nboot=206` | `NULL`（当前样本为 206） | ladle bootstrap 次数（`floor(n / 2)`） |
| `--p=rank` | `rank` | ladle 的 `p` 规则：`rank` 或 `basis` |
| `--fixed_rank=14` | `NULL`（使用 ladle 估计） | 覆盖 ladle 估计的 `d` |
| `--impute_m=5` | `5` | mice 插补组数；全部取平均 |
| `--pressure_fill=auto` | `NULL`（自动） | 消亡后气压填充：海域最大值或指定 hPa 数值 |
| `--rmw_transform=log` | `log` | RMW 流程尺度：`identity` 或 `log` |
| `--rmw_fill=last` | `last` | 消亡后 RMW 填充：`last` 或指定海里数值 |
| `--rmw_min=5` | `5` | 模拟 RMW 的下限（海里） |
| `--rmw_max=NULL` | `NULL`（不设上限） | 模拟 RMW 上限：`NULL`（不设上限）、`auto`（海域最大值）或指定海里数值 |
| `--seed=7654321` | 各步骤不同（见下文） | 同时重置插补、ladle、发生模型和模拟的随机种子 |
| `--no_impute=TRUE` | `FALSE` | 关闭插补；若有缺测则报错 |
| `--diagnostics=FALSE` | `TRUE` | 关闭诊断文件输出 |
| `--plot_ladle=FALSE` | `TRUE` | 关闭 ladle 图 |
| `--save_model=FALSE` | `TRUE` | 关闭拟合模型 RDS 输出 |
| `--verbose=FALSE` | `TRUE` | 关闭进度信息 |

各步骤的默认随机种子分别为：插补 `1234567`、ladle bootstrap `7654321`、发生模型 `2345678`、路径模拟 `7654321`。使用 `--seed` 会把四者统一设为同一个值。

相对路径相对于 `bt_sim.R` 所在目录解析。完整配置见 `R/config.R`。

## 输出

NetCDF 文件的时间维和风暴维为 `(rec, num)`，风暴标识符维为 `(nchar, num)`：

| 变量 | 单位 | 说明 |
|---|---|---|
| `sid` | | 风暴 ID（`模拟年份-分段序号`） |
| `year` | 年 | 模拟年份（非闰年） |
| `date` | 天 | 年积日，1–365 |
| `hour` | 小时 | UTC 时次（6 小时数据为 `0, 6, 12, 18`；3 小时数据每隔 3 小时） |
| `lon`, `lat` | 度 | 中心经纬度 |
| `mws` | 节 | 最大持续风速 |
| `pres` | hPa | 最低海平面气压（模型不含 `PRS` 时不写入） |
| `rmw` | 海里 | 最大风速半径，整数（模型不含 `RMW` 时不写入） |
| `spd` | 节 | 风暴移动速度 |
| `dir` | 度 | 风暴移动方向（从正北顺时针） |

短于 `min_segment_length`（默认 2 条记录）的模拟分段会被丢弃。移动速度在首、末记录分别使用前向、后向差分，内部记录使用中心差分；移动方向使用指向下一记录的方位，但最后一条记录改为使用前一条记录的后向差分。因此，长度为 2 的分段也具有完整的移动速度和方向。该参数与观测路径的 `min_track_length` 是两个独立设置。

对于输出 `output/tc_sim_AL_6h.nc`（或 `..._rmw.nc` / `..._rmw_identity.nc`），同目录下的诊断文件以输出文件名的主干为前缀：`_ladle_curve.csv`、`_model_summary.txt`、`_sessionInfo.txt`、`_ladle_plot.png`，以及默认生成的 `_model.rds`。路径对比绘图脚本需要模型 RDS。

若指定 `--obs_output`（`auto` 或路径），另写出未插补的纯观测记录 NetCDF（`..._obs.nc`）：行集与建模样本一致（相同的海域、时段、时间分辨率、首风速截断与 LMI 过滤），变量与模拟输出相同（`sid`、`year`、`date`、`hour`、`lon`、`lat`、`mws`、`pres`、`spd`、`dir`，启用 RMW 时含 `rmw`），所有空缺保留为 `NA`，不做插补与消亡后填充。该文件可用于评估插补效果，也可为评估模拟路径提供最原始的观测基准。

## 路径对比图

仓库附带 Figure 3 风格的绘图程序。上图为观测最佳路径（红）与拟合路径（蓝），下图为观测路径（红）与模拟路径（蓝）。程序读取 `output/tc_sim_<BASIN>_<res>h[_rmw|_rmw_identity].nc` 及其对应的 `_model.rds`。

```r
# AL 对比图（使用已保存的模型和模拟结果）
Rscript scripts/plot_fig3.R --basin=AL

# WP 对比图
Rscript scripts/plot_fig3.R --basin=WP

# 两个海域都画
Rscript scripts/plot_fig3.R --basin=all

# 包含 RMW 的模型
Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE

# 原始海里尺度的 RMW 模型
Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE --rmw_transform=identity
```

程序输出 `figures/fig3_AL.png` 和 `figures/fig3_WP.png`。坐标范围与 Yang et al. (2021) 一致：AL 为 110°W–10°E、10–70°N；WP 为 100°E–180°E、0–50°N。越过日界线的 WP 路径在 180°E 处截断。在上图中，观测与拟合路径几乎重合，红线通常会遮住蓝线，这与论文 Figure 3 的说明一致。

![AL 观测、拟合和模拟路径](figures/fig3_AL.png)

![WP 观测、拟合和模拟路径](figures/fig3_WP.png)

这里的图使用当前 IBTrACS v04r01 样本：AL 为 2001–2025 年、6 小时、412 条风暴、含气压；WP 为 2001–2025 年、6 小时、609 条风暴、不含气压；每个海域模拟 1000 年。

## 与 Yang et al. (2021) 的差异

本实现遵循论文的模型，但把以下选择明确化、可配置化：

* **资料版本和时段。** 代码默认使用 IBTrACS v04r01（截至 2025 年），从 2001 年开始；论文使用的是 AL 1980–2019、WP 1980–2018。所有时段均可配置。
* **海域覆盖。** `agency = "usa"` 只接受上表中 HURDAT2/JTWC 覆盖的海域；`agency = "cma"` 按 CMA 字段选取 WP 海域。
* **气压可用性。** 只有当所请求的时段不早于该海域完整气压起始年时才纳入 `PRS`，否则不纳入。论文对 AL 使用气压，对 WP 不使用气压。
* **时间分辨率。** 同时支持 6 小时（默认）和插值的 3 小时记录。论文使用 6 小时数据。
* **最大风速半径。** `USA_RMW` 为可选的 MFPCA 变量，默认不启用。启用时，缺测通过多重插补并取全部 mice 插补结果的平均；消亡后默认按每条风暴最后一条 RMW 填充（`rmw_fill = "last"`），也可指定固定半径。RMW 流程默认在对数尺度运行（`rmw_transform = "log"`，`"identity"` 为原始尺度），模拟 RMW 以整数输出，下限为 `rmw_min`（5 海里）；默认不设上限（`rmw_max = NULL`），可选 `"auto"`（海域最大值）或固定海里数值。
* **LMI 阈值。** 论文文字中的阈值是 34 kt，代码使用 35 kt，因为美国风速和模拟 MWS 都是 5 kt 的倍数；`lmi_threshold` 可配置。`agency = "cma"` 时该阈值为建模样本中 `CMA_CAT == 2` 的最小风速（当前样本 34 kt），模拟风速取整而非 5 的倍数。
* **消亡后气压。** 默认使用该海域建模样本中插补后的 `USA_PRES` 最大值，可通过 `pressure_fill`（或 `--pressure_fill`）覆盖。论文使用 Knaff–Zehr 风压关系得到的 1021.36 hPa。当前样本的各海域最大值为 AL 1024、EP 1021、CP 1018、WP/IO/SH 1014 hPa。（`agency = "cma"` 改为该海域插补后的 `CMA_PRES` 最大值。）
* **发生模型样本。** 年频次由同一个经过 LMI 过滤的路径样本计算，并包含零风暴年份。
* **日期后处理。** 论文指出反三角函数得到的日期不必严格规则；本实现默认将其规则化为规则时间步。设置 `regularize_dates = FALSE` 可保留原始反三角函数日期。
* **Ladle 实现。** 在计算 bootstrap 子空间重叠前，将 MFPCA 特征向量从系数空间转换为函数空间正交坐标；默认 `p = "rank"`（非零协方差特征值个数），bootstrap 使用有放回抽样。bootstrap 样本量为 `floor(n / 2)`，与 Luo and Li (2016) 一致。这是针对 MFPCA 的具体实现，并非补充材料中多方法 `ladle()` 函数的复制。
* **可复现性和输出。** 每个随机步骤有独立种子；输出文件名包含海域和时间分辨率；诊断文件和拟合模型按海域分别保存。
* **CMP 发生模型。** 使用 `COMPoissonReg::glm.cmp`，遵循 Sellers and Shmueli (2010)。

## 验证

当前 AL 样本为 2001–2025 年、412 条风暴、96 条 6 小时记录、9 个要素函数，`M+ = 882`，协方差秩为 411。206 次 bootstrap（种子 7654321）得到 ladle 估计 `d = 14`。论文的 AL 样本为 1980–2019 年、513 条风暴，报告 `d = 22`；差异来自时段和样本量，而非不同方法。WP 样本为 2001–2025 年、609 条风暴、8 个要素函数、秩 402，304 次 bootstrap 得到 `d = 21`；论文的 1980–2018 年 WP 样本（1035 条风暴）报告 `d = 22`。

包含 RMW 的 AL 模拟使用 10 个要素函数（`M+ = 980`，秩 411），默认对数尺度流程（`rmw_transform = "log"`）、逐风暴 `rmw_fill = "last"`、自动 `pressure_fill`（1024 hPa）、`m = 5` 组插补、`rmw_min = 5`、默认不设上限（`rmw_max = NULL`）和 206 次 bootstrap，得到 `d = 15`，模拟 RMW 分布与观测接近：

| RMW 统计量 | 观测 | 模拟 |
|---|---:|---:|
| 中位数 | 40 | 38 |
| 90% 分位数 | 90 | 79 |
| 99% 分位数 | 150 | 146 |
| 最大值 | 400 | 759 |
| 恰等于 5 nmile 的记录占比 | 0.9% | 0.41% |

不设上限时，523,113 条模拟记录中有 29 条超过观测最大值 400 nmile（最大 759 nmile）；使用 `rmw_max = "auto"`（或 `--rmw_max=400`）会把这些记录截断到 400 nmile。模拟 log(RMW) 的偏度为 -0.27，与观测一致；模拟 `mws` 与 `rmw` 的相关系数为 -0.40（log 尺度 -0.53），观测为 -0.42（-0.57）。原始尺度选项（`rmw_transform = "identity"`）分位数相近，但有 8.6% 的记录堆积在 5 nmile 下限。此前用固定 `rmw_fill = 1000` 做过敏感性试验，RMW 尾部明显更重（最大值 1447 nmile，13.7% 的记录超过 400 nmile），该设置不是默认值。

包含 RMW 的 WP 模拟使用 9 个要素函数（不含气压，`M+ = 738`，秩 445，304 次 bootstrap，默认对数尺度），得到 `d = 14`。模拟 RMW 的中位数为 29（观测 30），90% 分位数 54（观测 50），99% 分位数 86（观测 100），最大值 263（观测 230）nmile（默认不设上限；`rmw_max = "auto"` 会截断到 230 nmile），只有 0.23% 落在 5 nmile 下限。相关系数为 -0.56（log 尺度 -0.65），观测为 -0.57（-0.69）。

运行单元测试：

```r
Rscript tests/test-helpers.R
```

## 局限性

* 使用随机森林多重插补并取完成数据集的平均，是处理缺测的实用选择；平均后得到单一完成数据集供 MFPCA 使用，但插补不确定性没有继续传播到主成分和阶数选择步骤。
* 可选的 RMW 变量对消亡后填充敏感。默认的逐风暴 `"last"` 填充在当前 AL 样本上能较好重现观测 RMW 分布，但固定值（如 1000 nmile）可能产生明显更重的尾部；固定值 RMW 运行应视为敏感性试验。
* ladle 中 `p = "rank"` 与 `p = "basis"` 是有限样本下的敏感性选择。`p = "basis"` 在当前样本上可能使最小值落在搜索上边界；默认遵循非零特征值的约定。
* 3 小时选项使用的是插值源数据，计算量明显大于 6 小时默认值。
* 对于没有气压的流域或时段，程序选择不纳入气压，而不是用风压关系重构气压。若需要气压，应在模拟后应用适当的 WPR。
* 一次只能拟合一个海域，AL、WP 等需要分别运行。
* IBTrACS 文件会随时间更新；记录结果时应注明文件版本和下载日期。

## 参考文献

* Happ, C., & Greven, S. (2018). Multivariate functional principal component analysis for data observed on different (dimensional) domains. *Journal of the American Statistical Association*, 113(522), 649–659. https://doi.org/10.1080/01621459.2016.1273115
* Knapp, K. R., et al. (2010). The International Best Track Archive for Climate Stewardship (IBTrACS). *Bulletin of the American Meteorological Society*, 91(3), 363–376.
* Luo, W., & Li, B. (2016). Combining eigenvalues and variation of eigenvectors for order determination. *Biometrika*, 103(4), 875–887. https://doi.org/10.1093/biomet/asw051
* Sellers, K. F., & Shmueli, G. (2010). A flexible regression model for count data. *Annals of Applied Statistics*, 4(2), 943–961. https://doi.org/10.1214/09-AOAS306
* Yang, C., Xu, J., & Yin, J. (2021). Stochastic simulation of tropical cyclones for risk assessment at one go: A multivariate functional PCA approach. *Earth and Space Science*, 8, e2021EA001748. https://doi.org/10.1029/2021EA001748
* IBTrACS version 4r01 Technical Details (NOAA/NCEI, updated April 2025).

## 许可

项目代码采用 MIT License（见 [LICENSE](LICENSE)）。版权人为杨赤。单独安装的 R 包仍遵循各自的许可（见上方依赖许可表），MIT 许可不改变这些条款。IBTrACS 数据、参考文献 PDF 和模拟输出有各自的使用条款，未经确认不应直接提交到代码仓库。
