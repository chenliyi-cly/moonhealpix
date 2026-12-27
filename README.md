# MoonHEALPix

MoonHEALPix 是用 MoonBit 实现的 HEALPix 球面像素库。**0.4.7** 版本提供 RING / NESTED 索引、标准八邻域、双线性插值、层级单元与区间集合、球面区域查询、保守像素覆盖、IVOA MOC 2.0 时空覆盖、稀疏目录树和可缺失标量地图，适用于天球目录检索、观测分箱及球面模拟数据处理。

- 模块：`chenliyi-cly/moonhealpix`；许可证：BSD-3-Clause。
- 已验证工具链：`moonc 1.0.0-rc3+59b6157b9`、`moon 0.1.20261218`、`moonrun 0.1.20261218`，精确版本记录在 [`tools/moonbit-toolchain.json`](tools/moonbit-toolchain.json)；模块默认目标为 `wasm-gc`。
- 接口以 [公开声明](pkg.generated.mbti) 为准；另见 [架构](docs/architecture.md)、[安全边界](SECURITY.md)、[第三方来源](THIRD_PARTY.md) 和 [更新日志](CHANGELOG.md)。

开发中使用 AI 辅助算法实现、测试与文档编写，详见 [AI 使用说明](AI_USAGE.md)。索引和插值参考 astropy-healpix 及 Astrometry.net，原始通知见 [Astropy](LICENSES/astropy-healpix-BSD-3-Clause.txt) 和 [Astrometry.net](LICENSES/astrometry-BSD-3-Clause.txt)。

## 安装、运行与导入

在使用方的 MoonBit 模块目录中添加固定版本依赖：

```sh
moon add chenliyi-cly/moonhealpix@0.4.7
```

开发和验证本项目时，从源码根目录运行以下命令。示例参数是包目录，不是单个源文件。

```sh
moonc -v
moon version
moon check
moon build --target js --deny-warn
moon test --target js
moon test --target wasm
moon test --target wasm-gc
moon run examples/catalog --target js
moon run examples/observations --target js
moon run examples/simulation --target js
moon run examples/spatial --target js
moon run examples/moc2 --target js
```

在使用方包的 `moon.pkg` 中导入模块；可执行包同时声明 `pkgtype(kind: "executable")`：

```moonbit
import {
  "chenliyi-cly/moonhealpix" @hp,
}

pkgtype(kind: "executable")
```

可执行入口采用 `fn main { ... }`。多数构造与查询会抛出 `HealpixError`，完整示例如下：

```moonbit
fn main {
  try {
    let grid = @hp.Grid::new(8)
    let point = @hp.LonLat::degrees(120.0, 30.0)
    let pixel = grid.index(point, @hp.Nested)
    let ring = grid.convert(pixel, @hp.Nested, @hp.Ring)
    assert_eq(grid.convert(ring, @hp.Ring, @hp.Nested), pixel)
    let adjacent = grid.neighbours(pixel, @hp.Nested)
    assert_eq(adjacent.length(), 8)
    let field = @hp.ScalarMap::filled(grid, @hp.Nested, Some(2.0), 1000)
    let value = field.interpolate_bilinear(point).unwrap()
    assert_true((value - 2.0).abs() < 1.0e-12)
    println("像素编号：\{pixel}，插值：\{value}")
  } catch {
    error => abort("示例失败：\{error}")
  }
}
```

## 数据约定

| 项目 | 约定 |
| --- | --- |
| 分辨率 | `Grid::new(nside)` 接受 `1..8192` 内的二次幂；`Grid::from_level` 接受 `0..13`，`nside = 2^level`。 |
| 编号 | 零基 `Int32`，范围 `[0, 12*nside*nside)`；RING 与 NESTED 必须显式转换。`Cell` 和目录桶使用 NESTED。 |
| 角度 | `LonLat::new` 使用弧度，`LonLat::degrees` 使用度；经度环绕到 `[0, 2π)`，非法纬度与非有限值报错。查询半径和命中距离均为弧度。 |
| 面积与尺度 | 面积单位是球面度；`resolution()` 是像素面积平方根，不能当作像素包围半径。 |
| 区间 | `PixelRange` 为半开区间 `[start, end)`；`PixelSet` 保存网格和顺序，规范化为有序、不重叠且不相接的区间。 |
| 缺失值 | `None` 表示缺失，`Some(0.0)` 是有效零；有效值必须有限，不能用 NaN 充当缺失值。 |
| 参考系 | 普通经纬度不带参考系转换能力。MOC 约定为 ICRS，调用者必须先统一坐标系与历元。 |

## 标准八邻域与双线性插值

`Grid::neighbours(pixel, ordering)` 返回固定八个槽位，顺序为 **西南、西、西北、北、东北、东、东南、南（SW、W、NW、N、NE、E、SE、S）**。不存在的邻居使用 **`-1`**，不能直接拿这个哨兵读取地图。输入与输出编号均遵循指定的 RING 或 NESTED 顺序。

`Grid::bilinear_interpolation_weights(point, ordering)` 返回四个像素编号及四个权重。前两个槽位位于锚定纬圈，后两个位于相邻纬圈，槽位不是上述方位顺序。极区向最北或最南四个像素的平均值过渡；极点处四个权重均为 `1/4`。计算权重无需构造稠密地图，可用于 `nside=8192`。

`ScalarMap::interpolate_bilinear(point)` 应用这组权重；**四个槽位中任何一个是 `None`，即使其权重恰为零，也返回 `None`**，不会只用剩余邻居补值。四点齐全时，精确累加二进制权重及其与像素值的乘积，再按实际权重和求均值。浮点边界附近，不同实现可能选择不同的零权重角点，因此缺失值结果也可能受角点选择影响。`sample(point)` 仍是读取所在像素，不进行插值。

## 工作流一：目录锥形检索与计数地图

坐标直接经 `p.vector().lonlat()` 往返时保留原始角度，避免零半径和闭圆边界因二次换算漏选。仅凭三个分量新建的向量不含角度来源，特别是精确极点无法从分量还原原经度。`longitude()` 和 `longitude_degrees()` 返回归一化后的数值，不是无损存储格式。例如 `-22.500000000000004°` 转为正经度时会舍入到 `337.5°`，重新输入可能落在另一像素。`LonLat` 判等还区分输入保留的精度，不能只比较显示值，尤其是位于同一显示经度两侧的负弧度输入与度制网格线。如需复现分箱，请保留原坐标对象，或记录输入值及其单位。

零半径查询不使用角度容差。度和弧度混用时，经度按归一化后的弧度投影比较；若加一圈会丢失原始精度，则保留负分支。直接换算负经度和先归一化再换算可能产生不同的浮点相位，这时不会同时命中。相邻度数舍入到同一弧度时，优先识别可精确还原的纳度或像素中心，再核对反算值。若整圈平移或单位换算把网格经线的邻点舍入到经线上，仍区分两者。像素中心纬度使用网格发布的度数与弧度配对。网格外不能还原成整数纳度、但与弧度值一一对应的纬度，角距计算使用该弧度值；离极点仅几个浮点间隔时，换算误差相对极距可能很大。闭圆和多边形查询复用这一对应关系，不靠扩大半径补偿舍入。`pixel_position` 的两个偏移若恰好落在同一层后代像素的中心（最高 `nside=8192`），直接采用该中心坐标，以便插值时选到相同的掩膜邻居。

完整程序：[目录示例](examples/catalog/main.mbt)。在 `nside=8` 的网格上索引三个源，其中两个位于经度 `359.8°`、`0.2°` 附近。以 `(0°, 0°)` 为中心查询半径 `1°` 的闭圆，返回跨接缝的两个源；计数图总和为三。

`Catalog::new(grid, sources, max_sources)` 复制输入并保留原始下标作为源标识。目录按 NESTED 占用桶组织，在真实源包围圆上构建树，查询剪枝后逐源验证角距离；命中结果按距离升序、原始下标作为同距离次序。

`query_cone(center, radius, max_hits, max_work)` 保留原有签名。**0.2.0 的 `max_work` 改为访问的树节点数加逐项检查的源数**，旧版本的预算值应重新评估。`search_cone` 返回 `CatalogSearch`，可通过 `hits()`、`visited_nodes()`、`tested_sources()` 同时取得结果和计数；桶包围圆检查、分配和排序不单独计入该预算。树不保证所有输入下都有对数复杂度。

## 工作流二：观测分箱、加权统计与区域掩膜

完整程序：[观测示例](examples/observations/main.mbt)。将同一方向的观测 `10、14` 按权重 `1、3` 合并，像素加权均值为 `13`；加上值 `20`、权重 `2` 的另一观测，加权和为 `92`，使用 `Sum` 降采样仍保持这个总和。

`bin_values` 返回计数、权重、加权和、均值和总体方差五张图。空桶的计数与权重为有效零；没有有效观测时，和、均值及方差为缺失。缺失观测和零权重不参与统计，非法输入或计算溢出会报错。

`LonLatBox::degrees(west, width, south, north)` 第二个参数是经度宽度。经度西端包含、东端不包含，纬度两端包含。绝对值小于 2²² 度且可精确往返到整数纳度的经度，在构造坐标时先按纳度归一化，保证目录剪枝、角距和多边形使用同一方向；弧度点与度制端点混用时，若能精确恢复同一纳度坐标，使用该坐标比较（两个正负弧度分支均精确落在同一网格经线时，共用可恢复的纳度坐标）；否则在保持相邻输入顺序的前提下按弧度输入的正负分支投影，避免 `-30°` 和 `330°` 在分区交界漏选。东端先在输入单位中计算 `west + width`，再归一化，便于相邻分区共享同一端点。若加法使宽度失真超过一圈的浮点舍入容差，则在归一化的西端上使用等价的短弧计算东端；若西端和宽度都能精确往返到整数纳度，此时用整数纳度计算东端。若端点舍入重合，极窄的非空分区仅包含西端经度，接近整圈的分区按整圈处理。度制分区保留输入单位下的经度端点；度制和弧度制比较都保留零度以西的微小负经度，不把它舍入为零。纬度边界可以直接使用像素中心的 `latitude_degrees()`。候选筛选按宽度扫描，最终以逐点判断确定归属。处理超大经度时，建议调用前先归一化以减少精度损失。`query_box` 返回 RING 中心集合，示例先转 NESTED 再掩膜。不要将像素均值的普通平均误认为源级加权均值；汇总观测应保留权重和加权和。

## 工作流三：球面模拟场、重采样与层级压缩

完整程序：[模拟示例](examples/simulation/main.mbt)。构造 `2 + sin(latitude)` 的 `nside=4` 标量场，以 `Mean` 降采样到 `nside=2`，再升采样并转 RING，检查全图平均值在容差内保持为二。

`Mean` 降采样取有效子像素平均，升采样复制父值；`Sum` 降采样累加有效子像素，升采样把父量均分到子像素。均分后的值仍按 `Double` 舍入，极小值可能下溢为零，降采样不能恢复这部分总量。二者均保留地图编号顺序，不会补回缺失观测。`Mean` 对有效子像素等权，不会按原始观测个数或权重重新加权。分阶段统计会读取已舍入的子像素值；若大数相消后仍需保留微小残差，直接按目标分辨率汇总原始观测。

示例还用 `query_disc` 选取圆内像素中心，转 NESTED 后用 `compact_cells` 压缩层级单元；`Cell::boundary(8, 32)` 返回曲边上的 32 个采样点，不重复首点。曲边采样适合显示，不是解析相交判定。0.2.0 可再通过 `Moc::from_pixel_set` 将 NESTED 集合显式转换为空间 MOC。

## 工作流四：球面多边形、保守覆盖与空间 MOC

完整程序：[空间示例](examples/spatial/main.mbt)。它组合八邻域、常量场插值、跨经度接缝的多边形覆盖、MOC 序列化、高分辨率中心查询及目录树检索。

**多边形仅支持位于某个开半球内、以短大圆弧为边的凸球面多边形**。近对跖边在混合角度单位下保留换算余量。若经纬度都能从弧度精确反算为不超过 44 位有效二进制数字的度数，则按这对度数计算边的倾斜。顶点间距小于 10⁻¹² 弧度或距对跖小于 10⁻¹² 弧度的输入按退化处理。`SphericalPolygon::new(vertices, max_vertices)` 接受顺时针或逆时针的单圈边界，拒绝多圈绕行、自交、退化、重复或对跖边及不符合凸性或半球约束的输入。不支持任意凹多边形、孔洞或长大圆弧边。

| 调用 | 输出顺序 | 几何含义 |
| --- | --- | --- |
| `query_disc`、`query_box` | RING | 区域内的像素中心集合，沿纬圈查询。 |
| `query_polygon` | NESTED | 多边形内的像素中心集合。 |
| `search_disc`、`search_polygon` | NESTED | 层级剪枝后的中心集合，另有 `visited()` 访问计数。 |
| `cover_disc`、`cover_polygon` | NESTED | 与区域可能相交的曲边像素覆盖候选，通过 `RegionCover` 返回。 |

**`cover_*` 是保守的像素实际覆盖范围候选，可含误报；不是解析精确相交。** `pixels()` 包含全部候选，`interior()` 保证所列像素的整个覆盖范围在区域内；`boundary()` 是两者之差，表示尚未判定的候选，不能解释为已证明相交的边界像素。

覆盖参数依次为区域、`refine_levels`、`max_pixels`、`max_work`。加深细分可排除部分误报，仍不会成为解析精确相交算法。额外细分层数范围为 `0..13-grid.level()`，`refinement_level()` 返回绝对停止层级；输出始终位于调用网格。工作预算与 `visited()` 包含层级访问及细分工作。`cover_cells` 则是离散层级单元的并集展开，与上述连续区域覆盖不同。

以下代码可放入前述 `try` 块，调用方式与空间示例一致：

```moonbit
let grid = @hp.Grid::new(16)
let polygon = @hp.SphericalPolygon::new([
  @hp.LonLat::degrees(350.0, -10.0),
  @hp.LonLat::degrees(15.0, -10.0),
  @hp.LonLat::degrees(15.0, 12.0),
  @hp.LonLat::degrees(350.0, 12.0),
], 16)
let cover = grid.cover_polygon(polygon, 3, grid.npix(), 200000)
let limits = @hp.MocLimits::default()
let moc = @hp.Moc::from_pixel_set(cover.pixels(), grid.level(), limits)
let text = moc.to_ascii(limits)
assert_true(@hp.Moc::from_ascii(text, limits).equals(moc))
```

MOC 保存的是输入的离散像素覆盖。将保守候选转换成 MOC，不会消除候选的误报。

该示例在 `js` 目标下的操作计数如下。这些是固定输入下的算法计数，**不是耗时、吞吐量或跨库性能基准**。

| 示例输入 | 结果及计数 |
| --- | --- |
| `nside=16`，上述多边形，额外细分三层 | 候选 65，全内 13，未决 52，访问 902 次。 |
| `nside=8192`，编号 `268435456` 的像素中心，零半径查询 | 命中该中心，访问 352 次；网格共有 805306368 个像素，无需创建全图数组。 |
| `nside=64` 目录，12000 个确定性分布源，以第 6000 个源为中心、半径 `0.02` 弧度 | 命中 1，访问树节点 249，逐项检查源 1；工作计数为 250，结果与逐源暴力检查一致。 |

## 工作流五：按观测时间筛选天空覆盖

望远镜在两个时刻拍到了不同的区域。如果分别合并时间和天区，就会把第二次才出现的像素误算到第一次观测里。[可运行示例](examples/moc2/main.mbt) 用 `Moc2` 保留每次观测的足迹，求交后写入 FITS 再读回。把下方入口放入上文的使用方包即可复现。

```moonbit
fn main {
  try {
    let limits = @hp.MocLimits::default()
    let visits = @hp.Moc2::from_ascii("t61/1 s29/0-2 t61/3 s28/0", limits)
    let mask = @hp.Moc2::from_ascii("t61/1-3 s29/2-3", limits)
    let hits = visits.intersection(mask, limits)
    assert_true(hits.contains(Some(2L), Some(1L)))
    assert_false(hits.contains(Some(3L), Some(1L)))
    assert_true(hits.contains(Some(3L), Some(3L)))
    let file = hits.to_fits(limits)
    let saved = @hp.Moc2::from_fits(file, limits)
    assert_true(saved.equals(hits))
    println(saved.to_ascii(limits))
  } catch {
    error => abort("MOC 2.0: \{error}")
  }
}
```

结果是 `t61/1 s29/2 t61/3 s29/2-3`。像素 3 只在时刻 3 命中。非空覆盖如需标明更高阶数，在相应轴内补充阶数，例如 `t60/1 61/ s28/0 29/`。空时空覆盖用 `t61/ s29/` 这样的空对保留阶数。

### IVOA MOC 2.0 覆盖交换

项目以完整支持 [IVOA MOC 2.0](https://www.ivoa.net/documents/MOC/20220727/REC-moc-2.0-20220727.pdf) 为交付目标，按第 4–7 节实现三种覆盖、规范编码和集合运算。下表列出当前接口的交换范围。

| 模型 | 坐标与索引 | 交换格式 |
|---|---|---|
| SMOC | ICRS、HEALPix NESTED，空间 0–29 阶 | ASCII、FITS NUNIQ 或 RANGE、附录 F JSON |
| TMOC | 太阳系质心、TCB，自 JD 0 起的微秒，时间 0–61 阶 | ASCII、FITS RANGE、附录 F JSON |
| STMOC | 每段时间绑定自己的空间覆盖 | 交替的 `t` / `s`、FITS 标记 RANGE、附录 F 配对 JSON |

- `from_ascii` 和 `from_json` 默认把无标签的单轴输入读作空间。无标签时间输入传 `temporal=true`。`to_ascii` 的区间包含两端。JSON 是信息性编码，编号可能超过 2⁵³，请直接传入原始文本，避免先用浮点数解析。
- STMOC 按 IVOA MOC 2.0 第 5 节要求时间区间在各组之间也保持递增。即使各区间不重叠，也不能先写时刻 0 和 2 的共同天区，再写时刻 1 的其他天区。请按 0、1、2 拆组，保留每个时刻对应的天区。
- `contains(pixel29, micros)` 使用绝对最细阶的整数，缺失的维度传 `None`。`space_order()` 和 `time_order()` 返回声明阶数。`Moc2::equals` 同时比较阶数与覆盖。
- 观测覆盖的并、交、差按各轴较粗分辨率计算。三份以上求交用 `intersection_all`，先统一到全体的最粗阶。几何表面运算传 `surface=true` 保留细节。补集相对该模型的完整域计算。
- 读入器按覆盖语义处理数据，不是标准合规检查器。例如，读入 `1/0 1 2 3` 后会合并为父单元；NUNIQ 输入也可读取恰好装入有符号 32 位 `J` 列的高阶编号。输出时合并完整兄弟单元，空间声明阶数达到 14 时，NUNIQ 使用 64 位 `K` 列。
- `to_fits` 默认输出 RANGE，空间可传 `nuniq=true`。`from_fits` 接收空主 HDU 和一个单列二进制表组成的专用文件，上限 4 MiB。纯空间覆盖不允许把唯一的像素索引列声明为时间轴；单独记录观测时间不视为列声明。支持 `TDIM1` 描述的单元素形状，但不解释数组列的主 WCS（如 `1CTYP1`、`1CDLT1`）；即使看似恒等也拒绝读入。备用 WCS 不替代主坐标。显式时间轴按实际生效的变换判断：CD 矩阵已包含缩放时，忽略旧式增量和旋转值；否则 PC 与列增量的乘积必须恰为 1。参考像素与参考值可以同时非零，但必须精确相等。必填 FITS 卡按固定列读取，`SIMPLE` 和可选的 `EXTEND` 只能出现在主头。空间轴若在表头另行声明参考系（`RADESYS`、`RADECSYS`、`RADE1`），须与 ICRS 一致。仅给出 `EQUINOX`、`EQUI1` 或旧式 `EPOCH` 而未明确指定 ICRS 时，缺省参考系为 FK4 或 FK5，因此拒绝读取。时间轴的有效参考位置须为太阳系质心。按 FITS 4.0 §9.2.3 表 31，只比较区分大小写的前三个字符 `BAR`（如 `BARYCENTER`、`BARYCENT` 和 `BARYCENTRE`），列级 `TRPOS1` 优先于 `TREFPOS`。时间起点固定为 JD 0。按 FITS 4.0 §9.2.2，完整的整数和小数拆分对优先于单值，仅含一部分时优先用单值；`MJDREF` 优先于 `JDREF`，两者均优先于 `DATEREF`。生效的起点须为 `MJDREF=-2400000.5` 或等价的 `JDREF=0`，不能单用 `DATEREF`。时间列如声明单位，须为 `us`；不接受非零时间偏移、不同的时间尺度或非恒等列变换。冲突时拒绝读入，不做坐标转换。`TFORM1` 的整数类型码后可以带 FITS 4.0 §7.3.1 允许的附加字符，列宽和单元素约束不变。普通 MOC 整数区间不要求另写 FITS 时间轴。如果用 `TCTYP1`、`TCTY1` 或 `TTYPE1='TIME'` 另行声明时间轴，须同时明确给出 JD 0 起点、太阳系质心参考位置及微秒单位，防止 FITS 默认的 MJD 0、观测站位置或秒改变解释。列单位优先；若未指定列单位，则核对扩展表中的 `TIMEUNIT`。时间列的主坐标变换不能改变微秒计数，`TCTYP1` 中指向 `TIMESYS` 的 `TIME` 标记不区分大小写。列值须为未缩放的整数；可显式写出等于 1 的 `TSCAL1` 和等于 0 的 `TZERO1`，包括 `1.0`、`0.0` 和等价的 `E` / `D` 指数写法。不支持非恒等变换或 `TNULL1`。`MocLimits` 的区间工作量、物化单元数、文本 UTF-16 长度默认上限为 100000、100000、4194304。输出也检查相应读入预算；一个输入区间经分阶压缩后可能需要多项编码，超限抛出 `ResourceLimit`。
- `Grid`、稠密地图及兼容接口 `Moc` 沿用 0–13 阶。通过 `Moc::to_moc2()` 可无损提升。高阶和时间数据直接用 `Moc2`，无需分配全天数组。`PixelSet::reorder` 的展开预算不能为负；同序不展开像素，可以传 0。旧接口 `Moc::pixel_set()` 返回 13 阶 NESTED 覆盖，用于较低阶地图前可先调用 `.at_level(grid.level())`。

### 交给 mocpy 读取单轴时间覆盖

跨系统交换优先使用 FITS。`mocpy 0.21.0` 的 `TimeMOC.from_string` 接收无标签的单轴内容：直接传 `t61/100` 会报错，直接传带 `t` 外层的 JSON 甚至会读成空集。下面只对已确定是 **TMOC** 的输出去标签，并核对阶数和成员。**不要对 STMOC 去标签**，否则会破坏时间与天区的对应关系。

```python
import json
from mocpy import TimeMOC

ascii_text = "t61/100"
json_text = '{"t":{"61":[100]}}'
a = TimeMOC.from_string(ascii_text[1:])
b = TimeMOC.from_string(json.dumps(json.loads(json_text)["t"]), format="json")
assert a == b and a.to_string() == "61/100"
```

### 从 0.3.1 的直接字段读取方式迁移

当前源码不再暴露可写的内部数组。读取目录用 `source(i)` 或 `pixel_sources`，地图用 `get(i)` / `values()`，查询结果、区间和多边形分别用 `hits()`、`ranges()`、`vertices()`。修改返回的数组不会改动原对象；更新坐标后请重新调用 `Catalog::new` 构建索引。依赖 `.sources`、`.data` 等内部字段的代码需要改用上述接口。

## 验证、资源与支持边界

0.4.7 在 JS、Wasm、Wasm-GC 各通过 1021 项测试和五个示例。独立验证涵盖 astropy-healpix 的编号、邻域及插值，spherical-geometry 的多边形判定，以及 mocpy 和 Astropy 的 15 组双向覆盖交换。复现方式见[测试说明](docs/testing.md)，来源与许可见[第三方说明](THIRD_PARTY.md)。

[持续集成工作流](https://github.com/chenliyi-cly/moonhealpix/blob/main/.github/workflows/verify.yml) 从 `tools/moonbit-toolchain.json` 读取版本，并通过官方安装脚本显式安装对应的编译器归档，随后严格核对 `moonc 1.0.0-rc3+59b6157b9`、`moon 0.1.20261218`、`moonrun 0.1.20261218`；不使用浮动的 `latest` 通道。工作流配置 `wasm-gc`、`wasm`、`js`、`native` 四个目标，执行接口与格式检查、严格检查、构建、测试及五个示例。MoonCakes 的 `build_status` 不公开服务端构建器版本，不能据此证明其实际工具链与本锁文件一致。

本库使用浮点几何，不提供精确实数求交、坐标参考系转换、通用 FITS 图像编辑、球谐变换或完整 healpy 接口。

## 统计数值语义（0.2.3 修复）

`Catalog::bin_values` 的方差是按非负权重定义的**总体方差**，不是样本无偏估计。
同一像素的有效 `(值, 权重)` 多重集合不变时，重排观测不改变计数、权重、加权和、均值或方差。
当前源码把输入的二进制有效位按指数对齐，在整数域累计权重、加权和及加权平方和，最后分别舍入到 `Double`。这样即使极小权重的离群值与主体相距很远，或正负项几乎抵消，也能保留输入中已有的细节。`ScalarMap::summary` 使用相同内核。
例如 `[1e16, 1e16+2, 1e16+4]` 的等权总体方差为 `8/3`，不是 `4`。
降采样逐个处理父像素，在整数域对齐并累加有效子像素；`Mean` 按有效计数相除后才舍入。多种数量级相互抵消时仍保留残差，不受 RING/NESTED 存储顺序影响。

每桶对有效样本扫描两次，不再排序；汇总 N 个有效值使用 `O(N)` 临时样本空间。内部使用工具链自带的 `moonbitlang/core/bigint`，整数运算开销随输入的指数跨度增加。
输入和输出仍是 binary64。非有限输入、单项加权乘积或结果溢出，或最小正权重与最大权重之比下溢为零，报 `InvalidData`；
不会把该正权重悄悄忽略。可表示范围内的正常舍入仍存在，极小方差可能下溢为零。
缺失值及零权重语义未改变，零权重也不能绕过原始输入有限性检查。

独立参考测试使用 Python `Fraction.from_float` 对实际 binary64 输入作精确有理数运算，
包含 36 组确定性样本的全部排列、异权/极小权重、大偏移、正负抵消、常量和缺失值；见 [测试说明](docs/testing.md)。
