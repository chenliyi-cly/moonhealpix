# 测试与复现

已验证工具链由 `tools/moonbit-toolchain.json` 唯一记录：`moonc 1.0.0-rc3+59b6157b9`、`moon 0.1.20261218`、`moonrun 0.1.20261218`。CI 从 `tools/moonbit-toolchain.json` 读取 `moonc` 编译器发布号（`1.0.0-rc3+59b6157b9`），通过官方安装脚本显式安装对应归档；`moon` 的日期版本号不是官方归档编号。安装后，再运行 `python3 tools/check_version.py` 精确核对三项版本；工作流不使用浮动的 `latest`。执行 `moon info`、`moon fmt --check`，再对 wasm-gc、wasm、js、native 分别执行 `moon check --target TARGET --deny-warn`、`moon build --target TARGET --deny-warn`、`moon test --target TARGET --deny-warn`，并运行五个 examples。native 链接需要 C 工具链；Windows 本地缺少时由 Linux CI 完成运行证明。MoonCakes 公开模块元数据目前只报告构建状态，不披露服务端构建器版本；该平台构建版本不能由此项目的 GitHub CI 锁文件控制或证明。

独立 oracle 是固定版本 `astropy-healpix==1.1.3`，完整 Python 依赖冻结在 `requirements-oracle.txt`。在独立虚拟环境安装依赖后运行：

```sh
python tools/generate_oracle.py --output tests-data/oracle.json
python tools/oracle_to_moonbit.py --check
```

固定种子 20261109。1,792 条角度样本和 700 条独立排序样本覆盖 nside 1、2、4、8、16、64、8192，生成 40 个测试批次、12,152 次断言：检查方向编号、两种像素中心和双向编号转换。中心容差为球面夹角严格小于 1e-10 弧度。JSON 另含 380 条 NUNIQ 参考条目；目前不把这些未接入 MoonBit 的条目计作差分断言。生成文件与资料均不计生产代码量。

| 功能 | 独立预期与实际测试 |
|---|---|
| 网格与整数范围 | 球面积恒等式、边界值、溢出边界 |
| 球面坐标 | 单位范数、反向与反极点，极大有限向量 |
| RING/NESTED | astropy 独立 oracle；小网格全像素双射 |
| 区间与覆盖 | 逐像素布尔真值表；压缩后逐像素相同 |
| NUNIQ | 等级、偏移公式及末端标识；父子范围等价 |
| 区域查询 | 对所有小网格像素中心直接计算，检查极点、接缝及半开经度 |
| 目录查询 | 对原始源逐个计算精确球面夹角，确保像素边缘源不漏检 |
| 地图与加权统计 | 手算小样本、缺失值、零权重、非有限数拒绝与总量守恒 |
| 三类工作流 | examples/catalog、observations、simulation 内包含结果断言 |

生产 API 没有运行时 Python 或外部数据依赖。CI 使用已提交资料，不在每次检查时从浮动上游抓取数值。重新生成参考资料是维护操作，更新应审查来源、依赖版本及资料差异。


## 统计顺序与消减误差回归（0.2.3）

```sh
python tools/generate_statistics_oracle.py --check
moon test --target js --filter '*statistics*' --deny-warn
moon test --target js --filter '*regression*' --deny-warn
```

`statistics_regression_wbtest.mbt` 经公开 `Catalog::bin_values`、`ScalarMap::summary`、`resample` 入口
复现高基数总体方差错误及正负抵消残差丢失；排序、缺失/零权重和异常后不变性也经这些入口检查。
`audit_regression_wbtest.mbt` 覆盖微权重离群值、消减残差、次正规数及中点取偶、跨数量级降采样、经度半开区间、窄三角形、两种编号的零半径查询和数组快照。可用 `moon test audit_regression_wbtest.mbt --target js --deny-warn` 单独复测。另见 README 中单轴时间数据交给 mocpy 的可执行 Python 示例。

`statistics_oracle_wbtest.mbt` 的 36 组参考由标准库 `Fraction.from_float` 计算精确权重、加权和、均值和总体方差，
不调用生产内核，也不以另一套浮点 Welford 作预期。每组枚举全部排列，数值与有理数舍入结果按明确容差比较；
同一组各排列的五张分箱结果图要求精确相等。地图汇总另对照独立等权参考，并检查 RING/NESTED 一致。
生成器的 `--check` 忽略格式器产生的空白和结尾逗号差异，不忽略数值或断言变化。
这些测试和生成文件不计入生产代码量；浮点容差不是精确实数或任意精度认证。

## MOC 2.0 交叉验证

运行 `moon test moc2_wbtest.mbt --target js`。逐阶检查最大合法值和第一个越界值，另有完整域压缩、空集、元数据、配对、90 个时空点的布尔真值表、跨阶运算、非法字段和预算测试。旧版兼容验证使用 `moonc 0.10.22+124d61d05`、`moon` 和 `moonrun 0.1.20261119`。

在独立环境安装 `mocpy==0.21.0` 和 `astropy==8.0.2`，执行 `python scripts/verify_moc2.py`。15 组双向测试使用 JS 后端，核对空间 NUNIQ/RANGE、时间和时空 RANGE。mocpy 的单轴时间读入器要求去掉 `t` 标签或取 JSON 中的 `t` 值。STMOC 由 FITS 读回时可能补充局部空阶标记，因此同时比较实际列的每个整数、全局阶数、双方文件由同一外部读取器重建的对象。ASCII、JSON 另逐项比较参考对象，非空时空 ASCII 还须符合成对非空轴的语法。

`moc_exchange_wbtest.mbt` 检查 25000 至 49999 次间隔观测的三格式往返、阶数保留、区间与单元预算边界及旧版空标记兼容性。

FITS 回归包括 `BITPIX` 的正号和前导零、`TFORM1` 的单元素重复计数、恒等缩放的小数及指数写法。`verify_moc2.py` 在每组外部样本上同时检查省略默认值、由 Astropy 显式写入 `TSCAL1=1.0` 与 `TZERO1=0.0` 两种形式。非恒等变换即使经浮点舍入后等于默认值，也必须拒绝。
