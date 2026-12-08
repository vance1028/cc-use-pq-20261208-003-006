# 储能设备热扩散试验复核

热工试验人员可以离线回放储能设备平面截面在充能、稳态负载和卸载冷却期间的温度分布。每个阶段结束后可查看热点、局部超温和各条热量路径，保存运行断点，也可以用同一份计划继续已完成部分。示例使用合成材料与工况，供台架软件验证。

## 构建与运行

需要 Linux 上的 Clang 14、CMake、Make 和 C++17 标准库。ASan 构建需要 Clang 14 AddressSanitizer 运行库。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/rack.plan --output run-output/ramp --stop-after ramp
build/thermal-replay fixtures/rack.plan --output run-output/full --resume run-output/ramp/checkpoint.txt
```

`--stop-after` 接受阶段名，并在该阶段结束后保存结果。恢复时要使用与断点对应的原计划文件。输出目录必须是新目录，父目录必须存在。多个进程写同一目录会争用同一个暂存位置，先持有者负责发布，后到者会报错。进程被强制终止后，若留下同名 `.pending` 目录，确认没有进程再写入后可清理该暂存目录或另选输出位置。同一套二进制、输入和执行环境下，逐阶段恢复与完整运行生成相同的结果。校验和用于发现截断和意外损坏。

## 网格迁移

初筛阶段用粗网格完成若干负载后，可以换用更细（或不同方向比例）的网格继续剩余阶段：

```sh
build/thermal-replay fixtures/rack.plan --output run-output/coarse --stop-after ramp
build/thermal-replay fixtures/rack-fine.plan --output run-output/fine \
  --migrate fixtures/rack.plan --resume run-output/coarse/checkpoint.txt
```

`--migrate` 给出断点所属的原计划，`--resume` 给出断点；两者必须同时提供。新计划与原计划必须描述同一试件：物理尺寸、时间步长、材料区与面段的实际物理覆盖、材料性质以及阶段日历完全一致；每个坐标方向的单元数可以不同，单元边界无需整齐重合。材料区与面段的物理覆盖按单元索引分数精确判定（如 18/24 与 36/48 等价），任何不满足条件的改变都会被拒绝，例如尺寸、材料性质、区域覆盖或日历的变化，以及无法对齐物理覆盖的网格。

迁移时，新单元按物理位置采样原场，随后对每个材料区做有界库存校正：各区的热库存保持到断点记录的残差以内，新场温度始终落在迁移前所在材料区的取值范围内，不产生虚假极值。迁移本身的误差（每区库存残差）与前后网格写入 `migration.csv`，并随断点保存（断点格式版本 2，旧版本 1 断点仍可读取）。

迁移前各阶段的统计保持原网格解释：`summary.csv` 与 `patches.csv` 的 `mesh` 列标明每行所属网格，热点与面段索引按该网格解读；新阶段用新网格定位。续算或再次停止、恢复时，迁移前的历史不会被放到新网格下重新校验，只核对与网格无关的日历、能量闭合与库存链衔接。

## 计划格式

计划为本地纯文本，记录按空白分词，`#` 起为注释。几何声明在第一个阶段之前。名称区分大小写，可用 ASCII 字母、数字、点、下划线与连字符，最多 48 字符。绝对温度用 K。下表中的起止坐标为左闭右开区间，索引从 0 开始。

| 记录 | 字段（按顺序） |
|---|---|
| `thermal-plan` | 版本号 1 |
| `mesh` | x、y 方向单元数，宽、高、厚度（m） |
| `step` | 每个阶段内的步长（整数 ms） |
| `zone` | 名称，x 起止、y 起止，两个方向的导热率（W/m/K），体积热容（J/m³/K），初始温度及超温阈值（K） |
| `patch` | 名称，面向 `west`、`east`、`south` 或 `north`，面段起止索引 |
| `phase` | 名称，持续时间（整数 ms） |
| `power` | 分区名，体积发热率（W/m³） |
| `edge` | 面段名，边界类型及参数 |
| `end` | 结束当前阶段 |

矩形材料区必须无重叠地覆盖全网格。边界面段须覆盖四边，东西边按 y 索引，南北边按 x 索引。角单元有两个不同的外露面。每个阶段必须给每个分区和面段各分配一次条件。边界支持 `insulated`、`temperature K`、`flux W/m²` 和 `convection K W/m²/K`，正热流进入试件。阶段结束处可能产生短步，下一阶段从这个时点启用新的输入。计划最多 262,144 个单元、7 天及十亿单元步，分区、面段与阶段各最多 256 个。输入校验或求解失败时命令退出并保留已有输出。

## 结果解释

- `summary.csv` 记录每阶段每材料区的相对 273.15 K 热库存、发热量、边界净入热、来自相邻区的净入热及平衡残差。全域统计时，分区交换项应相消。热点包含起始和每步步末样本，同温时取最早时点及行优先排列的第一个单元。`mesh` 列标明该行热点索引所属的网格。
- `first_over_ms` 是阶段内温度严格高于阈值的首个样本时刻，空值表示没有超温样本。`cell_s_over` 把每步步末超温单元数乘以该步时长后求和。
- `patches.csv` 按阶段和物理面段拆解热流，面段索引同样按 `mesh` 列的网格解读。材料区净边界热等于所属外露面上的累计能量，总边界热与面段汇总一致。
- `field.csv` 包含末时刻的单元中心位置和温度。`checkpoint.txt` 同时保存末场和已完成阶段的台账；发生过网格迁移的断点还记录每次迁移的原计划标识、前后网格与每区库存残差。
- `migration.csv` 仅在发生过网格迁移时写出，按迁移事件和材料区记录前后计划标识、前后网格、已完成的阶段数、迁移前库存及库存残差。

求解器采用守恒的面通量、相邻半单元串联热阻，以及后向欧拉推进。在同一个离散时步上核对计算出的库存增量与发热、散热和区域交换。粒度应由空间和时间收敛试验确定，避免用粗步长解读短热脉冲。

## 参考解与内存验收

CTest 包含解析衰减、稳态制造解、混合边界、非均匀界面、中断恢复和网格迁移。用 ASan 单独编译并运行同一套测试，然后在最大支持网格分别回放普通构建和 ASan 构建，并把停止后的运行迁移到同单元上限的另一种网格继续。普通构建通过进程的 Linux `VmHWM` 读取峰值常驻内存，上限定为这个夹具下的 96 MiB。

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan --output-on-failure -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/thermal-replay" -DSANITIZED="$PWD/build-asan/thermal-replay" \
  -DCASE="$PWD/fixtures/memory.plan" -DWIDE_CASE="$PWD/fixtures/memory-wide.plan" \
  -DOUTPUT_ROOT="$PWD/run-output/memory" \
  -P tools/acceptance.cmake
```
