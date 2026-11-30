# 本地复现

在 1217 仓库根目录检出 `experiment/real512-topology-migration-20h-r15`。默认从相邻的 `1130-report-materials` 工作树加载已验收代码。可用 `REAL512_1130` 指定本地 1130 路径。从 1130 的 `8c753955674958172792ae50ba9fdd66ea056739` 检出作为依赖。使用 Python 3.10，依赖版本见 [requirements.txt](02_algorithm/requirements.txt)。公开远程只用于读取已有软件依赖。

## 对归档几何重新验收

可先运行小型正反例，再对每个实际导出运行独立几何验收。验证会在阶段目录更新统计和证据，完整的计算域和最小值记录在各验收 JSON。要逐字保留原报告和 SHA-256 清单，可在另一份本地工作树复算。

~~~powershell
$exp512 = 'experiments/REAL512_TOPOLOGY_MIGRATION_20H_R15'
$alg512 = "$exp512/02_algorithm"
python "$alg512/test_acceptance.py" -v
python "$alg512/validate.py" E1
python "$alg512/validate.py" E2
python "$alg512/validate.py" E3
python "$alg512/validate.py" E4 --arm E4-A
python "$alg512/validate.py" E4 --arm E4-B
python "$alg512/validate.py" E4
~~~

接受条件读取 `512` 路完整连接输入和当前阶段的覆盖状态。E1 确认布通的线路按成功集合进行验收。本次最终 E1 已覆盖全部 512 路。E0 使用原始 CAD 导入验收。

## 从冻结拓扑重新搜索

~~~powershell
python "$alg512/migrate.py"
python "$alg512/baseline.py"
python "$alg512/router.py" E1
python "$alg512/router.py" E2
python "$alg512/repair.py"
python "$alg512/two_layer.py"
python "$alg512/polish_e1.py" --seconds 105 --epoch 1 --rounds 4
python "$alg512/polish_e1.py" --seconds 100 --epoch 2 --rounds 5
python "$alg512/polish_e1.py" --seconds 90 --epoch 3 --rounds 6
python "$alg512/local3d.py" --seconds 180
python "$alg512/extend3d.py" --seconds 120
python "$alg512/extend3d.py" --seconds 105
python "$alg512/multiarc.py" --evaluations 2400
~~~

E1 四个种子分别评估两个端口带，随后执行三轮逐段修复。E2 记录 51201–51205 五个种子的原始分配和几何约束重分配。E3 的第一轮和追加热点搜索按墙钟截止，因此不同机器上的搜索终点可不同。用仓库内冻结解可以精确复算交叉与几何验收。E3 可用 `--resume` 从其最佳检查点续跑，扩展阶段直接继承现有最佳和轨迹。E4 每臂都从相同 E3 字节版本开始，并记录共同种子、精确几何评价次数和中途最佳快照。正式对照使用两臂共同的 2400 次评价预算。若以后追加预算，可在同一 E3 起点上用 multiarc.py --resume --evaluations 400 从各臂最新最佳快照续跑。续跑采用新的退火轮次和相同的增量评价预算。

搜索结束后运行本说明上面的全部验收命令，再生成图与报告。

~~~powershell
python "$alg512/diagnostics.py"
python "$alg512/figures.py"
python "$alg512/report.py"
python "$alg512/manifest.py"
~~~

归档的最佳合法主结果 SHA-256 可以从 [证据清单](04_best_valid/best_solution_manifest.json) 对照。文件级清单为 [MANIFEST.json](MANIFEST.json)。
