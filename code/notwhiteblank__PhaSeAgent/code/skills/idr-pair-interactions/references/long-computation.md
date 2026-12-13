# 长计算与断点

批量矩阵或置乱背景超过单次 shell 的执行时间时，先检查宿主是否提供受管理的后台作业。Polymath 可用 `bash` 的 `background:true` 启动前台计算命令，获得句柄后用 `bash_job` 的 `wait` 等待实际结束；不设置 `wait_ms` 时一直等到完成。需要查看进度时读取计算自己的检查点。

不要把 `nohup`、`setsid` 或 `&` 当作持久计算接口：命令结束后，隔离 shell 的 PID 命名空间也可能关闭。受管理作业保留同一个隔离边界，由宿主持有进程。等待超时只结束等待；显式停止会话会停止它及子会话持有的计算。宿主退出后作业不会自动重放，续算前先核对检查点。

等待的是计算作业本身，不另建 `sleep; tail` 作业。耗时未确定时，background 不设置执行 timeout；观察时限用 bash_job 的 wait_ms，不能把观察窗口当作杀死计算的时限。宿主的作业状态在每次模型请求前刷新，摘要中的“仍在运行”不能覆盖已经 failed/timed_out 的真实状态。

没有受管理接口时，按可验证的小批次前台执行并保存检查点。若仍不能容纳单个计算，说明执行能力缺口，不用循环睡眠代替状态判断。

## 现成批量数值入口

先由研究者确定连续区段、适用性、方向、窗口、重复数和随机种子。`scripts/finches_batch.py` 只执行这些已明确的数值单元，不负责提名、挑区段或解释伙伴关系。

输入 JSON 示例（序列为格式示意，实际任务替换为核实的完整区段）：

```json
{"version":1,"seed":123,"window":3,"n_null":2,"salt_M":0.150,"dielectric":80.0,
 "pairs":[{"id":"A-region1__B-region1","seq1":"GQSYGQSY","seq2":"RGRGRGRG",
 "start1":101,"start2":201,"region_source1":"本次区段来源","region_source2":"本次区段来源"}]}
```

以 Skill 实际安装目录下的脚本路径调用，使用已核验的 FINCHES Python：

```bash
python /actual/idr-pair-interactions/scripts/finches_batch.py --input pairs.json --output calculation --plan-only
python /actual/idr-pair-interactions/scripts/finches_batch.py --input pairs.json --output calculation
```

第二条通过 background:true 启动，等待其返回的准确作业句柄。`--plan-only` 只核对输入和单元数，不能标为计算完成。n_null 由本次科学比较决定，示例中的 2 不代表正式分析所需重复数。

每个 observed/null 单元独立锁定并原子保存，progress.jsonl 记录开始、完成、耗时、复用、占用和失败。observed 另存原始矩阵、区段内及原蛋白中心坐标；重跑会核查原矩阵哈希并跳过有效单元。status.json 仅在全部预期单元就绪时写 completed；缺失/失败/占用写 partial，进程退出码 3，不能当作整批成功。换输入、模型或参数时使用另一输出目录，避免混入不同方法结果。

命令行在数值完成后自动调用 `finches_results.py` 核对检查点并生成 `interpretation/<revision>/` 数值交接，打印路径；缺失或损坏仍返回失败状态。该交接的完成范围与现有结果的单独汇总方式见 [结果汇总与坐标核验](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/results-and-checks.md)。Python 调用 `run()` 仍只返回数值批量状态，需要另行调用汇总器；不能将数值完成当作整项研究验收。

输入片段的原始无序轨迹另行保存。数值入口关闭不参与矩阵计算的附带显示轨迹预测，不能据此声称所有输入残基均为无序。跨版本先核对接口，保留一次真实小对核验。

## 独立保存每个计算单元

需要并发、重试或断点续算时，可使用包内 `scripts/draw_checkpoints.py`。它使用 POSIX 文件锁，适用于本地支持文件锁与原子重命名的文件系统。每个单元独立提交 JSON，同单元加锁，未完成单元不会留下成功记录。汇总由 `collect` 单独写入；缺少任何预期单元时会报错，不能把部分结果标成整批完成。

文件被其他进程持锁时，`compute` 和 `collect` 默认立即抛出 `CheckpointBusy`。其 `as_dict()` 给出 `busy`、文件、持锁进程/主机/单元和“先做其他单元再重试”的动作。调度循环应捕获它，将该单元放回待办，继续独立工作；全部单元仍被占用时才等待或查询作业状态，不反复立即抢锁。占用不代表完成，也不能跳过后将整批标为成功。确实需要等同一单元时可显式传 `wait=True`。锁文件的进程信息只用于说明，是否占用以实际文件锁为准；进程退出后残留的锁文件不构成占用。

`identity` 必须包含两条实际序列、方向、模型及版本、影响结果的全部参数、统计量定义和随机种子。改变其中任一项应产生新的一组检查点。原蛋白映射另行保留。不要将旧的共享 JSON 直接当作这些检查点，尤其是来源或随机状态无法核对时。

下面示例接入已核对的 FINCHES 模型 `model`；`seq1`、`seq2`、`window`、`version`、`seed` 和输出目录由本次分析确定。`identity` 中的参数必须与构造模型及调用时实际使用的一致。

```python
from draw_checkpoints import Checkpoints, CheckpointBusy, shuffled_pair

identity = {
    "seq1": seq1, "seq2": seq2, "model": "Mpipi", "version": version,
    "salt_M": 0.150, "dielectric": 80.0, "window": window,
    "use_cython": True, "use_aliphatic_weighting": True,
    "use_charge_weighting": True, "null_shuffle": False,
    "disorder_1": None, "disorder_2": None,
    "metric": "mean of unmasked intermolecular_idr_matrix", "seed": seed,
}
store = Checkpoints(checkpoint_root, identity)

def score(a, b):
    values = model.intermolecular_idr_matrix(
        a, b, window_size=window, use_cython=True,
        use_aliphatic_weighting=True, use_charge_weighting=True,
        null_shuffle=False, disorder_1=None, disorder_2=None,
    )[0][0]
    return {"matrix_mean": float(values.mean())}

pending = []
units = ["observed", *[f"null:{i}" for i in range(n_draws)]]
for unit in units:
    a, b = (seq1, seq2) if unit == "observed" else shuffled_pair(
        seq1, seq2, identity=identity, seed=seed, draw=int(unit.split(":")[1]))
    try:
        store.compute(unit, lambda: score(a, b))
    except CheckpointBusy as busy:
        print(busy.as_dict(), flush=True)
        pending.append(unit)  # 交回调度循环，先继续其他单元，稍后续算。
if not pending:
    try:
        store.collect(units, summary_path)
    except CheckpointBusy as busy:
        print(busy.as_dict(), flush=True)
        pending.append("aggregate")
```

将包内 `scripts` 加入本次研究脚本的导入路径，或把该模块复制到本次脚本目录并记录来源。同一检查点根目录可以保存多对区段；每对使用完整且稳定的 identity。每个 draw 按自己的编号生成随机序列，跳过已存结果不会使随机流回到第一组。独立置乱仍可能偶然生成相同序列，这与断点后错误重复使用第一组随机数不同。

并发执行时，工作进程只调用分配给自己的 `compute`，全部工作结束后再统一 `collect`。重复数由科学比较与资源决定，本模块不预设样本量或截断范围。
