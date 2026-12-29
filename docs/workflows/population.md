# Population 手册

群体分析模块：群体结构（QC、LD 剪枝、PCA、建树、ADMIXTURE、LDdecay）+ 受选择扫描
（FST / Pi_ratio / XP-CLR 三方法取 ≥2，另含 ROD 与葛颂 2023 PSR/PSG）。规则直接写在
`Snakefile` 内，绘图与统计脚本随包位于 `scripts/`，不依赖项目侧的脚本目录。

## 输入

- 项目 YAML（模板：[examples/config.yaml](../omics_workflows/population/examples/config.yaml) 相对包根：`omics_workflows/population/examples/config.yaml`）
- 输入 VCF、参考 FAI、GFF3、FASTA（可选）、一个或多个分组表；**全部输入路径须显式提供，无默认值**
- 相对路径按项目 YAML 所在目录解析
- 分组表：第一列为样本 ID，含 Group 列（列名由 `structure.group_col` / `selection.group_col` 指定）
- 每组 `aa`/`bb` 决定方向（`Pi_ratio = pi_bb/pi_aa`、`ROD = 1 - pi_aa/pi_bb`）：分组表只有 2 个标签且省略时自动取含 `wild` 的为 `bb`，否则必须显式指定

## 配置

`omics_workflows.population.defaults.yaml` 提供 `software`、`run`、`structure`、`selection`、`cores`
的默认值（含环境路径、算法参数、每条 rule 的核数），用户 YAML 只写需要覆盖的键：

| 字段 | 说明 |
|---|---|
| `pop` | 输出前缀；省略取 `input_vcf` 文件名（去扩展名） |
| `input_vcf` / `fai` / `gff` / `fasta` | 输入文件（前三个必填，`fasta` 可选） |
| `groups` | 分组表列表（或 `name -> file` 映射）；条目可含 `file`、`name`（结果目录名，默认取文件名第一个 `.` 之前）、`aa`、`bb` |
| `structure_group` | 多组时指定用于群体结构分析（PCA/建树/ADMIXTURE/LDdecay/MAF 自动判定）的那一组，默认第一组 |
| `software.*` | `conda_env`、`micromamba`、`rscript`、`xpclr_python`、`xpclr_bin`、`phylip_bin` |
| `run.structure` / `run.selection` | 总开关（默认均 `true`） |
| `structure.*` | `maf: auto|数值`、`geno`、`dp_min/max`、`ld_r2`、`pca_npcs`、`tree.nboot`、`admixture.*`、`lddecay.*`、`tree_admix.*` 等 |
| `selection.*` | `window/step`、`tajima_window`、`pi_metric`、`merge_dist`、`include_groups`、`plot.*`、`xpclr.*`、`gs.*` |

说明：旧 `run_pipeline.py` 配置里的 `outdir` 与 `cluster` 两键会被忽略并打印提示——结果目录用
`--run-dir`，集群投递用 `--profile`（不进入分析配置）。`cores.*` 中每条 rule 的核数超过
`--cores` 预算时截断到预算值。

## 命令

```bash
omics-workflows population \
  --config /path/to/project/config/population.yaml \
  --run-dir /path/to/project/runs/pop001 \
  --cores 16 --mem-mb 64000 --check     # 只读预检，不建目录
```

去掉 `--check` 换成 `--dry-run` 预演 DAG（写入 config/plan.json 与 dryrun_status.json，不执行）；
再去掉 `--dry-run` 正式运行（local executor，日志/状态写入 `run_status.json`）。

### 集群按 rule 投递（可选）

`--profile` 传 Snakemake profile（YAML 或目录），如 cluster-generic 执行器把每条 rule 提交为独立
集群作业（submit 追加 jobscript 路径；cancel 按可执行文件 + jobid 列表调用（默认 ≤20/次、2 秒超时）；
status 以 shell 形式 `"<cmd> '<jobid>'"` 调用且 stdout 单行 `running|success|failed`）：

```yaml
executor: cluster-generic
jobs: 99
cluster-generic-submit-cmd: "/abs/submit-wrapper --outdir /abs/run"
cluster-generic-cancel-cmd: "/abs/cancel"
cluster-generic-status-cmd: "/abs/status"
latency-wait: 30
rerun-incomplete: true
```

有 profile 时命令行不再同传 `--executor/--cores/--resources`（避免覆盖 profile）；`--dry-run`
例外，显式落回 local executor，不依赖集群插件。需在所选 Python 环境安装
`snakemake-executor-plugin-cluster-generic`。配置中的 `cores.*` 作为各 rule 的 `threads`。

## 输出（`<run-dir>/`）

```text
00.data/        输入软链（VCF、分组表、ref/）
01.qc/          入口 VCF、plink2 QC 文件
02.prune/       剪枝结果
03.pca/         特征值与 PCA 图
04.tree/        建树 VCF、bootstrap、consense/nj/fastme 树
05.admixture/   ADMIXTURE Q/P 与图
06.LDdecay/     LDdecay 统计与图
07.select/<group>/   pi/ fst/ rod/ fst_pi_sweep/ xpclr/ tajimad/ candidate/
07.select/Gs_<group>/ 葛颂 PSR/PSG
08.report/      report.md 与 run_params.txt
benchmarks/     每条 rule 的资源记录
config/plan.json  本次运行计划（分析配置 + 预算 + 工具/代码指纹）
run_status.json / dryrun_status.json  启动命令、profile 与执行器记录
.snakemake/     断点续传状态（不要手工删除）
```

恢复：同一 `--run-dir` 与配置重新运行即可续跑（`--rerun-incomplete`）；比较不同方案请用新目录。
