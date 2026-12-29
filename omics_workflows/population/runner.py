"""Population-specific configuration validation, plan building and workflow launcher."""

import copy
import hashlib
import re
import subprocess
import sys
from pathlib import Path

# Keep direct invocation available outside the repository, including --help.
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

# pylint: disable=wrong-import-position
from omics_workflows import __version__
from omics_workflows.common import workflow
from omics_workflows.common.arguments import argument_parser
from omics_workflows.common.resources import package_directory, source_boundary
from omics_workflows.common.workflow import (
    ConfigError,
    check_fields,
    check_value,
    digest,
    load_configuration,
    load_defaults,
    merge,
    validate_run_directory,
)

LAYOUT_VERSION = 1
TARGET = "all"

TOP_FIELDS = {
    "pop",
    "input_vcf",
    "fai",
    "gff",
    "fasta",
    "groups",
    "structure_group",
    "software",
    "run",
    "structure",
    "selection",
    "cores",
}
SOFTWARE_FIELDS = {"conda_env", "micromamba", "rscript", "xpclr_python", "xpclr_bin", "phylip_bin"}

STRUCTURE_FIELDS = {
    "group_col",
    "pca_colors",
    "maf",
    "geno",
    "dp_min",
    "dp_max",
    "ld_r2",
    "pca_npcs",
    "tree",
    "admixture",
    "ldecay_groups",
    "lddecay",
    "tree_admix",
}
SELECTION_FIELDS = {
    "group_col",
    "window",
    "step",
    "tajima_window",
    "pi_metric",
    "merge_dist",
    "include_groups",
    "plot",
    "xpclr",
    "gs",
}


def _check_optional_number(settings, name, path, **limits):
    """仅校验配置中实际出现的数值字段，给出完整字段路径。"""
    if name in settings:
        check_value(settings[name], (int, float), f"{path}.{name}", **limits)


def validate_software(settings):
    """校验软件/环境字段的名字、类型与非空约束。"""
    check_fields(settings, SOFTWARE_FIELDS, path="software")
    for name in settings:
        check_value(settings[name], str, f"software.{name}", min_length=1)


def validate_run(settings):
    """校验群体结构/受选择总开关的布尔类型。"""
    check_fields(settings, {"structure", "selection"}, path="run")
    for name in settings:
        check_value(settings[name], bool, "run." + name)


def validate_structure(settings):
    """校验群体结构参数分组；只检查当前出现的键，默认值由defaults.yaml补齐。"""
    check_fields(settings, STRUCTURE_FIELDS, path="structure")
    check_value(settings.get("group_col", "Group"), str, "structure.group_col", min_length=1)
    check_value(settings.get("pca_colors", ""), str, "structure.pca_colors")
    check_value(settings.get("maf", "auto"), (str, int, float), "structure.maf")
    _check_optional_number(settings, "geno", "structure", minimum=0, maximum=1)
    _check_optional_number(settings, "dp_min", "structure", minimum=0)
    _check_optional_number(settings, "dp_max", "structure", minimum=0)
    check_value(settings.get("ld_r2", "50 20 0.2"), str, "structure.ld_r2", min_length=1)
    _check_optional_number(settings, "pca_npcs", "structure", minimum=1)
    check_value(settings.get("ldecay_groups"), (str, type(None)), "structure.ldecay_groups")
    if "tree" in settings:
        check_fields(settings["tree"], {"nboot"}, path="structure.tree")
        if "nboot" in settings["tree"]:
            check_value(settings["tree"]["nboot"], int, "structure.tree.nboot", minimum=1)
    if "admixture" in settings:
        admix = settings["admixture"]
        check_fields(
            admix, {"k_min", "k_max", "jobs", "group_colors", "admix_colors"}, path="structure.admixture"
        )
        for name in ("k_min", "k_max"):
            if name in admix:
                check_value(admix[name], int, f"structure.admixture.{name}", minimum=2)
        for name in ("jobs",):
            if name in admix:
                check_value(admix[name], int, f"structure.admixture.{name}", minimum=1)
        for name in ("group_colors", "admix_colors"):
            if name in admix:
                check_value(admix[name], str, f"structure.admixture.{name}")
    if "lddecay" in settings:
        lddecay = settings["lddecay"]
        check_fields(lddecay, {"maxdist_kb", "jobs", "colors", "min_pairs"}, path="structure.lddecay")
        _check_optional_number(lddecay, "maxdist_kb", "structure.lddecay", minimum=1)
        if "jobs" in lddecay:
            check_value(lddecay["jobs"], int, "structure.lddecay.jobs", minimum=1)
        if "colors" in lddecay:
            check_value(lddecay["colors"], str, "structure.lddecay.colors")
        if "min_pairs" in lddecay:
            check_value(lddecay["min_pairs"], int, "structure.lddecay.min_pairs", minimum=0)
    if "tree_admix" in settings:
        tree_admix = settings["tree_admix"]
        check_fields(
            tree_admix,
            {"group_file", "group_col", "ks", "group_colors", "admix_colors"},
            path="structure.tree_admix",
        )
        if "group_file" in tree_admix:
            check_value(tree_admix["group_file"], (str, type(None)), "structure.tree_admix.group_file")
        for name in ("group_col", "ks", "group_colors", "admix_colors"):
            if name in tree_admix:
                check_value(tree_admix[name], str, f"structure.tree_admix.{name}")


def validate_selection(settings):
    """校验受选择参数分组（滑窗、XP-CLR、葛颂 GS、绘图）的类型与取值范围。"""
    check_fields(settings, SELECTION_FIELDS, path="selection")
    check_value(settings.get("group_col", "Group"), str, "selection.group_col", min_length=1)
    for name in ("window", "step", "tajima_window"):
        if name in settings:
            check_value(settings[name], int, f"selection.{name}", minimum=1)
    if "pi_metric" in settings:
        check_value(settings["pi_metric"], str, "selection.pi_metric", min_length=1)
    if "merge_dist" in settings:
        check_value(settings["merge_dist"], int, "selection.merge_dist", minimum=0)
    if "include_groups" in settings:
        include = settings["include_groups"]
        check_value(include, (list, type(None)), "selection.include_groups")
        if include:
            for i, name in enumerate(include):
                check_value(name, str, f"selection.include_groups[{i}]", min_length=1)
    if "plot" in settings:
        plot = settings["plot"]
        check_fields(plot, {"lab_size", "title_size", "axis_size", "palette"}, path="selection.plot")
        for name in ("lab_size", "title_size", "axis_size"):
            _check_optional_number(plot, name, "selection.plot", minimum=1)
        if "palette" in plot:
            check_value(plot["palette"], str, "selection.plot.palette", min_length=1)
    if "xpclr" in settings:
        xpclr = settings["xpclr"]
        check_fields(xpclr, {"jobs", "rrate", "maxsnps", "ld"}, path="selection.xpclr")
        if "jobs" in xpclr:
            check_value(xpclr["jobs"], int, "selection.xpclr.jobs", minimum=1)
        if "rrate" in xpclr:
            # PyYAML 按 YAML 1.1 把 4e-8 解析为字符串，允许数字或可转数字的字符串。
            check_value(xpclr["rrate"], (str, int, float), "selection.xpclr.rrate", min_length=1)
            try:
                float(xpclr["rrate"])
            except (TypeError, ValueError) as exc:
                raise ConfigError("selection.xpclr.rrate must be a number") from exc
        if "maxsnps" in xpclr:
            check_value(xpclr["maxsnps"], int, "selection.xpclr.maxsnps", minimum=1)
        _check_optional_number(xpclr, "ld", "selection.xpclr", minimum=0, maximum=1)
    if "gs" in settings:
        gs = settings["gs"]
        check_fields(
            gs,
            {
                "enabled",
                "window",
                "step",
                "flank",
                "min_snp",
                "z",
                "trim_sd",
                "pi_ratio_tail_q",
                "pi_ratio_abs",
                "merge_gap",
                "threads",
            },
            path="selection.gs",
        )
        if "enabled" in gs:
            check_value(gs["enabled"], bool, "selection.gs.enabled")
        for name in ("window", "step", "min_snp"):
            if name in gs:
                check_value(gs[name], int, f"selection.gs.{name}", minimum=1 if name != "min_snp" else 0)
        for name in ("flank", "merge_gap"):
            if name in gs:
                check_value(gs[name], int, f"selection.gs.{name}", minimum=0)
        for name in ("z", "trim_sd", "pi_ratio_abs"):
            _check_optional_number(gs, name, "selection.gs")
        _check_optional_number(gs, "pi_ratio_tail_q", "selection.gs", minimum=0, maximum=1)
        if "threads" in gs:
            check_value(gs["threads"], int, "selection.gs.threads", minimum=1)


def validate_groups(raw):
    """检查分组表配置的结构（列表或映射；条目为路径或含file/name/aa/bb的映射）。"""
    if isinstance(raw, dict):
        items = []
        for key, value in raw.items():
            check_value(key, str, "groups key", min_length=1)
            items.append(value if isinstance(value, dict) else {"file": value})
    elif isinstance(raw, list):
        items = raw
    else:
        raise ConfigError("groups must be a list or mapping")
    if not items:
        raise ConfigError("groups must contain at least one group file")
    for index, item in enumerate(items):
        path = f"groups[{index}]"
        if isinstance(item, str):
            check_value(item, str, path, min_length=1)
            continue
        check_fields(item, {"file", "group_file", "name", "aa", "bb"}, path=path)
        if "file" not in item and "group_file" not in item:
            raise ConfigError(f"{path} missing required field: file")
        for name in ("file", "group_file", "name", "aa", "bb"):
            if name in item:
                check_value(item[name], str, f"{path}.{name}", min_length=1)


def validate_config(config):
    """检查项目配置结构与字段类型；不填充默认值，文件存在性由resolve_config检查。"""
    required = {"input_vcf", "fai", "gff", "groups"}
    check_fields(config, TOP_FIELDS, required=required)
    for name in ("input_vcf", "fai", "gff"):
        check_value(config[name], str, name, min_length=1)
    for name in ("pop", "fasta", "structure_group"):
        if name in config:
            check_value(config[name], (str, type(None)), name)
    validate_groups(config["groups"])
    if "software" in config:
        validate_software(config["software"])
    if "run" in config:
        validate_run(config["run"])
    if "structure" in config:
        validate_structure(config["structure"])
    if "selection" in config:
        validate_selection(config["selection"])
    if "cores" in config:
        check_fields(config["cores"], path="cores")
        for name, value in config["cores"].items():
            check_value(value, int, f"cores.{name}", minimum=1)


def normalize_config(raw):
    """忽略 run_pipeline 旧配置的 outdir/cluster：结果目录由 --run-dir 给出，集群投递由 --profile 给出。"""
    if not isinstance(raw, dict):
        return raw
    result = copy.deepcopy(raw)
    dropped = [key for key in ("outdir", "cluster") if key in result]
    for key in dropped:
        result.pop(key)
    if dropped:
        print(
            f"[population] ignored config field(s): {', '.join(dropped)} "
            "(use --run-dir for the output directory and --profile for cluster execution)",
            flush=True,
        )
    return result


def read_group_labels(path, group_col):
    """读取分组表的标签列，按表头自动定位列；返回去重后的标签列表。"""
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as handle:
            rows = [
                [cell.strip() for cell in (line.rstrip("\r\n").split("\t") if "\t" in line else line.split())]
                for line in handle
                if line.strip()
            ]
    except OSError as exc:
        raise ConfigError(str(exc)) from exc
    if not rows:
        raise ConfigError(f"empty group table: {path}")
    header = [cell.lower() for cell in rows[0]]
    has_header = any(name in ("sample", "id", "group") for name in header) or group_col in rows[0]
    index = rows[0].index(group_col) if group_col in rows[0] else (1 if len(rows[0]) > 1 else 0)
    data = rows[1:] if has_header else rows
    labels = []
    for row in data:
        if len(row) > index and row[index] and row[index] not in labels:
            labels.append(row[index])
    if not labels:
        raise ConfigError(f"no group labels found in {path} (column: {group_col})")
    return labels


def read_sample_ids(path):
    """按 01.qc 的同一约定读取样本 ID：第一列，首行首列名为 Sample 时跳过表头。"""
    samples = []
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as handle:
            for lineno, line in enumerate(handle):
                line = line.rstrip("\r\n")
                if not line.strip():
                    continue
                cell = (line.split("\t") if "\t" in line else line.split())[0].strip()
                if lineno == 0 and cell.lower() == "sample":
                    continue
                if cell and cell not in samples:
                    samples.append(cell)
    except OSError as exc:
        raise ConfigError(str(exc)) from exc
    if not samples:
        raise ConfigError(f"no sample IDs found in group table: {path}")
    return samples


def normalize_groups(raw, group_col, need_pairs, base):
    """解析并校验分组表，返回含绝对路径与 aa/bb 的分组列表；非法输入抛ConfigError。"""
    items = []
    if isinstance(raw, dict):
        for key, value in raw.items():
            items.append({"file": value, "name": key} if isinstance(value, str) else dict(value or {}, name=key))
    else:
        for value in raw:
            items.append({"file": value} if isinstance(value, str) else dict(value or {}))
    groups, seen = [], set()
    for item in items:
        raw_file = item.get("file") or item.get("group_file")
        if not raw_file:
            raise ConfigError("group entry missing file")
        path = Path(raw_file)
        if not path.is_absolute():
            path = base / path
        path = path.resolve()
        if not path.is_file():
            raise ConfigError(f"group file does not exist: {path}")
        name = str(item.get("name") or path.name.split(".")[0])
        if name in seen:
            raise ConfigError(f"duplicate group directory name: {name}")
        seen.add(name)
        labels = read_group_labels(path, group_col)
        aa, bb = item.get("aa"), item.get("bb")
        if need_pairs and (not aa or not bb):
            wild = [label for label in labels if re.search(r"wild", label, re.I)]
            if len(labels) == 2 and len(wild) == 1:
                bb, aa = wild[0], [label for label in labels if label != wild[0]][0]
            else:
                raise ConfigError(f"group {name} requires explicit aa/bb (labels: {labels})")
        if need_pairs and (aa not in labels or bb not in labels):
            raise ConfigError(f"group {name} aa/bb not in labels: {labels}")
        groups.append({"file": str(path), "name": name, "aa": aa, "bb": bb})
    return groups


def resolve_input(value, base, label):
    """解析输入文件路径（相对路径按 YAML 所在目录），返回绝对路径并检查存在。"""
    path = Path(value)
    if not path.is_absolute():
        path = base / path
    path = path.resolve()
    if not path.is_file():
        raise ConfigError(f"{label} file does not exist: {path}")
    return str(path)


def module_code(repository):
    """返回模块脚本与规则的SHA-256字典，键为包内相对路径。"""
    root = Path(repository) / "population"
    paths = [
        root / "runner.py",
        root / "Snakefile",
        root / "defaults.yaml",
        *sorted((root / "scripts").glob("*")),
    ]
    return {
        str(path.relative_to(repository)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in paths
        if path.is_file()
    }


def resolve_config(config_path, repository, run_dir, cores, mem_mb):
    """读取项目配置、合并默认值、校验输入文件并返回群体现有分析运行计划。

    结果目录必须在代码仓库外且不含空白；所有输入文件（VCF/FAI/GFF/FASTA/分组表）必须存在。
    此时只检查配置与文件存在性，不解析 VCF 内容、不创建运行目录。
    """
    config_path = Path(config_path).resolve()
    repository = Path(repository).resolve()
    run_dir = Path(run_dir).resolve()
    boundary = source_boundary(repository)
    validate_run_directory(boundary, run_dir, cores, mem_mb, LAYOUT_VERSION)
    raw = load_configuration(config_path, validate_config, normalize_config)
    defaults = load_defaults(repository / "population/defaults.yaml")
    settings = merge(defaults, raw)
    validate_config(settings)

    unknown_cores = set(settings["cores"]) - set(defaults["cores"])
    if unknown_cores:
        raise ConfigError(f"unknown cores entries: {', '.join(sorted(unknown_cores))}")
    admix = settings["structure"]["admixture"]
    if admix["k_max"] < admix["k_min"]:
        raise ConfigError("structure.admixture.k_max must be >= k_min")
    base = config_path.parent
    resolved = {}
    for name in ("input_vcf", "fai", "gff"):
        resolved[name] = resolve_input(settings[name], base, name)
    resolved["fasta"] = resolve_input(settings["fasta"], base, "fasta") if settings.get("fasta") else None
    resolved["pop"] = str(settings.get("pop") or Path(resolved["input_vcf"]).stem)

    select_on = bool(settings["run"]["selection"])
    groups = normalize_groups(settings["groups"], settings["structure"]["group_col"], select_on, base)
    names = [group["name"] for group in groups]
    include = settings["selection"].get("include_groups")
    if include:
        unknown = [name for name in include if name not in names]
        if unknown:
            raise ConfigError(f"selection.include_groups refers to unknown groups: {unknown}")
    structure_group = settings.get("structure_group")
    if structure_group:
        matches = [
            group for group in groups if str(structure_group) in (group["name"], group["file"], Path(group["file"]).name)
        ]
        if not matches:
            raise ConfigError(f"structure_group={structure_group} does not match groups: {names}")
        structure_file = matches[0]["file"]
    else:
        structure_file = groups[0]["file"]
    tree_admix = settings["structure"]["tree_admix"]
    if tree_admix.get("group_file"):
        tree_admix["group_file"] = resolve_input(
            tree_admix["group_file"], base, "structure.tree_admix.group_file"
        )

    # 每条 rule 的 threads 不超过 --cores 预算，避免 local executor 无法调度。
    rule_cores = {name: min(int(value), cores) for name, value in settings["cores"].items()}
    settings["cores"] = rule_cores
    plan = {
        "layout_version": LAYOUT_VERSION,
        "config_path": str(config_path),
        "repository": str(repository),
        "framework": {"name": "omics-workflows", "version": __version__, "workflow": "population"},
        "run_dir": str(run_dir),
        "budget": {"cores": cores, "mem_mb": mem_mb},
        "sample_order": read_sample_ids(structure_file),
        "target": TARGET,
        "pop": resolved["pop"],
        "outdir": str(run_dir),
        "input_vcf": resolved["input_vcf"],
        "fai": resolved["fai"],
        "gff": resolved["gff"],
        "fasta": resolved["fasta"],
        "groups": groups,
        "structure_group": structure_group,
        "software": settings["software"],
        "run": settings["run"],
        "structure": settings["structure"],
        "selection": settings["selection"],
        "cores": settings["cores"],
    }
    plan["code"] = module_code(repository)
    plan["plan_id"] = digest(plan)
    return plan


def main(argv=None, prog=None):
    """解析 population 流程命令，执行预检、预演或正式分析；返回退出码。"""
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = argument_parser(
        description="群体分析：群体结构（PCA/建树/ADMIXTURE/LDdecay）+ 受选择扫描（FST/Pi_ratio/XP-CLR/葛颂 GS）。",
        prog=prog,
        epilog=(
            "说明：\n"
            "  项目 YAML 提供输入 VCF、参考 FAI/GFF（FASTA 可选）与分组表；其余算法与软件参数有默认值。\n"
            "  --profile 为可选 Snakemake profile（目录或 YAML），用于按 rule 独立投递集群作业（如 cluster-generic）。\n"
            "  不提供 --profile 时使用 Snakemake local executor，预算由 --cores/--mem-mb 提供。\n\n"
            "示例：\n"
            "  omics-workflows population --config config/population.yaml \\\n"
            "    --run-dir runs/pop001 --cores 16 --mem-mb 64000 --check\n"
            "  omics-workflows population --config config/population.yaml \\\n"
            "    --run-dir runs/pop001 --cores 16 --mem-mb 64000 --dry-run"
        ),
    )
    parser.add_argument(
        "--config",
        required=True,
        type=Path,
        help="类型：YAML文件路径；必填。项目配置；输入文件相对路径按此文件所在目录解析。",
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        type=Path,
        help="类型：目录路径；必填。分析结果与运行记录目录；须位于代码目录之外且路径不含空白字符。恢复运行时使用原目录。",
    )
    parser.add_argument(
        "--cores",
        required=True,
        type=int,
        help="类型：整数，至少1；必填。流程可用CPU总数；每条rule的核数超过此值时截断到该值。本参数不提交集群作业。",
    )
    parser.add_argument(
        "--mem-mb",
        required=True,
        type=int,
        help="类型：整数，单位MB，至少1024；必填。流程可用总内存；本参数不向集群申请内存。",
    )
    parser.add_argument(
        "--profile",
        type=Path,
        help=(
            "类型：目录或YAML文件路径；默认不设置。Snakemake profile，承载执行后端设置"
            "（executor、jobs、提交/取消/状态命令、集群预算等）；不设置时使用local executor，"
            "由--cores/--mem-mb提供预算。设置后除--dry-run外不再向Snakemake传执行器与预算参数。"
        ),
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="类型：布尔开关；默认关闭，无需赋值。仅检查配置与输入文件存在性，不创建运行目录；与--dry-run同时使用时本选项优先。",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="类型：布尔开关；默认关闭，无需赋值。生成运行计划并预演步骤依赖，不执行分析；提供--profile时仍落回local executor预演。",
    )
    args = parser.parse_args(argv)
    with package_directory() as repository:
        return execute(args, parser, repository)


def execute(args, parser, repository):
    """以包资源根目录执行配置解析、预检和Snakemake启动，返回退出码。"""
    try:
        plan = resolve_config(args.config, repository, args.run_dir, args.cores, args.mem_mb)
        workflow.validate_profile(args.profile)
        snakemake = Path(sys.prefix) / "bin/snakemake"
        if not snakemake.is_file():
            raise ConfigError("snakemake missing from the unified environment")
    except (ConfigError, OSError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"PRECHECK FAILED: {exc}\n")
    print(
        f'PRECHECK PASS: pop={plan["pop"]} samples={len(plan["sample_order"])} '
        f'groups={",".join(group["name"] for group in plan["groups"])} '
        f'cores={args.cores} mem_mb={args.mem_mb} profile={args.profile or "none"}',
        flush=True,
    )
    if args.check:
        return 0
    try:
        return workflow.execute_workflow(
            plan,
            Path(repository) / "population/Snakefile",
            TARGET,
            None,
            args.dry_run,
            args.profile,
        )
    except (ConfigError, OSError, ValueError) as error:
        parser.exit(2, f"RUN PREPARATION FAILED: {error}\n")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
