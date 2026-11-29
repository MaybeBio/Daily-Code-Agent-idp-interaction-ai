from __future__ import annotations

import csv
import itertools
import json
import os
import re
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[1]
TERMINAL = {"completed", "partial", "failed", "cancelled", "interrupted"}
BATCH_GPU_LIMITS = {"single": 1, "parallel": 2, "parallel3": 3, "parallel4": 4}


def now():
    return datetime.now(ZoneInfo("Asia/Shanghai"))


def save_json(path: Path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(temporary, path)


def parse_fasta(text: str, max_length=2048, max_records=10000):
    records = []
    header = None
    sequence = []

    def finish():
        if header is None:
            return
        seq = "".join(sequence).upper()
        if not seq:
            raise ValueError(f"序列 {header[:60]} 为空")
        invalid = sorted(set(seq) - set("ACDEFGHIKLMNPQRSTVWYX"))
        if invalid:
            raise ValueError(f"序列 {header[:60]} 含不支持的字符：{''.join(invalid)}；接受标准 20 种氨基酸及 X")
        if len(records) >= max_records:
            raise ValueError(f"每个任务最多 {max_records} 条序列")
        stem = re.sub(r"[^A-Za-z0-9_-]", "_", header.split()[0])[:64] or "protein"
        records.append({"index": len(records), "header": header, "sequence": seq,
                        "length": len(seq), "too_long": len(seq) > max_length,
                        "file": f"{len(records)+1:04d}_{stem}.pdb"})

    for number, line in enumerate(text.lstrip("\ufeff").splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            finish()
            header, sequence = line[1:].strip(), []
            if not header or len(header) > 500:
                raise ValueError(f"第 {number} 行标题为空或超过 500 字符")
        elif header is None:
            raise ValueError(f"第 {number} 行之前缺少 FASTA 标题（>名称）")
        else:
            sequence.append("".join(line.split()))
    finish()
    if not records:
        raise ValueError("FASTA 文件中没有序列")
    return records


def validate_user(value):
    if not isinstance(value, str) or not re.fullmatch(r"[\w-]{1,32}", value, re.UNICODE):
        raise ValueError("用户名为 1–32 个汉字、字母、数字、下划线或短横线")
    return value


@dataclass
class Settings:
    output: Path = Path("/e/protein/ESMFold2_output")
    model: Path = ROOT
    host: str = "0.0.0.0"
    port: int = 5536
    max_length: int = 2048
    max_records: int = 10000
    max_upload: int = 4 * 1024 * 1024
    idle_memory_mib: int = 512
    idle_utilization: int = 5
    min_free_mib: int = 30000
    memory_fraction: float = 0.90
    chunk_size: int = 64
    num_loops: int = 3
    sampling_steps: int = 50
    job_timeout: int = 86400
    idle_timeout: int = 300
    allowed_gpus: tuple[str, ...] = ()


def smi(*args):
    try:
        return subprocess.check_output(["nvidia-smi", *args], text=True, timeout=10, stderr=subprocess.PIPE)
    except (OSError, subprocess.SubprocessError) as exc:
        raise RuntimeError("无法读取 GPU 状态，请检查 NVIDIA 驱动及服务权限；未启动预测") from exc


def query_gpus(settings: Settings, reserved=()):
    raw = smi("--query-gpu=index,uuid,name,memory.total,memory.used,utilization.gpu", "--format=csv,noheader,nounits")
    apps = smi("--query-compute-apps=gpu_uuid,pid", "--format=csv,noheader,nounits")
    busy = {}
    try:
        for row in csv.reader(apps.splitlines()):
            if len(row) >= 2:
                busy.setdefault(row[0].strip(), []).append(int(row[1].strip()))
    except ValueError as exc:
        raise RuntimeError("无法读取 GPU 进程，未分配显卡") from exc
    devices = []
    try:
        for row in csv.reader(raw.splitlines()):
            index, uuid, name, total, used, util = [part.strip() for part in row]
            if settings.allowed_gpus and index not in settings.allowed_gpus and uuid not in settings.allowed_gpus:
                continue
            total, used, util = int(total), int(used), int(util)
            idle = (uuid not in busy and uuid not in reserved and used <= settings.idle_memory_mib
                    and util <= settings.idle_utilization and total - used >= settings.min_free_mib)
            devices.append(dict(index=int(index), uuid=uuid, name=name, total_mib=total,
                                used_mib=used, utilization=util, idle=idle,
                                reserved=uuid in reserved, compute_process=uuid in busy,
                                pids=busy.get(uuid, [])))
    except (ValueError, TypeError) as exc:
        raise RuntimeError("GPU 状态不完整，无法安全分配显卡") from exc
    return devices


def select_gpus(devices, count, topology=""):
    idle = [gpu for gpu in devices if gpu["idle"]]
    if not idle:
        raise ValueError("目前无空余显卡，请稍后重试")
    if len(idle) < 2:
        raise ValueError("目前仅有 1 张空闲显卡，启动预测要求至少 2 张，请稍后重试")
    if len(idle) < count:
        raise ValueError(f"该模式需要 {count} 张空闲显卡，目前只有 {len(idle)} 张")
    # Minimise all pairwise transfer costs; ordered GPU indices keep NVLink pairs adjacent.
    links = {}
    columns = []
    for line in re.sub(r"\x1b\[[0-9;]*m", "", topology).splitlines():
        parts = line.split()
        if parts and parts[0] == "GPU0" and "GPU1" in parts:
            columns = [x for x in parts if re.fullmatch(r"GPU\d+", x)]
        elif parts and re.fullmatch(r"GPU\d+", parts[0]):
            for column, link in zip(columns, parts[1:]):
                links[(int(parts[0][3:]), int(column[3:]))] = link
    def score(group):
        cost = 0
        for a, b in itertools.combinations(group, 2):
            link = links.get((a["index"], b["index"]), "SYS")
            cost += 0 if link.startswith("NV") else {"PIX": 1, "PXB": 2, "PHB": 4, "NODE": 6}.get(link, 10)
        return cost, -sum(g["total_mib"] - g["used_mib"] for g in group)
    return list(min(itertools.combinations(idle, count), key=score))
