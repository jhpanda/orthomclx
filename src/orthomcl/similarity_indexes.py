from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Union

from orthomcl.process_monitor import run_monitored

SIMILARITY_RECORD_SIZE = 32
RECORD_REF_SIZE = 8
QUERY_RANGE_SIZE = 16
QUERY_TAXON_GROUP_SIZE = 32
QUERY_GROUP_SIZE = 32


def ensure_similarity_index_builder_built() -> Path:
    root = Path(__file__).resolve().parents[2]
    binary = root / "build" / "build_similarity_indexes"
    source = root / "src" / "c" / "build_similarity_indexes.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", "build-similarity-indexes"], cwd=root, check=True)
    return binary


def _is_fresh_sidecar(path: Path, binary_path: Path, record_count: int, item_size: int) -> bool:
    if not path.exists() or path.stat().st_mtime < binary_path.stat().st_mtime:
        return False
    size = path.stat().st_size
    if size % item_size != 0:
        return False
    return record_count == 0 or size > 0


def _is_fresh_stats(path: Path, binary_path: Path, record_count: int) -> bool:
    if not path.exists() or path.stat().st_mtime < binary_path.stat().st_mtime:
        return False
    try:
        values = {}
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) == 2:
                    values[fields[0]] = fields[1]
        return int(values.get("record_count", "-1")) == record_count and "zero_evalue_score_exp" in values
    except (OSError, ValueError):
        return False


def build_similarity_indexes(compiled_dir: Union[str, Path], *, required: bool = False, threads: int = 1, mode: str = "full") -> None:
    compiled_dir = Path(compiled_dir)
    if mode not in {"full", "ortholog"}:
        raise ValueError(f"Unknown similarity index mode: {mode}")
    binary_path = compiled_dir / "similarities.bin"
    compact_refs = [
        compiled_dir / "refs.query_taxon_best.bin",
        compiled_dir / "refs.query_taxon_best.query_subject.bin",
    ]
    full_refs = [
        compiled_dir / "refs.query_subject.bin",
        compiled_dir / "refs.query_evalue.bin",
    ]
    compact_sidecars = [
        (compiled_dir / "ranges.query_taxon_best.query_subject.bin", QUERY_RANGE_SIZE),
        (compiled_dir / "groups.query_taxon_best.bin", QUERY_TAXON_GROUP_SIZE),
    ]
    full_sidecars = [
        (compiled_dir / "ranges.query_subject.bin", QUERY_RANGE_SIZE),
        (compiled_dir / "groups.query_evalue.bin", QUERY_GROUP_SIZE),
    ]
    stats_path = compiled_dir / "similarity.stats.tsv"
    expected_ref_size = None
    record_count = 0
    if binary_path.exists() and binary_path.stat().st_size % SIMILARITY_RECORD_SIZE == 0:
        record_count = binary_path.stat().st_size // SIMILARITY_RECORD_SIZE
        expected_ref_size = record_count * RECORD_REF_SIZE
    stats_fresh = binary_path.exists() and expected_ref_size is not None and _is_fresh_stats(stats_path, binary_path, record_count)
    compact_indexes_fresh = (
        binary_path.exists()
        and expected_ref_size is not None
        and all(
            path.exists()
            and path.stat().st_mtime >= binary_path.stat().st_mtime
            and path.stat().st_size % RECORD_REF_SIZE == 0
            and (record_count == 0 or path.stat().st_size > 0)
            for path in compact_refs
        )
        and all(_is_fresh_sidecar(path, binary_path, record_count, item_size) for path, item_size in compact_sidecars)
    )
    full_indexes_fresh = (
        compact_indexes_fresh
        and all(
            path.exists()
            and path.stat().st_mtime >= binary_path.stat().st_mtime
            and path.stat().st_size == expected_ref_size
            for path in full_refs
        )
        and all(_is_fresh_sidecar(path, binary_path, record_count, item_size) for path, item_size in full_sidecars)
    )
    require_stats = bool(os.environ.get("ORTHOMCLX_SKIP_SIMILARITY_SCAN"))
    compact_fresh = compact_indexes_fresh and (stats_fresh or not require_stats)
    full_fresh = full_indexes_fresh and (stats_fresh or not require_stats)
    if (mode == "ortholog" and compact_fresh) or (mode == "full" and full_fresh):
        return
    if shutil.which("make") is None:
        if required:
            raise RuntimeError("make is required to build reusable similarity indexes")
        return
    try:
        binary = ensure_similarity_index_builder_built()
        print(f"[orthomclx] building {mode} reusable similarity indexes in {compiled_dir}")
        env = dict(os.environ)
        thread_count = str(max(1, threads))
        env["ORTHOMCLX_THREADS"] = thread_count
        env["OMP_NUM_THREADS"] = thread_count
        env.setdefault("OMP_PROC_BIND", "true")
        env.setdefault("OMP_PLACES", "cores")
        if require_stats and ((mode == "ortholog" and compact_indexes_fresh) or (mode == "full" and full_indexes_fresh)) and not stats_fresh:
            print(f"[orthomclx] building reusable similarity stats in {compiled_dir}")
            run_monitored(
                [str(binary), str(compiled_dir / "similarities.bin"), str(compiled_dir), thread_count, "stats"],
                env=env,
                label="build_similarity_indexes[stats]",
            )
            return
        run_monitored(
            [str(binary), str(compiled_dir / "similarities.bin"), str(compiled_dir), thread_count, mode],
            env=env,
            label=f"build_similarity_indexes[{mode}]",
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        if required:
            raise
