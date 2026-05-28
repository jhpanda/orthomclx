#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path


FORMAT_OUTPUT = "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"


@dataclass
class Shard:
    shard_id: str
    fasta: Path
    table: Path
    query_db: Path
    result_db: Path
    tmp_dir: Path
    protein_count: int
    amino_acids: int


class CommandError(RuntimeError):
    def __init__(
        self,
        shard_id: str,
        command: list[str],
        returncode: int,
        log_path: Path,
        protein_count: int,
        amino_acids: int,
    ):
        self.shard_id = shard_id
        self.command = command
        self.returncode = returncode
        self.log_path = log_path
        super().__init__(
            f"Shard {shard_id} failed with exit code {returncode}; "
            f"proteins={protein_count}; amino_acids={amino_acids}; "
            f"log={log_path}; command={' '.join(command)}"
        )


def main() -> int:
    try:
        sys.stdout.reconfigure(line_buffering=True)
        sys.stderr.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    parser = argparse.ArgumentParser(description="Run MMseqs searches for balanced query shards.")
    parser.add_argument("--shard-dir", required=True, type=Path, help="Directory containing query_shard_*.faa files.")
    parser.add_argument("--target-fasta", required=True, type=Path, help="Combined target FASTA searched by every shard.")
    parser.add_argument("--target-db", required=True, type=Path, help="MMseqs target DB prefix.")
    parser.add_argument("--out-dir", required=True, type=Path, help="Directory for per-shard DBs, logs, and tables.")
    parser.add_argument("--merged-output", required=True, type=Path, help="Merged BLAST-like output table.")
    parser.add_argument("--sensitivity", type=float, default=3.0, help="MMseqs -s sensitivity.")
    parser.add_argument("--evalue", default="1e-3", help="MMseqs -e cutoff.")
    parser.add_argument("--max-seqs", type=int, default=5000, help="MMseqs --max-seqs per query.")
    parser.add_argument("--threads-per-job", type=int, default=6, help="Threads used by each shard search.")
    parser.add_argument("--jobs", type=int, default=6, help="Shard jobs to run concurrently.")
    parser.add_argument("--mmseqs-binary", default="mmseqs", help="MMseqs executable.")
    parser.add_argument("--create-index", action="store_true", help="Run mmseqs createindex for the target DB before searching.")
    parser.add_argument("--force", action="store_true", help="Re-run shards even when non-empty shard tables already exist.")
    parser.add_argument("--retries", type=int, default=1, help="Retry failed shard searches this many times with safer thread settings.")
    parser.add_argument("--retry-threads", type=int, default=1, help="Threads per MMseqs search when retrying a failed shard.")
    parser.add_argument("--tmp-root", type=Path, help="Node-local directory for MMseqs temporary files. Defaults to ORTHOMCLX_TMP_ROOT, SLURM_TMPDIR, TMPDIR, or /tmp.")
    parser.add_argument("--keep-tmp", action="store_true", help="Keep per-shard MMseqs tmp directories after successful shards.")
    args = parser.parse_args()

    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    if args.threads_per_job < 1:
        raise SystemExit("--threads-per-job must be at least 1")
    if args.retries < 0:
        raise SystemExit("--retries must be at least 0")
    if args.retry_threads < 1:
        raise SystemExit("--retry-threads must be at least 1")
    if shutil.which(args.mmseqs_binary) is None:
        raise SystemExit(f"Could not find MMseqs binary: {args.mmseqs_binary}")

    start = time.perf_counter()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.merged_output.parent.mkdir(parents=True, exist_ok=True)
    args.tmp_root = resolve_tmp_root(args)
    args.tmp_root.mkdir(parents=True, exist_ok=True)
    print(f"[run_mmseqs_shards] using MMseqs tmp root: {args.tmp_root}")

    ensure_target_db(args)
    shards = discover_shards(args)
    if not shards:
        raise SystemExit(f"No non-empty query_shard_*.faa files found in {args.shard_dir}")

    print(
        f"[run_mmseqs_shards] running {len(shards)} shards "
        f"jobs={args.jobs} threads_per_job={args.threads_per_job} "
        f"sensitivity={args.sensitivity} evalue={args.evalue} max_seqs={args.max_seqs} "
        f"retries={args.retries} retry_threads={args.retry_threads}"
    )
    run_shards(args, shards)
    merge_tables(shards, args.merged_output)
    print(f"[run_mmseqs_shards] finished in {time.perf_counter() - start:.2f}s: {args.merged_output}")
    return 0


def ensure_target_db(args) -> None:
    args.local_target_db = args.tmp_root / "target_db" / args.target_db.name
    args.local_target_db.parent.mkdir(parents=True, exist_ok=True)
    if mmseqs_prefix_exists(args.local_target_db):
        print(f"[run_mmseqs_shards] reusing local target DB: {args.local_target_db}")
        args.search_target_db = args.local_target_db
    else:
        command = [args.mmseqs_binary, "createdb", str(args.target_fasta), str(args.local_target_db)]
        print(f"[run_mmseqs_shards] creating local target DB: {' '.join(command)}")
        run_command(command, None)
        args.search_target_db = args.local_target_db

    if args.create_index:
        index_tmp = args.tmp_root / "target_index_tmp"
        index_tmp.mkdir(parents=True, exist_ok=True)
        command = [
            args.mmseqs_binary,
            "createindex",
            str(args.search_target_db),
            str(index_tmp),
            "--threads",
            str(args.threads_per_job),
        ]
        print(f"[run_mmseqs_shards] creating target index: {' '.join(command)}")
        run_command(command, None)


def discover_shards(args) -> list[Shard]:
    query_db_dir = args.tmp_root / "query_dbs"
    result_db_dir = args.tmp_root / "result_dbs"
    table_dir = args.out_dir / "tables"
    tmp_root = args.tmp_root
    for directory in (query_db_dir, result_db_dir, table_dir, tmp_root, args.out_dir / "logs"):
        directory.mkdir(parents=True, exist_ok=True)

    shards: list[Shard] = []
    for fasta in sorted(args.shard_dir.glob("query_shard_*.faa")):
        protein_count, amino_acids = fasta_stats(fasta)
        if protein_count == 0:
            continue
        shard_id = fasta.stem.replace("query_shard_", "")
        shards.append(
            Shard(
                shard_id=shard_id,
                fasta=fasta,
                table=table_dir / f"shard_{shard_id}.tbl",
                query_db=query_db_dir / f"query_shard_{shard_id}.db",
                result_db=result_db_dir / f"result_{shard_id}.db",
                tmp_dir=tmp_root / f"tmp_{shard_id}",
                protein_count=protein_count,
                amino_acids=amino_acids,
            )
        )
    return shards


def run_shards(args, shards: list[Shard]) -> None:
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = [executor.submit(run_one_shard, args, shard) for shard in shards]
        for future in as_completed(futures):
            future.result()


def run_one_shard(args, shard: Shard) -> None:
    if shard.table.exists() and shard.table.stat().st_size > 0 and not args.force:
        print(
            f"[run_mmseqs_shards] skip shard {shard.shard_id}: existing output "
            f"{shard.table} ({shard.protein_count} proteins, {shard.amino_acids} aa)"
        )
        return

    total_start = time.perf_counter()
    print(f"[run_mmseqs_shards] start shard {shard.shard_id}: {shard.protein_count} proteins, {shard.amino_acids} aa")
    last_error: CommandError | None = None
    for attempt in range(args.retries + 1):
        retrying = attempt > 0
        threads_per_job = min(args.retry_threads, args.threads_per_job) if retrying else args.threads_per_job
        log_path = args.out_dir / "logs" / f"shard_{shard.shard_id}.attempt_{attempt + 1}.log"
        if retrying:
            print(
                f"[run_mmseqs_shards] retry shard {shard.shard_id} attempt {attempt + 1}/"
                f"{args.retries + 1} with threads_per_job={threads_per_job}"
            )
        try:
            run_one_shard_attempt(args, shard, log_path, threads_per_job)
        except CommandError as error:
            last_error = error
            print(
                f"[run_mmseqs_shards] shard {shard.shard_id} attempt {attempt + 1} failed "
                f"with exit code {error.returncode}; log={error.log_path}"
            )
            if attempt == args.retries:
                raise
            continue
        if not shard.table.exists() or shard.table.stat().st_size == 0:
            print(f"[run_mmseqs_shards] warning shard {shard.shard_id} produced empty output: {shard.table}")
        print(f"[run_mmseqs_shards] done shard {shard.shard_id} in {time.perf_counter() - total_start:.2f}s")
        return
    if last_error is not None:
        raise last_error


def run_one_shard_attempt(args, shard: Shard, log_path: Path, threads_per_job: int) -> None:
    for directory in (shard.query_db.parent, shard.result_db.parent, shard.table.parent, shard.tmp_dir.parent, log_path.parent):
        directory.mkdir(parents=True, exist_ok=True)
    remove_mmseqs_prefix(shard.query_db)
    remove_mmseqs_prefix(shard.result_db)
    if shard.tmp_dir.exists():
        shutil.rmtree(shard.tmp_dir)
    if shard.table.exists():
        shard.table.unlink()
    shard.tmp_dir.mkdir(parents=True, exist_ok=True)

    commands = [
        [args.mmseqs_binary, "createdb", str(shard.fasta), str(shard.query_db)],
        [
            args.mmseqs_binary,
            "search",
            str(shard.query_db),
            str(args.search_target_db),
            str(shard.result_db),
            str(shard.tmp_dir),
            "-s",
            str(args.sensitivity),
            "-e",
            str(args.evalue),
            "--max-seqs",
            str(args.max_seqs),
            "--threads",
            str(threads_per_job),
        ],
        [
            args.mmseqs_binary,
            "convertalis",
            str(shard.query_db),
            str(args.search_target_db),
            str(shard.result_db),
            str(shard.table),
            "--format-output",
            FORMAT_OUTPUT,
        ],
    ]
    with log_path.open("w", buffering=1) as log_handle:
        for command in commands:
            log_handle.write(" ".join(command) + "\n")
            completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
            if completed.returncode != 0:
                raise CommandError(
                    shard.shard_id,
                    command,
                    completed.returncode,
                    log_path,
                    shard.protein_count,
                    shard.amino_acids,
                )
    if not args.keep_tmp and shard.tmp_dir.exists():
        shutil.rmtree(shard.tmp_dir)


def merge_tables(shards: list[Shard], merged_output: Path) -> None:
    start = time.perf_counter()
    written = 0
    with merged_output.open("w") as out:
        for shard in sorted(shards, key=lambda item: item.shard_id):
            if not shard.table.exists():
                raise FileNotFoundError(f"Missing shard table for merge: {shard.table}")
            with shard.table.open() as handle:
                for line in handle:
                    out.write(line)
                    written += 1
    print(f"[run_mmseqs_shards] merged {len(shards)} shard tables, {written} rows in {time.perf_counter() - start:.2f}s")


def run_command(command: list[str], log_path: Path | None) -> None:
    if log_path is None:
        completed = subprocess.run(command, check=False)
    else:
        with log_path.open("w", buffering=1) as log_handle:
            log_handle.write(" ".join(command) + "\n")
            completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
    if completed.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {completed.returncode}: {' '.join(command)}")


def resolve_tmp_root(args) -> Path:
    if args.tmp_root is not None:
        base = args.tmp_root
    else:
        base = Path(
            os.environ.get(
                "ORTHOMCLX_TMP_ROOT",
                os.environ.get(
                    "SLURM_TMPDIR",
                    os.environ.get("TMPDIR", f"/tmp/{os.environ.get('USER', 'orthomclx')}"),
                ),
            )
        )
    digest = hashlib.sha1(str(args.out_dir.resolve()).encode("utf-8")).hexdigest()[:12]
    return base / f"orthomclx_mmseqs_{digest}"


def fasta_stats(path: Path) -> tuple[int, int]:
    count = 0
    amino_acids = 0
    sequence_parts: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sequence_parts:
                    count += 1
                    amino_acids += sum(len(part) for part in sequence_parts)
                sequence_parts = []
            else:
                sequence_parts.append(line)
    if sequence_parts:
        count += 1
        amino_acids += sum(len(part) for part in sequence_parts)
    return count, amino_acids


def mmseqs_prefix_exists(prefix: Path) -> bool:
    if prefix.exists():
        return True
    return any(prefix.parent.glob(prefix.name + "*"))


def remove_mmseqs_prefix(prefix: Path) -> None:
    if not prefix.parent.exists():
        return
    for path in prefix.parent.glob(prefix.name + "*"):
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()


if __name__ == "__main__":
    raise SystemExit(main())
