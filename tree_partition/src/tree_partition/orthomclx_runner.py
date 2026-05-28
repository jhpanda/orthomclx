from __future__ import annotations

import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

from tree_partition.fasta import read_fasta_records, write_fasta_record
from tree_partition.partition import read_clade_manifest
from tree_partition.species import resolve_species_fasta
from tree_partition.timing import format_duration


def log(message: str) -> None:
    print(message, flush=True)


@dataclass
class CladeRunConfig:
    clades_dir: Path
    fasta_dir: Path
    blast: Path | None
    out_dir: Path
    orthomclx: str
    mmseqs_binary: str
    mmseqs_sensitivity: float
    mmseqs_evalue: str
    mmseqs_max_seqs: int
    mmseqs_num_shards: int
    mmseqs_shard_jobs: int
    mmseqs_threads_per_job: int
    pcut: float
    ecut: str
    threads: int
    jobs: int
    run_mcl: bool
    mcl_threads: int | None
    execute: bool


@dataclass
class CladeCommand:
    name: str
    command: list[str]
    log_path: Path
    mmseqs_script: Path | None = None


def build_clade_commands(config: CladeRunConfig) -> list[CladeCommand]:
    manifest = config.clades_dir / "clades.tsv"
    clades = read_clade_manifest(manifest)
    commands: list[CladeCommand] = []
    for clade in clades:
        clade_dir = config.clades_dir / clade.name
        run_dir = config.out_dir / clade.name
        run_dir.mkdir(parents=True, exist_ok=True)
        log_path = run_dir / "orthomclx.log"
        input_path = config.fasta_dir if config.blast is not None else run_dir / "query_fastas"
        blast_path = config.blast if config.blast is not None else run_dir / "shard_results" / "tables"
        mmseqs_script = None if config.blast is not None else run_dir / "run_mmseqs.sh"
        command = [
            config.orthomclx,
            "--input",
            str(input_path),
            "--blast",
            str(blast_path),
            "--out",
            str(run_dir / "run"),
            "--pcut",
            str(config.pcut),
            "--ecut",
            str(config.ecut),
            "--threads",
            str(config.threads),
        ]
        if config.blast is not None:
            command.extend(["--species-list", str(clade_dir / "species.txt")])
        if config.run_mcl:
            command.append("--run-mcl")
        if config.mcl_threads is not None:
            command.extend(["--mcl-threads", str(config.mcl_threads)])
        commands.append(CladeCommand(name=clade.name, command=command, log_path=log_path, mmseqs_script=mmseqs_script))
    return commands


def run_clades(config: CladeRunConfig) -> None:
    try:
        sys.stdout.reconfigure(line_buffering=True)
        sys.stderr.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    config.out_dir.mkdir(parents=True, exist_ok=True)
    if config.blast is None:
        prepare_mmseqs_clade_searches(config)
    commands = build_clade_commands(config)
    script_path = config.out_dir / "run_clades.sh"
    write_command_script(script_path, commands)
    log(f"[tree_partition] prepared {len(commands)} clade orthomclx commands: {script_path}")

    if not config.execute:
        log("[tree_partition] dry run only; add --execute to launch clade jobs")
        return

    jobs = max(1, config.jobs)
    log(f"[tree_partition] running clade jobs with jobs={jobs}")
    start = time.perf_counter()
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = [executor.submit(run_one_clade, item) for item in commands]
        for future in as_completed(futures):
            name, seconds = future.result()
            log(f"[tree_partition] clade complete {name} in {format_duration(seconds)}")
    log(f"[tree_partition] all clade jobs complete in {format_duration(time.perf_counter() - start)}")


def run_one_clade(item: CladeCommand) -> tuple[str, float]:
    start = time.perf_counter()
    item.log_path.parent.mkdir(parents=True, exist_ok=True)
    log(f"[tree_partition] clade start {item.name}; log={item.log_path}")
    with item.log_path.open("w", buffering=1) as log_handle:
        if item.mmseqs_script is not None:
            log(f"[tree_partition] clade {item.name}: within-clade MMseqs start")
            mmseqs_start = time.perf_counter()
            log_handle.write(shlex.join([str(item.mmseqs_script)]) + "\n")
            log_handle.flush()
            completed = subprocess.run([str(item.mmseqs_script)], stdout=log_handle, stderr=subprocess.STDOUT, check=False)
            if completed.returncode != 0:
                raise RuntimeError(f"within-clade MMseqs failed for {item.name}; see {item.log_path}")
            log(f"[tree_partition] clade {item.name}: within-clade MMseqs complete in {format_duration(time.perf_counter() - mmseqs_start)}")
        log(f"[tree_partition] clade {item.name}: orthomclx start")
        orthomclx_start = time.perf_counter()
        log_handle.write(shlex.join(item.command) + "\n")
        log_handle.flush()
        completed = subprocess.run(item.command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
    if completed.returncode != 0:
        raise RuntimeError(f"orthomclx failed for {item.name}; see {item.log_path}")
    log(f"[tree_partition] clade {item.name}: orthomclx complete in {format_duration(time.perf_counter() - orthomclx_start)}")
    return item.name, time.perf_counter() - start


def write_command_script(path: Path, commands: list[CladeCommand]) -> None:
    with path.open("w") as handle:
        handle.write("#!/usr/bin/env bash\n")
        handle.write("set -euo pipefail\n\n")
        for item in commands:
            handle.write(f"mkdir -p {shlex.quote(str(item.log_path.parent))}\n")
            if item.mmseqs_script is not None:
                handle.write(f"{shlex.quote(str(item.mmseqs_script))} > {shlex.quote(str(item.log_path))} 2>&1\n")
                handle.write(f"{shlex.join(item.command)} >> {shlex.quote(str(item.log_path))} 2>&1\n\n")
                continue
            handle.write(f"{shlex.join(item.command)} > {shlex.quote(str(item.log_path))} 2>&1\n\n")
    path.chmod(0o755)


def prepare_mmseqs_clade_searches(config: CladeRunConfig) -> None:
    clades = read_clade_manifest(config.clades_dir / "clades.tsv")
    for clade in clades:
        run_dir = config.out_dir / clade.name
        run_dir.mkdir(parents=True, exist_ok=True)
        combined_fasta = run_dir / "within_clade.faa"
        query_fasta_dir = run_dir / "query_fastas"
        blast_path = run_dir / "within_clade_mmseqs.tsv"
        species_list = run_dir / "species.txt"
        write_clade_fasta(config.fasta_dir, clade.species, combined_fasta, query_fasta_dir)
        species_list.write_text("".join(f"{species_name}\n" for species_name in clade.species))
        write_mmseqs_script(
            run_dir / "run_mmseqs.sh",
            config.mmseqs_binary,
            combined_fasta,
            species_list,
            query_fasta_dir,
            blast_path,
            config.threads,
            config.mmseqs_sensitivity,
            config.mmseqs_evalue,
            config.mmseqs_max_seqs,
            config.mmseqs_num_shards,
            config.mmseqs_shard_jobs,
            config.mmseqs_threads_per_job,
        )


def write_clade_fasta(fasta_dir: Path, species: list[str], out_path: Path, per_species_dir: Path | None = None) -> None:
    if per_species_dir is not None:
        per_species_dir.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as handle:
        for species_name in species:
            fasta_path = resolve_species_fasta(fasta_dir, species_name)
            species_handle = None
            if per_species_dir is not None:
                species_handle = (per_species_dir / f"{species_name}.faa").open("w")
            for record in read_fasta_records(fasta_path):
                token = record.header.split()[0]
                protein_id = token.rsplit("|", 1)[-1] if "|" in token else token
                header = f"{species_name}|{protein_id}"
                write_fasta_record(handle, header, record.sequence)
                if species_handle is not None:
                    write_fasta_record(species_handle, header, record.sequence)
            if species_handle is not None:
                species_handle.close()


def write_mmseqs_script(
    path: Path,
    mmseqs_binary: str,
    target_fasta: Path,
    species_list: Path,
    query_fasta_dir: Path,
    blast_path: Path,
    jobs: int,
    sensitivity: float,
    evalue: str,
    max_seqs: int,
    num_shards: int,
    shard_jobs: int,
    threads_per_job: int,
) -> None:
    scripts_dir = Path(__file__).resolve().parents[2] / "scripts"
    make_shards = scripts_dir / "make_query_shards.py"
    run_shards = scripts_dir / "run_mmseqs_shards.py"
    target_db = path.parent / "mmseqs_target_db"
    shard_dir = path.parent / "query_shards"
    shard_metadata = path.parent / "query_shards.tsv"
    shard_results = path.parent / "shard_results"
    with path.open("w") as handle:
        handle.write("#!/usr/bin/env bash\n")
        handle.write("set -euo pipefail\n")
        handle.write(
            "tmp_root=\"${ORTHOMCLX_TMP_ROOT:-${SLURM_TMPDIR:-/tmp/${USER:-orthomclx}/orthomclx_${SLURM_JOB_ID:-manual}}}\"\n"
            "mkdir -p \"$tmp_root\"\n"
            "force_args=()\n"
            "if [ \"${MMSEQS_SHARD_FORCE:-0}\" = \"1\" ]; then\n"
            f"  rm -rf {shlex.quote(str(shard_results))} {shlex.quote(str(blast_path))} "
            "\"$tmp_root\"/orthomclx_mmseqs_*\n"
            "  force_args=(--force)\n"
            "fi\n"
        )
        handle.write(
            f"python3 {shlex.quote(str(make_shards))} "
            f"--species {shlex.quote(str(species_list))} "
            f"--fasta-dir {shlex.quote(str(query_fasta_dir))} "
            f"--out-dir {shlex.quote(str(shard_dir))} "
            f"--num-shards {max(1, num_shards)} "
            f"--metadata {shlex.quote(str(shard_metadata))}\n"
        )
        handle.write(
            f"python3 {shlex.quote(str(run_shards))} "
            f"--shard-dir {shlex.quote(str(shard_dir))} "
            f"--target-fasta {shlex.quote(str(target_fasta))} "
            f"--target-db {shlex.quote(str(target_db))} "
            f"--out-dir {shlex.quote(str(shard_results))} "
            f"--merged-output {shlex.quote(str(blast_path))} "
            f"--sensitivity {sensitivity} "
            f"--evalue {shlex.quote(str(evalue))} "
            f"--max-seqs {max(1, max_seqs)} "
            f"--threads-per-job {max(1, threads_per_job)} "
            f"--jobs {max(1, shard_jobs)} "
            f"--mmseqs-binary {shlex.quote(mmseqs_binary)} "
            "--tmp-root \"$tmp_root\" "
            "\"${force_args[@]}\"\n"
        )
    path.chmod(0o755)
