from __future__ import annotations

import time
from pathlib import Path
from typing import Optional

from orthomcl.compat import dataclass

from orthomcl.groups import mcl_to_groups_file
from orthomcl.indexed_pairs import IndexedPairsSummary, run_indexed_pairs
from orthomcl.mcl import MclRunConfig, run_mcl
from orthomcl.parse_blast_compiled import parse_blast_to_compiled


def format_duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.2f}s"
    minutes, remaining_seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m {remaining_seconds:.2f}s"
    hours, remaining_minutes = divmod(minutes, 60)
    return f"{int(hours)}h {int(remaining_minutes)}m {remaining_seconds:.2f}s"


def path_has_content(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def compiled_outputs_complete(compiled_dir: Path) -> bool:
    return all(
        path_has_content(compiled_dir / name)
        for name in ("similarities.bin", "proteins.tsv", "taxa.tsv")
    )


@dataclass(slots=True)
class RunConfig:
    blast_file: Path
    fasta_dir: Path
    out_dir: Path
    percent_match_cutoff: float
    evalue_exp_cutoff: int
    species_list: Optional[Path] = None
    threads: int = 1
    mcl_output: Optional[Path] = None
    run_mcl: bool = False
    mcl_binary: str = "mcl"
    mcxload_binary: str = "mcxload"
    mcl_inflation: float = 1.5
    mcl_threads: Optional[int] = None
    mcl_scheme: Optional[int] = None
    mcl_resource: Optional[int] = None
    groups_prefix: str = "OG"
    start_group_id: int = 1000


def run_pipeline(config: RunConfig) -> None:
    total_start = time.perf_counter()
    config.out_dir.mkdir(parents=True, exist_ok=True)

    compiled_dir = config.out_dir / "compiled"
    step_start = time.perf_counter()
    if compiled_outputs_complete(compiled_dir):
        print(f"[orthomclx] reusing compiled similarities from {compiled_dir}")
    else:
        parse_blast_to_compiled(
            config.blast_file,
            config.fasta_dir,
            compiled_dir,
            threads=config.threads,
            species_list=config.species_list,
            index_mode="ortholog" if config.run_mcl else "full",
        )
        print(f"[orthomclx] compiled similarities written to {compiled_dir}")
        print(f"[orthomclx] parse/compile stage finished in {format_duration(time.perf_counter() - step_start)}")
    step_start = time.perf_counter()
    summary = run_indexed_pairs(
        compiled_dir,
        config.out_dir,
        config.percent_match_cutoff,
        config.evalue_exp_cutoff,
        threads=config.threads,
        write_mcl_input=not config.run_mcl,
        numeric_mcl_input=config.run_mcl,
        write_rbh_output=not config.run_mcl,
    )
    print(f"[orthomclx] indexed pairs stage finished in {format_duration(time.perf_counter() - step_start)}")

    generated_mcl_output = config.out_dir / "mclOutput" if config.run_mcl else None
    if generated_mcl_output is not None:
        step_start = time.perf_counter()
        mcl_threads = config.mcl_threads if config.mcl_threads is not None else config.threads
        run_mcl(
            MclRunConfig(
                input_path=config.out_dir / "mclInput",
                input_parts=summary.mcl_input_parts,
                output_path=generated_mcl_output,
                inflation=config.mcl_inflation,
                threads=mcl_threads,
                binary=config.mcl_binary,
                mcxload_binary=config.mcxload_binary,
                scheme=config.mcl_scheme,
                resource=config.mcl_resource,
                numeric_input=summary.mcl_input_is_numeric,
                tab_path=summary.mcl_tab_path,
                numeric_domain_size=summary.mcl_numeric_domain_size,
            )
        )
        print(f"[orthomclx] mcl stage finished in {format_duration(time.perf_counter() - step_start)}")

    groups_input = generated_mcl_output or config.mcl_output
    if groups_input is not None:
        step_start = time.perf_counter()
        groups_path = config.out_dir / "groups.txt"
        if path_has_content(groups_path):
            print(f"[orthomclx] reusing groups from {groups_path}")
        else:
            mcl_to_groups_file(
                groups_input,
                groups_path,
                config.groups_prefix,
                config.start_group_id,
            )
            print(f"[orthomclx] groups stage finished in {format_duration(time.perf_counter() - step_start)}")

    print(f"[orthomclx] finished orthomclx in {format_duration(time.perf_counter() - total_start)}")


@dataclass(slots=True)
class IntegratedRunConfig:
    blast_file: Path
    fasta_dir: Path
    out_dir: Path
    percent_match_cutoff: float
    evalue_exp_cutoff: int
    species_list: Optional[Path] = None
    threads: int = 1
    mcl_output: Optional[Path] = None
    run_mcl: bool = False
    mcl_binary: str = "mcl"
    mcxload_binary: str = "mcxload"
    mcl_inflation: float = 1.5
    mcl_threads: Optional[int] = None
    mcl_scheme: Optional[int] = None
    mcl_resource: Optional[int] = None
    groups_prefix: str = "OG"
    start_group_id: int = 1000


def run_integrated_pipeline(config: IntegratedRunConfig) -> IndexedPairsSummary:
    total_start = time.perf_counter()
    config.out_dir.mkdir(parents=True, exist_ok=True)

    compiled_dir = config.out_dir / "compiled"
    step_start = time.perf_counter()
    if compiled_outputs_complete(compiled_dir):
        print(f"[orthomclx] reusing compiled similarities from {compiled_dir}")
    else:
        parse_blast_to_compiled(
            config.blast_file,
            config.fasta_dir,
            compiled_dir,
            threads=config.threads,
            species_list=config.species_list,
            index_mode="ortholog" if config.run_mcl else "full",
        )
        print(f"[orthomclx] compiled similarities written to {compiled_dir}")
        print(f"[orthomclx] parse/compile stage finished in {format_duration(time.perf_counter() - step_start)}")

    step_start = time.perf_counter()
    summary = run_indexed_pairs(
        compiled_dir,
        config.out_dir,
        config.percent_match_cutoff,
        config.evalue_exp_cutoff,
        threads=config.threads,
        write_mcl_input=not config.run_mcl,
        numeric_mcl_input=config.run_mcl,
        write_rbh_output=not config.run_mcl,
    )
    print(f"[orthomclx] indexed pairs stage finished in {format_duration(time.perf_counter() - step_start)}")

    generated_mcl_output = config.out_dir / "mclOutput" if config.run_mcl else None
    if generated_mcl_output is not None:
        step_start = time.perf_counter()
        mcl_threads = config.mcl_threads if config.mcl_threads is not None else config.threads
        run_mcl(
            MclRunConfig(
                input_path=config.out_dir / "mclInput",
                input_parts=summary.mcl_input_parts,
                output_path=generated_mcl_output,
                inflation=config.mcl_inflation,
                threads=mcl_threads,
                binary=config.mcl_binary,
                mcxload_binary=config.mcxload_binary,
                scheme=config.mcl_scheme,
                resource=config.mcl_resource,
                numeric_input=summary.mcl_input_is_numeric,
                tab_path=summary.mcl_tab_path,
                numeric_domain_size=summary.mcl_numeric_domain_size,
            )
        )
        print(f"[orthomclx] mcl stage finished in {format_duration(time.perf_counter() - step_start)}")

    groups_input = generated_mcl_output or config.mcl_output
    if groups_input is not None:
        step_start = time.perf_counter()
        groups_path = config.out_dir / "groups.txt"
        if path_has_content(groups_path):
            print(f"[orthomclx] reusing groups from {groups_path}")
        else:
            mcl_to_groups_file(
                groups_input,
                groups_path,
                config.groups_prefix,
                config.start_group_id,
            )
            print(f"[orthomclx] groups stage finished in {format_duration(time.perf_counter() - step_start)}")
    print(f"[orthomclx] finished orthomclx in {format_duration(time.perf_counter() - total_start)}")
    return summary
