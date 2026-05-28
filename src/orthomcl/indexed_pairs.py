from __future__ import annotations

import concurrent.futures
import os
import subprocess
import time
from pathlib import Path
from typing import List, Optional, Union

from orthomcl.compat import dataclass
from orthomcl.evalue import parse_evalue_cutoff
from orthomcl.process_monitor import run_monitored
from orthomcl.similarity_indexes import build_similarity_indexes


@dataclass(slots=True)
class IndexedPairsSummary:
    ortholog_count: int
    inparalog_count: int
    coortholog_count: int
    rbh_count: int
    mcl_count: int
    out_dir: Path
    mcl_input_parts: list[Path]
    mcl_input_path: Optional[Path] = None
    mcl_tab_path: Optional[Path] = None
    mcl_input_is_numeric: bool = False
    mcl_numeric_domain_size: Optional[int] = None


def threaded_env(threads: int, *, numeric_output: bool = False, skip_rbh_output: bool = False) -> dict[str, str]:
    env = dict(os.environ)
    thread_count = str(max(1, threads))
    env["ORTHOMCLX_THREADS"] = thread_count
    env["OMP_NUM_THREADS"] = thread_count
    if numeric_output:
        env["ORTHOMCLX_NUMERIC_OUTPUT"] = "1"
    if skip_rbh_output:
        env["ORTHOMCLX_SKIP_RBH_OUTPUT"] = "1"
    env.setdefault("OMP_PROC_BIND", "true")
    env.setdefault("OMP_PLACES", "cores")
    return env


def format_duration(seconds: float) -> str:
    return f"{seconds:.2f}s"


def ensure_binary(root: Path, binary_name: str, make_target: str) -> Path:
    binary = root / "build" / binary_name
    source = root / "src" / "c" / f"{binary_name}.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", make_target], cwd=root, check=True)
    return binary


def path_has_content(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def path_is_file(path: Path) -> bool:
    return path.exists() and path.is_file()


def stage_outputs_complete(paths: list[Path]) -> bool:
    return all(path_is_file(path) for path in paths)


def run_indexed_pairs(
    compiled_dir: Union[str, Path],
    out_dir: Union[str, Path],
    percent_match_cutoff: float,
    evalue_cutoff: float,
    threads: int = 1,
    write_mcl_input: bool = True,
    numeric_mcl_input: bool = False,
    write_rbh_output: bool = True,
) -> IndexedPairsSummary:
    compiled_dir = Path(compiled_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    use_streamed_mcl_mode = numeric_mcl_input and not write_rbh_output
    root = Path(__file__).resolve().parents[2]
    orth_bin = ensure_binary(root, "indexed_orthologs", "build-indexed-orthologs")
    inpara_bin = ensure_binary(root, "indexed_inparalogs", "build-indexed-inparalogs")
    co_bin = ensure_binary(root, "indexed_coorthologs", "build-indexed-coorthologs")
    cat_bin = ensure_binary(root, "orthomclx_cat_edges", "build-cat-edges")
    tab_bin = ensure_binary(root, "orthomclx_write_mcl_tab", "build-write-mcl-tab") if numeric_mcl_input else None

    stage_dir = out_dir / "indexed_stages"
    stage_dir.mkdir(parents=True, exist_ok=True)
    pair_dir = out_dir / ("mcl_parts" if numeric_mcl_input else "pairs")
    orthologs_file = pair_dir / ("orthologs.123" if numeric_mcl_input else "orthologs.txt")
    inparalogs_file = pair_dir / ("inparalogs.123" if numeric_mcl_input else "inparalogs.txt")
    coorthologs_file = pair_dir / ("coorthologs.123" if numeric_mcl_input else "coorthologs.txt")
    mcl_tab_path = pair_dir / "proteins.mcl.tab" if numeric_mcl_input else None
    cutoff_mant, cutoff_exp = parse_evalue_cutoff(evalue_cutoff)
    ortholog_stage_dir = stage_dir / "orthologs"
    inparalog_stage_dir = stage_dir / "inparalogs"
    coortholog_stage_dir = stage_dir / "coorthologs"
    ortholog_summary = ortholog_stage_dir / "orthologs.indexed.summary.tsv"
    inparalog_summary = inparalog_stage_dir / "inparalogs.indexed.summary.tsv"
    coortholog_summary = coortholog_stage_dir / "coorthologs.indexed.summary.tsv"
    orthologs_graph = ortholog_stage_dir / "orthologs.indexed.graph.bin"
    inparalogs_graph = inparalog_stage_dir / "inparalogs.indexed.graph.bin"
    rbh_file = out_dir / "pairs" / "rbh_1to1.txt"
    ortholog_done = (
        stage_outputs_complete([orthologs_file, orthologs_graph])
        and path_has_content(ortholog_summary)
    )
    if write_rbh_output:
        ortholog_done = ortholog_done and path_is_file(rbh_file)
    inparalog_done = (
        stage_outputs_complete([inparalogs_file, inparalogs_graph])
        and path_has_content(inparalog_summary)
    )
    coortholog_done = path_is_file(coorthologs_file) and path_has_content(coortholog_summary)
    overlap_full_index = (
        use_streamed_mcl_mode
        and bool(os.environ.get("ORTHOMCLX_OVERLAP_FULL_INDEX"))
        and not inparalog_done
    )
    full_index_executor: Optional[concurrent.futures.ThreadPoolExecutor] = None
    full_index_future: Optional[concurrent.futures.Future[None]] = None

    stage_start = time.perf_counter()
    if ortholog_done:
        print(f"[orthomclx] reusing orthologs from {orthologs_file}")
    else:
        build_similarity_indexes(
            compiled_dir,
            required=True,
            threads=threads,
            mode="ortholog" if use_streamed_mcl_mode else "full",
        )
        if overlap_full_index:
            print("[orthomclx] starting full reusable similarity indexes in background")
            full_index_executor = concurrent.futures.ThreadPoolExecutor(max_workers=1)
            full_index_future = full_index_executor.submit(
                build_similarity_indexes,
                compiled_dir,
                required=True,
                threads=threads,
                mode="full",
            )
        print(f"[orthomclx] building orthologs (threads={threads}, pcut={percent_match_cutoff}, ecut={evalue_cutoff})")
        orthologs_raw = run_threaded_ortholog_stage(
            binary=orth_bin,
            base_args=[
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
            ],
            out_dir=ortholog_stage_dir,
            percent_match_cutoff=percent_match_cutoff,
            cutoff_mant=cutoff_mant,
            cutoff_exp=cutoff_exp,
            threads=threads,
            numeric_output=numeric_mcl_input,
            skip_rbh_output=not write_rbh_output,
        )
        move_file_into_place(orthologs_raw, orthologs_file)
    ortholog_count = read_summary_count(
        ortholog_summary,
        "ortholog_edges",
        fallback_path=orthologs_file,
    )
    protein_count = read_summary_count(
        ortholog_summary,
        "proteins",
        fallback_path=compiled_dir / "proteins.tsv",
    )
    print(f"[orthomclx] orthologs complete: {ortholog_count} edges in {format_duration(time.perf_counter() - stage_start)}")

    stage_start = time.perf_counter()
    if inparalog_done:
        print(f"[orthomclx] reusing inparalogs from {inparalogs_file}")
    else:
        if full_index_future is not None:
            print("[orthomclx] waiting for background full reusable similarity indexes")
            try:
                full_index_future.result()
            finally:
                if full_index_executor is not None:
                    full_index_executor.shutdown(wait=True)
                    full_index_executor = None
            print("[orthomclx] background full reusable similarity indexes complete")
        else:
            build_similarity_indexes(compiled_dir, required=True, threads=threads, mode="full")
        print(f"[orthomclx] building inparalogs (threads={threads})")
        inparalogs_raw = run_threaded_inparalog_stage(
            binary=inpara_bin,
            base_args=[
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
            ],
            orthologs_file=orthologs_graph,
            out_dir=inparalog_stage_dir,
            percent_match_cutoff=percent_match_cutoff,
            cutoff_mant=cutoff_mant,
            cutoff_exp=cutoff_exp,
            threads=threads,
            numeric_output=numeric_mcl_input,
        )
        move_file_into_place(inparalogs_raw, inparalogs_file)
    inparalog_count = read_summary_count(
        inparalog_summary,
        "inparalog_edges",
        fallback_path=inparalogs_file,
    )
    print(f"[orthomclx] inparalogs complete: {inparalog_count} edges in {format_duration(time.perf_counter() - stage_start)}")

    stage_start = time.perf_counter()
    if coortholog_done:
        print(f"[orthomclx] reusing coorthologs from {coorthologs_file}")
    else:
        build_similarity_indexes(compiled_dir, required=True, threads=threads, mode="full")
        print(f"[orthomclx] building coorthologs (threads={threads})")
        coorthologs_raw = run_threaded_coortholog_stage(
            binary=co_bin,
            base_args=[
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
            ],
            orthologs_file=orthologs_graph,
            inparalogs_file=inparalogs_graph,
            out_dir=coortholog_stage_dir,
            percent_match_cutoff=percent_match_cutoff,
            cutoff_mant=cutoff_mant,
            cutoff_exp=cutoff_exp,
            threads=threads,
            numeric_output=numeric_mcl_input,
        )
        move_file_into_place(coorthologs_raw, coorthologs_file)
    coortholog_count = read_summary_count(
        coortholog_summary,
        "coortholog_edges",
        fallback_path=coorthologs_file,
    )
    print(f"[orthomclx] coorthologs complete: {coortholog_count} edges in {format_duration(time.perf_counter() - stage_start)}")

    print(f"[orthomclx] collecting strict 1:1 RBH from ortholog stage")
    stage_start = time.perf_counter()
    if write_rbh_output:
        if path_has_content(rbh_file):
            print(f"[orthomclx] reusing strict 1:1 RBH from {rbh_file}")
        else:
            move_file_into_place(ortholog_stage_dir / "rbh_1to1.txt", rbh_file)
    else:
        print("[orthomclx] strict 1:1 RBH output skipped for streamed MCL mode")
    rbh_count = read_summary_count(
        ortholog_summary,
        "rbh_pairs",
        fallback_path=rbh_file,
    )
    print(f"[orthomclx] rbh_1to1 complete: {rbh_count} pairs in {format_duration(time.perf_counter() - stage_start)}")

    mcl_input_parts = [orthologs_file, inparalogs_file, coorthologs_file]
    mcl_count = ortholog_count + inparalog_count + coortholog_count
    mcl_input_path = out_dir / "mclInput"
    if write_mcl_input:
        stage_start = time.perf_counter()
        if path_has_content(mcl_input_path):
            print(f"[orthomclx] reusing mclInput from {mcl_input_path}")
        else:
            concatenate_edge_files(cat_bin, mcl_input_path, mcl_input_parts)
            print(f"[orthomclx] mclInput written: {mcl_count} weighted edges in {format_duration(time.perf_counter() - stage_start)}")
    else:
        print(f"[orthomclx] mclInput will be streamed from {len(mcl_input_parts)} edge parts ({mcl_count} weighted edges)")
    if numeric_mcl_input:
        assert tab_bin is not None
        assert mcl_tab_path is not None
        stage_start = time.perf_counter()
        if path_has_content(mcl_tab_path):
            print(f"[orthomclx] reusing numeric MCL tab from {mcl_tab_path}")
        else:
            write_numeric_mcl_tab(tab_bin, compiled_dir / "proteins.tsv", mcl_tab_path)
            print(f"[orthomclx] numeric MCL tab written: {protein_count} proteins in {format_duration(time.perf_counter() - stage_start)}")
    return IndexedPairsSummary(
        ortholog_count=ortholog_count,
        inparalog_count=inparalog_count,
        coortholog_count=coortholog_count,
        rbh_count=rbh_count,
        mcl_count=mcl_count,
        out_dir=out_dir,
        mcl_input_parts=mcl_input_parts,
        mcl_input_path=mcl_input_path if write_mcl_input else None,
        mcl_tab_path=mcl_tab_path,
        mcl_input_is_numeric=numeric_mcl_input,
        mcl_numeric_domain_size=protein_count if numeric_mcl_input else None,
    )


def run_threaded_ortholog_stage(
    *,
    binary: Path,
    base_args: List[str],
    out_dir: Path,
    percent_match_cutoff: float,
    cutoff_mant: float,
    cutoff_exp: int,
    threads: int,
    numeric_output: bool = False,
    skip_rbh_output: bool = False,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = (
        [str(binary)]
        + base_args
        + [str(out_dir), str(percent_match_cutoff), str(cutoff_mant), str(cutoff_exp)]
    )
    env = threaded_env(threads, numeric_output=numeric_output, skip_rbh_output=skip_rbh_output)
    run_monitored(cmd, check=True, env=env, label="indexed_orthologs")
    return out_dir / "orthologs.indexed.txt"


def run_threaded_inparalog_stage(
    *,
    binary: Path,
    base_args: List[str],
    orthologs_file: Path,
    out_dir: Path,
    percent_match_cutoff: float,
    cutoff_mant: float,
    cutoff_exp: int,
    threads: int,
    numeric_output: bool = False,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = (
        [str(binary)]
        + base_args
        + [str(orthologs_file), str(out_dir), str(percent_match_cutoff), str(cutoff_mant), str(cutoff_exp)]
    )
    env = threaded_env(threads, numeric_output=numeric_output)
    run_monitored(cmd, check=True, env=env, label="indexed_inparalogs")
    return out_dir / "inparalogs.indexed.txt"


def run_threaded_coortholog_stage(
    *,
    binary: Path,
    base_args: List[str],
    orthologs_file: Path,
    inparalogs_file: Path,
    out_dir: Path,
    percent_match_cutoff: float,
    cutoff_mant: float,
    cutoff_exp: int,
    threads: int,
    numeric_output: bool = False,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = (
        [str(binary)]
        + base_args
        + [str(orthologs_file), str(inparalogs_file), str(out_dir), str(percent_match_cutoff), str(cutoff_mant), str(cutoff_exp)]
    )
    env = threaded_env(threads, numeric_output=numeric_output)
    run_monitored(cmd, check=True, env=env, label="indexed_coorthologs")
    return out_dir / "coorthologs.indexed.txt"


def move_file_into_place(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    source.replace(target)


def read_summary_count(summary_path: Path, key: str, fallback_path: Path) -> int:
    try:
        with summary_path.open("r", encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) == 2 and fields[0] == key:
                    return int(fields[1])
    except FileNotFoundError:
        pass
    return count_lines(fallback_path)


def count_lines(path: Path) -> int:
    count = 0
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(8 * 1024 * 1024)
            if not chunk:
                break
            count += chunk.count(b"\n")
    return count


def concatenate_edge_files(binary: Path, target: Path, sources: list[Path]) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(binary), "-o", str(target), *[str(source) for source in sources]], check=True)


def write_numeric_mcl_tab(binary: Path, source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(binary), str(source), str(target)], check=True)
