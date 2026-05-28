from __future__ import annotations

import concurrent.futures
import os
import subprocess
import time
from pathlib import Path
from typing import Iterable, Optional, Union

from orthomcl.compile_similarities import CompiledSimilaritySummary, RECORD_STRUCT
from orthomcl.similarity_indexes import build_similarity_indexes


def ensure_c_blast_compiler_built() -> Path:
    root = Path(__file__).resolve().parents[2]
    binary = root / "build" / "parse_blast_compiled"
    source = root / "src" / "c" / "parse_blast_compiled.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", "build-parse-blast-compiled"], cwd=root, check=True)
    return binary


def format_duration(seconds: float) -> str:
    return f"{seconds:.2f}s"


def iter_blast_inputs(path: Path) -> list[Path]:
    if path.is_file():
        return [path]
    if not path.is_dir():
        raise FileNotFoundError(f"BLAST input '{path}' does not exist")
    return sorted(
        entry
        for entry in path.iterdir()
        if entry.is_file() and not entry.name.startswith(".")
    )


def read_species_list(path: Path) -> list[str]:
    species: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            species.append(line)
    if not species:
        raise ValueError(f"Species list '{path}' is empty")
    return species


def resolve_species_blast_file(blast_dir: Path, species_name: str) -> Path:
    candidates = [
        blast_dir / species_name,
        blast_dir / f"{species_name}.tbl",
        blast_dir / f"{species_name}.tsv",
        blast_dir / f"{species_name}.txt",
        blast_dir / f"{species_name}.blast",
        blast_dir / f"{species_name}.blastp.tbl",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    matches = sorted(
        entry
        for entry in blast_dir.iterdir()
        if entry.is_file()
        and not entry.name.startswith(".")
        and (entry.stem == species_name or entry.name.startswith(f"{species_name}."))
    )
    if len(matches) == 1:
        return matches[0]
    if not matches:
        raise FileNotFoundError(
            f"Could not find a BLAST file for species '{species_name}' in '{blast_dir}'"
        )
    raise RuntimeError(
        f"Found multiple BLAST files for species '{species_name}' in '{blast_dir}': "
        + ", ".join(match.name for match in matches)
    )


def merge_binary_shards(binary: Path, shard_dirs: Iterable[Path], out_dir: Path, catalog_dir: Path) -> None:
    shard_dirs = list(shard_dirs)
    if not shard_dirs:
        raise ValueError("No shard directories to merge")
    subprocess.run(
        [str(binary), "--merge-shards", str(catalog_dir), str(out_dir)]
        + [str(shard_dir) for shard_dir in shard_dirs],
        check=True,
    )


def build_fasta_catalog(
    binary: Path,
    fasta_dir: Path,
    catalog_dir: Path,
    species_list: Optional[Path] = None,
) -> float:
    start = time.perf_counter()
    catalog_dir.mkdir(parents=True, exist_ok=True)
    cmd = [str(binary), "--build-fasta-catalog", str(fasta_dir), str(catalog_dir)]
    if species_list is not None:
        cmd.append(str(species_list))
    subprocess.run(cmd, check=True)
    return time.perf_counter() - start


def run_parser_shard(
    binary: Path,
    blast_path: Path,
    catalog_dir: Path,
    out_dir: Path,
    species_name: str,
    skip_missing: bool,
) -> float:
    start = time.perf_counter()
    env = dict(os.environ)
    if skip_missing:
        env["ORTHOMCLX_SKIP_MISSING_BLAST_PROTEINS"] = "1"
    subprocess.run([str(binary), str(blast_path), str(catalog_dir), str(out_dir)], check=True, env=env)
    return time.perf_counter() - start


def parse_blast_to_compiled(
    blast_path: Union[str, Path],
    fasta_dir: Union[str, Path],
    out_dir: Union[str, Path],
    threads: int = 1,
    species_list: Optional[Union[str, Path]] = None,
    index_mode: str = "full",
) -> CompiledSimilaritySummary:
    binary = ensure_c_blast_compiler_built()
    blast_path = Path(blast_path)
    fasta_dir = Path(fasta_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if species_list is not None:
        species_list_path = Path(species_list)
        species_names = read_species_list(species_list_path)
    else:
        species_list_path = None
        species_names = None
    catalog_dir = out_dir / "fasta_catalog"
    if species_list_path is not None:
        print(f"[orthomclx] building FASTA catalog once from {fasta_dir} using species list {species_list_path}")
    else:
        print(f"[orthomclx] building FASTA catalog once from {fasta_dir}")
    catalog_seconds = build_fasta_catalog(binary, fasta_dir, catalog_dir, species_list_path)
    print(f"[orthomclx] FASTA catalog ready in {format_duration(catalog_seconds)}")
    if blast_path.is_dir() and species_names is not None:
        blast_inputs = [resolve_species_blast_file(blast_path, species_name) for species_name in species_names]
        shard_names = species_names
    else:
        blast_inputs = iter_blast_inputs(blast_path)
        shard_names = [blast_input.stem for blast_input in blast_inputs]
    parse_start = time.perf_counter()
    if len(blast_inputs) == 1:
        print(f"[orthomclx] parsing BLAST to compiled binary: {blast_inputs[0]}")
        env = dict(os.environ)
        if species_list_path is not None:
            env["ORTHOMCLX_SKIP_MISSING_BLAST_PROTEINS"] = "1"
        subprocess.run([str(binary), str(blast_inputs[0]), str(catalog_dir), str(out_dir)], check=True, env=env)
    else:
        worker_count = max(1, min(threads, len(blast_inputs)))
        shard_root = out_dir / "_blast_parts"
        shard_root.mkdir(parents=True, exist_ok=True)
        shard_dirs = [shard_root / f"part_{index:04d}" for index, _ in enumerate(blast_inputs, start=1)]
        print(
            f"[orthomclx] parsing {len(blast_inputs)} BLAST files to compiled binary shards "
            f"with {worker_count} parser workers"
        )
        with concurrent.futures.ThreadPoolExecutor(max_workers=worker_count) as executor:
            future_to_name = {}
            for blast_input, shard_dir, shard_name in zip(blast_inputs, shard_dirs, shard_names):
                print(f"[orthomclx] parser shard start: {shard_name} -> {blast_input}")
                future = executor.submit(
                    run_parser_shard,
                    binary,
                    blast_input,
                    catalog_dir,
                    shard_dir,
                    shard_name,
                    species_list_path is not None,
                )
                future_to_name[future] = (shard_name, blast_input)
            for future in concurrent.futures.as_completed(future_to_name):
                shard_name, blast_input = future_to_name[future]
                duration = future.result()
                print(
                    f"[orthomclx] parser shard complete: {shard_name} "
                    f"({blast_input.name}) in {format_duration(duration)}"
                )
        merge_start = time.perf_counter()
        print(f"[orthomclx] merging {len(shard_dirs)} compiled BLAST shards")
        merge_binary_shards(binary, shard_dirs, out_dir, catalog_dir)
        print(f"[orthomclx] merged BLAST shards in {format_duration(time.perf_counter() - merge_start)}")
    print(f"[orthomclx] BLAST parsing complete in {format_duration(time.perf_counter() - parse_start)}")

    index_start = time.perf_counter()
    build_similarity_indexes(out_dir, required=True, threads=threads, mode=index_mode)
    print(f"[orthomclx] reusable similarity indexes complete in {format_duration(time.perf_counter() - index_start)}")

    binary_path = out_dir / "similarities.bin"
    proteins_path = out_dir / "proteins.tsv"
    taxa_path = out_dir / "taxa.tsv"
    record_count = binary_path.stat().st_size // RECORD_STRUCT.size
    with proteins_path.open() as handle:
        protein_count = sum(1 for _ in handle)
    with taxa_path.open() as handle:
        taxon_count = sum(1 for _ in handle)
    return CompiledSimilaritySummary(
        record_count=record_count,
        protein_count=protein_count,
        taxon_count=taxon_count,
        binary_path=binary_path,
        proteins_path=proteins_path,
        taxa_path=taxa_path,
    )
