from __future__ import annotations

import os
import shlex
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from tree_partition.compat import dataclass
from tree_partition.fasta import read_fasta_records, write_fasta_record
from tree_partition.newick import leaf_names, parse_newick_file
from tree_partition.partition import read_clade_manifest
from tree_partition.species import resolve_species_fasta
from tree_partition.timing import format_duration


@dataclass(slots=True)
class CladeGroup:
    key: str
    clade: str
    name: str
    proteins: list[str]


@dataclass(slots=True)
class MergeConfig:
    clades_dir: Path
    clade_runs: Path
    fasta_dir: Path
    blast: Path | None
    compiled: Path | None
    out_dir: Path
    tree_path: Path | None
    merge_jobs: int
    dry_run: bool
    reps_per_group: int
    rep_strategy: str
    rep_iterations: int
    rep_candidate_limit: int
    rep_min_distance: float
    min_group_size: int
    mmseqs_binary: str
    threads: int
    sensitivity: float
    evalue: str
    max_seqs: int
    min_query_cov: float
    min_target_cov: float
    min_bits: float
    reciprocal_best_ratio: float
    min_reciprocal_rep_hits: int
    edge_source: str
    edge_pident: float
    compiled_score_mode: str
    protein_pairs: Path | None
    ortholog_weight: float
    coortholog_weight: float
    inparalog_weight: float
    rbh_bonus: float
    support_normalization: str
    min_group_support: float
    run_mcl: bool
    mcl_binary: str
    mcxload_binary: str
    mcl_inflation: float
    mcl_threads: int | None
    group_prefix: str
    group_start: int


def merge_clade_groups(config: MergeConfig) -> None:
    start = time.perf_counter()
    config.out_dir.mkdir(parents=True, exist_ok=True)
    if config.tree_path is not None:
        merge_clade_groups_hierarchical(config)
        print(f"[tree_partition] merge stage finished in {format_duration(time.perf_counter() - start)}")
        return

    groups = load_all_clade_groups(config.clades_dir, config.clade_runs, config.min_group_size)
    print(f"[tree_partition] loaded {len(groups)} clade groups in {format_duration(time.perf_counter() - start)}")

    merge_group_sets(config, groups, config.out_dir, output_prefix=config.group_prefix, output_start=config.group_start)

    print(f"[tree_partition] merge stage finished in {format_duration(time.perf_counter() - start)}")


def merge_clade_groups_hierarchical(config: MergeConfig) -> None:
    if not config.run_mcl:
        raise ValueError("Hierarchical merge requires --run-mcl so each round can produce merged groups for the next round")

    clade_order = order_clades_by_tree(config.clades_dir, config.tree_path)
    plan = build_hierarchical_merge_plan(clade_order)
    write_merge_plan(plan, config.out_dir / "hierarchical_merge_plan.tsv")
    if config.dry_run:
        print_merge_plan(plan, config.merge_jobs)
        print(f"[tree_partition] dry run only; merge plan written: {config.out_dir / 'hierarchical_merge_plan.tsv'}")
        return

    active: dict[str, list[CladeGroup]] = {}
    for clade_name in clade_order:
        groups_path = config.clade_runs / clade_name / "run" / "groups.txt"
        if not groups_path.exists():
            raise FileNotFoundError(f"Missing clade groups file: {groups_path}")
        active[clade_name] = read_groups_file(groups_path, clade_name, min_group_size=config.min_group_size)
    print(f"[tree_partition] hierarchical merge clade order: {', '.join(clade_order)}")

    round_index = 1
    current_names = clade_order
    while len(current_names) > 1:
        round_dir = config.out_dir / f"round_{round_index:02d}"
        round_dir.mkdir(parents=True, exist_ok=True)
        jobs: list[tuple[str, str, str, Path]] = []
        next_names: list[str] = []
        pair_index = 1
        index = 0
        while index < len(current_names):
            if index + 1 >= len(current_names):
                carry_name = current_names[index]
                next_names.append(carry_name)
                index += 1
                continue
            left = current_names[index]
            right = current_names[index + 1]
            merged_name = f"merge_r{round_index:02d}_{pair_index:03d}"
            jobs.append((merged_name, left, right, round_dir / merged_name))
            next_names.append(merged_name)
            pair_index += 1
            index += 2

        print(
            f"[tree_partition] merge round {round_index}: {len(jobs)} independent merge jobs, "
            f"{len(next_names)} branches after round"
        )
        with ThreadPoolExecutor(max_workers=max(1, config.merge_jobs)) as executor:
            futures = [
                executor.submit(
                    merge_one_hierarchical_job,
                    config,
                    merged_name,
                    active[left],
                    active[right],
                    out_dir,
                    round_index,
                    job_number,
                )
                for job_number, (merged_name, left, right, out_dir) in enumerate(jobs, start=1)
            ]
            for future in as_completed(futures):
                merged_name, groups, seconds = future.result()
                active[merged_name] = groups
                print(f"[tree_partition] merge job complete {merged_name}: {len(groups)} groups in {format_duration(seconds)}")

        for merged_name, left, right, _ in jobs:
            active.pop(left, None)
            active.pop(right, None)
        current_names = next_names
        round_index += 1

    final_name = current_names[0]
    final_groups = active[final_name]
    final_path = config.out_dir / "merged_groups.txt"
    write_groups_file(final_groups, final_path)
    print(f"[tree_partition] hierarchical merged protein groups written: {final_path}")


def build_hierarchical_merge_plan(clade_order: list[str]) -> list[list[tuple[str, str, str]]]:
    rounds: list[list[tuple[str, str, str]]] = []
    current_names = clade_order
    round_index = 1
    while len(current_names) > 1:
        jobs: list[tuple[str, str, str]] = []
        next_names: list[str] = []
        pair_index = 1
        index = 0
        while index < len(current_names):
            if index + 1 >= len(current_names):
                next_names.append(current_names[index])
                index += 1
                continue
            left = current_names[index]
            right = current_names[index + 1]
            merged_name = f"merge_r{round_index:02d}_{pair_index:03d}"
            jobs.append((merged_name, left, right))
            next_names.append(merged_name)
            pair_index += 1
            index += 2
        rounds.append(jobs)
        current_names = next_names
        round_index += 1
    return rounds


def write_merge_plan(plan: list[list[tuple[str, str, str]]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("round\tjob\tleft\tright\tmerged\n")
        for round_index, jobs in enumerate(plan, start=1):
            for job_index, (merged, left, right) in enumerate(jobs, start=1):
                handle.write(f"{round_index}\t{job_index}\t{left}\t{right}\t{merged}\n")


def print_merge_plan(plan: list[list[tuple[str, str, str]]], merge_jobs: int) -> None:
    for round_index, jobs in enumerate(plan, start=1):
        print(
            f"[tree_partition] planned merge round {round_index}: "
            f"{len(jobs)} jobs, up to {max(1, merge_jobs)} in parallel"
        )


def merge_one_hierarchical_job(
    config: MergeConfig,
    merged_name: str,
    left_groups: list[CladeGroup],
    right_groups: list[CladeGroup],
    out_dir: Path,
    round_index: int,
    job_number: int,
) -> tuple[str, list[CladeGroup], float]:
    start = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    groups = left_groups + right_groups
    output_prefix = f"R{round_index:02d}J{job_number:03d}_"
    output_path = merge_group_sets(config, groups, out_dir, output_prefix=output_prefix, output_start=1)
    merged_groups = read_groups_file(output_path, merged_name, min_group_size=1)
    return merged_name, merged_groups, time.perf_counter() - start


def order_clades_by_tree(clades_dir: Path, tree_path: Path) -> list[str]:
    clades = read_clade_manifest(clades_dir / "clades.tsv")
    species_to_clade: dict[str, str] = {}
    for clade in clades:
        for species in clade.species:
            species_to_clade[species] = clade.name
    root = parse_newick_file(tree_path)
    ordered: list[str] = []
    seen: set[str] = set()
    for species in leaf_names(root):
        clade = species_to_clade.get(species)
        if clade is None or clade in seen:
            continue
        ordered.append(clade)
        seen.add(clade)
    missing = [clade.name for clade in clades if clade.name not in seen]
    if missing:
        raise ValueError(f"Tree did not contain species for clades: {', '.join(missing)}")
    return ordered


def merge_group_sets(
    config: MergeConfig,
    groups: list[CladeGroup],
    out_dir: Path,
    output_prefix: str,
    output_start: int,
) -> Path:
    edges_path = out_dir / "group_merge_edges.abc"
    if (
        not write_group_edges_from_compiled(config, groups, out_dir, edges_path)
        and not write_group_edges_from_protein_pairs(config, groups, out_dir, edges_path)
        and not write_group_edges_from_blast(config, groups, out_dir, edges_path)
    ):
        reps_fasta = out_dir / "group_representatives.faa"
        if not write_group_representatives_indexed(config, groups, out_dir, reps_fasta):
            protein_to_sequence = load_needed_sequences(groups, config.fasta_dir)
            write_group_representatives(
                groups,
                protein_to_sequence,
                reps_fasta,
                config.reps_per_group,
                config.rep_strategy,
                config.rep_iterations,
                config.rep_candidate_limit,
                config.rep_min_distance,
            )

        hits_tsv = out_dir / "group_rep_hits.tsv"
        run_mmseqs_representative_search(config, reps_fasta, hits_tsv)
        write_group_edges(config, groups, hits_tsv, edges_path)

    if config.run_mcl:
        mcl_output = out_dir / "group_mcl_output.txt"
        run_mcl_graph(config, edges_path, mcl_output)
        merged_groups = out_dir / "merged_groups.txt"
        expand_mcl_groups(groups, mcl_output, merged_groups, output_prefix, output_start)
        print(f"[tree_partition] merged protein groups written: {merged_groups}")
        return merged_groups

    return edges_path


def write_group_edges_from_compiled(
    config: MergeConfig,
    groups: list[CladeGroup],
    out_dir: Path,
    edges_path: Path,
) -> bool:
    if config.edge_source not in {"auto", "compiled_weighted"}:
        return False
    if config.compiled is None:
        if config.edge_source == "compiled_weighted":
            raise ValueError("--edge-source compiled_weighted requires --compiled")
        return False
    reciprocal_cache = config.compiled / "reciprocal_edges.bin"
    required = [
        config.compiled / "similarities.bin",
        config.compiled / "proteins.tsv",
        config.compiled / "taxa.tsv",
    ]
    if not (config.compiled_score_mode == "reciprocal" and reciprocal_cache.exists()):
        required.extend(
            [
                config.compiled / "refs.query_taxon_best.bin",
                config.compiled / "groups.query_taxon_best.bin",
                config.compiled / "refs.query_subject.bin",
                config.compiled / "ranges.query_subject.bin",
            ]
        )
    missing = [path for path in required if not path.exists()]
    if missing:
        if config.edge_source == "compiled_weighted":
            raise FileNotFoundError("Missing compiled similarity index files: " + ", ".join(str(path) for path in missing))
        return False

    binary = ensure_compiled_group_edge_builder_built()
    groups_path = out_dir / "group_edge_input.tsv"
    diagnostics = out_dir / "group_edge_diagnostics.tsv"
    write_group_edge_input(groups, groups_path)
    command = [
        str(binary),
        str(groups_path),
        str(config.compiled),
        str(edges_path),
        str(config.evalue),
        str(config.edge_pident),
        config.support_normalization,
        str(config.min_group_support),
        config.compiled_score_mode,
        str(config.reciprocal_best_ratio),
        str(config.min_reciprocal_rep_hits),
        str(diagnostics),
    ]
    start = time.perf_counter()
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", str(max(1, config.threads)))
    env.setdefault("ORTHOMCLX_THREADS", str(max(1, config.threads)))
    subprocess.run(command, check=True, env=env)
    edge_count = count_nonempty_lines(edges_path)
    if edge_count == 0:
        message = (
            f"[tree_partition] compiled indexed group-edge builder wrote 0 edges for {out_dir}; "
            "falling back to representative MMseqs"
        )
        if config.edge_source == "compiled_weighted":
            raise RuntimeError(message + " because --edge-source compiled_weighted was requested")
        print(message)
        return False
    print(
        f"[tree_partition] wrote {edge_count} compiled-index weighted group edges to {edges_path} "
        f"in {format_duration(time.perf_counter() - start)}"
    )
    return True


def write_group_edges_from_protein_pairs(
    config: MergeConfig,
    groups: list[CladeGroup],
    out_dir: Path,
    edges_path: Path,
) -> bool:
    if config.edge_source != "protein":
        return False
    if config.protein_pairs is None:
        raise ValueError("--edge-source protein requires --protein-pairs")
    pairs_dir = config.protein_pairs
    orthologs = pairs_dir / "orthologs.txt"
    coorthologs = pairs_dir / "coorthologs.txt"
    inparalogs = pairs_dir / "inparalogs.txt"
    rbh = pairs_dir / "rbh_1to1.txt"
    missing = [path for path in (orthologs, coorthologs, inparalogs) if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing protein-pair files: " + ", ".join(str(path) for path in missing))

    binary = ensure_weighted_edge_accumulator_built()
    protein_to_group = out_dir / "protein_to_group.tsv"
    group_sizes = out_dir / "group_sizes.tsv"
    diagnostics = out_dir / "group_edge_diagnostics.tsv"
    write_protein_group_maps(groups, protein_to_group, group_sizes)
    command = [
        str(binary),
        "--protein-to-group",
        str(protein_to_group),
        "--group-sizes",
        str(group_sizes),
        "--orthologs",
        str(orthologs),
        "--coorthologs",
        str(coorthologs),
        "--inparalogs",
        str(inparalogs),
        "--out",
        str(edges_path),
        "--diagnostics",
        str(diagnostics),
        "--ortholog-weight",
        str(config.ortholog_weight),
        "--coortholog-weight",
        str(config.coortholog_weight),
        "--inparalog-weight",
        str(config.inparalog_weight),
        "--rbh-bonus",
        str(config.rbh_bonus),
        "--normalization",
        config.support_normalization,
        "--min-support",
        str(config.min_group_support),
    ]
    if rbh.exists():
        command.extend(["--rbh", str(rbh)])
    start = time.perf_counter()
    subprocess.run(command, check=True)
    edge_count = count_nonempty_lines(edges_path)
    if edge_count == 0:
        raise RuntimeError(f"weighted protein evidence accumulator wrote 0 group edges for {out_dir}")
    print(
        f"[tree_partition] wrote {edge_count} weighted protein-evidence group edges to {edges_path} "
        f"in {format_duration(time.perf_counter() - start)}"
    )
    return True


def write_protein_group_maps(groups: list[CladeGroup], protein_to_group: Path, group_sizes: Path) -> None:
    with protein_to_group.open("w") as p_handle, group_sizes.open("w") as g_handle:
        for group in groups:
            proteins = sorted(set(group.proteins))
            g_handle.write(f"{group.key}\t{len(proteins)}\t{group.clade}\n")
            for protein in proteins:
                p_handle.write(f"{protein}\t{group.key}\n")


def write_group_edges_from_blast(
    config: MergeConfig,
    groups: list[CladeGroup],
    out_dir: Path,
    edges_path: Path,
) -> bool:
    if config.edge_source in {"mmseqs", "protein"}:
        return False
    if config.blast is None:
        if config.edge_source == "blast":
            raise ValueError("--edge-source blast requires --blast")
        return False

    blast_inputs = resolve_merge_blast_inputs(config.blast, groups)
    if not blast_inputs:
        if config.edge_source == "blast":
            raise FileNotFoundError(f"No BLAST inputs found for merge from {config.blast}")
        return False

    binary = ensure_group_edge_builder_built()
    groups_path = out_dir / "group_edge_input.tsv"
    write_group_edge_input(groups, groups_path)
    command = [
        str(binary),
        str(groups_path),
        str(edges_path),
        str(config.reciprocal_best_ratio),
        str(config.min_reciprocal_rep_hits),
        str(config.min_bits),
        str(config.evalue),
        str(config.edge_pident),
    ] + [str(path) for path in blast_inputs]
    start = time.perf_counter()
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", str(max(1, config.threads)))
    env.setdefault("ORTHOMCLX_THREADS", str(max(1, config.threads)))
    subprocess.run(command, check=True, env=env)
    edge_count = count_nonempty_lines(edges_path)
    if edge_count == 0:
        message = (
            f"[tree_partition] direct BLAST group-edge builder wrote 0 edges for {out_dir}; "
            "falling back to representative MMseqs"
        )
        if config.edge_source == "blast":
            raise RuntimeError(message + " because --edge-source blast was requested")
        print(message)
        return False
    print(
        f"[tree_partition] wrote {edge_count} direct BLAST group edges from {len(blast_inputs)} tables to {edges_path} "
        f"in {format_duration(time.perf_counter() - start)}"
    )
    return True


def count_nonempty_lines(path: Path) -> int:
    with path.open() as handle:
        return sum(1 for line in handle if line.strip())


def write_group_edge_input(groups: list[CladeGroup], output_path: Path) -> None:
    with output_path.open("w") as handle:
        for group in groups:
            proteins = "\t".join(sorted(set(group.proteins)))
            handle.write(f"{group.key}\t{group.clade}\t{proteins}\n")


def resolve_merge_blast_inputs(blast: Path, groups: list[CladeGroup]) -> list[Path]:
    if blast.is_file():
        return [blast]
    if not blast.is_dir():
        raise FileNotFoundError(f"Missing BLAST input: {blast}")
    species = sorted({protein.split("|", 1)[0] for group in groups for protein in group.proteins})
    return [resolve_species_blast_file(blast, name) for name in species]


def resolve_species_blast_file(blast_dir: Path, species: str) -> Path:
    candidates = [
        blast_dir / species,
        blast_dir / f"{species}.tsv",
        blast_dir / f"{species}.m8",
        blast_dir / f"{species}.blast",
        blast_dir / f"{species}.blastp",
        blast_dir / f"{species}.txt",
        blast_dir / f"{species}.out",
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    matches = sorted(blast_dir.glob(f"{species}*"))
    files = [path for path in matches if path.is_file()]
    if files:
        return files[0]
    raise FileNotFoundError(f"Could not resolve BLAST table for species {species} in {blast_dir}")


def write_group_representatives_indexed(
    config: MergeConfig,
    groups: list[CladeGroup],
    out_dir: Path,
    reps_fasta: Path,
) -> bool:
    if config.rep_strategy != "kmer-diverse":
        return False
    compiled_dirs = discover_clade_compiled_dirs(config.clade_runs)
    if not compiled_dirs:
        return False
    binary = ensure_indexed_rep_selector_built()
    groups_path = out_dir / "representative_input_groups.txt"
    write_representative_input_groups(groups, groups_path)
    command = [
        str(binary),
        str(groups_path),
        str(config.fasta_dir),
        str(reps_fasta),
        str(config.reps_per_group),
        str(config.rep_candidate_limit),
        str(config.rep_min_distance),
    ] + [str(path) for path in compiled_dirs]
    start = time.perf_counter()
    subprocess.run(command, check=True)
    print(
        f"[tree_partition] wrote indexed score-diverse representatives for {len(groups)} groups to {reps_fasta} "
        f"in {format_duration(time.perf_counter() - start)}"
    )
    return True


def write_representative_input_groups(groups: list[CladeGroup], output_path: Path) -> None:
    with output_path.open("w") as handle:
        for group in groups:
            handle.write(f"{group.key}: {' '.join(sorted(set(group.proteins)))}\n")


def discover_clade_compiled_dirs(clade_runs: Path) -> list[Path]:
    if not clade_runs.exists():
        return []
    compiled_dirs: list[Path] = []
    for clade_dir in sorted(clade_runs.iterdir()):
        candidate = clade_dir / "run" / "compiled"
        if (
            candidate.is_dir()
            and (candidate / "similarities.bin").exists()
            and (candidate / "proteins.tsv").exists()
        ):
            compiled_dirs.append(candidate)
    return compiled_dirs


def ensure_indexed_rep_selector_built() -> Path:
    root = Path(__file__).resolve().parents[3]
    binary = root / "build" / "select_group_representatives"
    source = root / "src" / "c" / "select_group_representatives.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", "build-select-group-representatives"], cwd=root, check=True)
    return binary


def ensure_group_edge_builder_built() -> Path:
    root = Path(__file__).resolve().parents[3]
    binary = root / "build" / "build_group_edges_from_blast"
    source = root / "src" / "c" / "build_group_edges_from_blast.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", "build-group-edges-from-blast"], cwd=root, check=True)
    return binary


def ensure_compiled_group_edge_builder_built() -> Path:
    root = Path(__file__).resolve().parents[3]
    binary = root / "build" / "build_group_edges_from_compiled"
    if binary.exists():
        return binary
    raise FileNotFoundError(
        f"Missing compiled group-edge helper: {binary}. "
        "Run 'make build-group-edges-from-compiled' in the orthomclx folder before merge-clades."
    )


def ensure_weighted_edge_accumulator_built() -> Path:
    root = Path(__file__).resolve().parents[3]
    binary = root / "build" / "orthomclx_accumulate_edges"
    source = root / "src" / "c" / "orthomclx_accumulate_edges.c"
    if binary.exists() and source.exists() and binary.stat().st_mtime >= source.stat().st_mtime:
        return binary
    subprocess.run(["make", "build-orthomclx-accumulate-edges"], cwd=root, check=True)
    return binary


def load_all_clade_groups(clades_dir: Path, clade_runs: Path, min_group_size: int) -> list[CladeGroup]:
    clades = read_clade_manifest(clades_dir / "clades.tsv")
    groups: list[CladeGroup] = []
    for clade in clades:
        groups_path = clade_runs / clade.name / "run" / "groups.txt"
        if not groups_path.exists():
            raise FileNotFoundError(f"Missing clade groups file: {groups_path}")
        groups.extend(read_groups_file(groups_path, clade.name, min_group_size=min_group_size))
    return groups


def read_groups_file(path: Path, clade: str, min_group_size: int) -> list[CladeGroup]:
    groups: list[CladeGroup] = []
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if ":" not in line:
                raise ValueError(f"Expected 'GROUP: proteins...' format in {path}:{line_number}")
            name, members_text = line.split(":", 1)
            proteins = members_text.strip().split()
            if len(proteins) < min_group_size:
                continue
            key = sanitize_group_key(f"{clade}__{name.strip()}")
            groups.append(CladeGroup(key=key, clade=clade, name=name.strip(), proteins=proteins))
    return groups


def sanitize_group_key(value: str) -> str:
    safe = []
    for char in value:
        if char.isalnum() or char in "._-":
            safe.append(char)
        else:
            safe.append("_")
    return "".join(safe)


def load_needed_sequences(groups: list[CladeGroup], fasta_dir: Path) -> dict[str, str]:
    start = time.perf_counter()
    needed: set[str] = set()
    species_to_proteins: dict[str, set[str]] = {}
    for group in groups:
        for protein in group.proteins:
            needed.add(protein)
            species = protein.split("|", 1)[0]
            species_to_proteins.setdefault(species, set()).add(protein)

    sequences: dict[str, str] = {}
    for species, proteins in sorted(species_to_proteins.items()):
        fasta_path = resolve_species_fasta(fasta_dir, species)
        unresolved = set(proteins)
        for record in read_fasta_records(fasta_path):
            token = record.header.split()[0]
            candidates = [record.header, token]
            if "|" in token:
                candidates.append(token.rsplit("|", 1)[-1])
            for candidate in candidates:
                if candidate in unresolved:
                    sequences[candidate] = record.sequence
                    unresolved.remove(candidate)
                prefixed = f"{species}|{candidate}"
                if prefixed in unresolved:
                    sequences[prefixed] = record.sequence
                    unresolved.remove(prefixed)
            if not unresolved:
                break
        if unresolved:
            preview = ", ".join(sorted(unresolved)[:5])
            raise KeyError(f"{len(unresolved)} proteins from {species} were not found in {fasta_path}: {preview}")

    print(
        f"[tree_partition] loaded {len(sequences)}/{len(needed)} group protein sequences "
        f"in {format_duration(time.perf_counter() - start)}"
    )
    return sequences


def write_group_representatives(
    groups: list[CladeGroup],
    protein_to_sequence: dict[str, str],
    out_path: Path,
    reps_per_group: int,
    rep_strategy: str,
    rep_iterations: int,
    rep_candidate_limit: int,
    rep_min_distance: float,
) -> None:
    start = time.perf_counter()
    written = 0
    with out_path.open("w") as handle:
        for group in groups:
            representatives = select_group_representatives(
                group,
                protein_to_sequence,
                reps_per_group,
                rep_strategy,
                rep_iterations,
                rep_candidate_limit,
                rep_min_distance,
            )
            for rep_index, (protein, sequence) in enumerate(representatives, start=1):
                write_fasta_record(handle, f"{group.key}|rep{rep_index}|{protein}", sequence)
                written += 1
    print(
        f"[tree_partition] wrote {written} {rep_strategy} representatives for {len(groups)} groups to {out_path} "
        f"in {format_duration(time.perf_counter() - start)}"
    )


def select_group_representatives(
    group: CladeGroup,
    protein_to_sequence: dict[str, str],
    reps_per_group: int,
    rep_strategy: str,
    rep_iterations: int,
    rep_candidate_limit: int,
    rep_min_distance: float,
) -> list[tuple[str, str]]:
    limit = max(1, reps_per_group)
    entries = [
        (protein, protein_to_sequence[protein])
        for protein in group.proteins
        if protein in protein_to_sequence
    ]
    if not entries:
        return entries
    if rep_strategy == "longest":
        return sorted(entries, key=lambda item: len(item[1]), reverse=True)[:limit]
    if rep_strategy == "kmer-diverse":
        entries = cap_representative_candidates(entries, limit, rep_candidate_limit)
        return select_kmer_diverse_representatives(
            entries,
            limit,
            rep_iterations=rep_iterations,
            min_center_distance=rep_min_distance,
        )
    if rep_strategy != "species-diverse":
        raise ValueError(f"Unknown representative strategy: {rep_strategy}")

    by_species: dict[str, list[tuple[str, str]]] = {}
    for protein, sequence in entries:
        species = protein.split("|", 1)[0]
        by_species.setdefault(species, []).append((protein, sequence))
    for species in by_species:
        by_species[species].sort(key=lambda item: len(item[1]), reverse=True)

    selected: list[tuple[str, str]] = []
    selected_proteins: set[str] = set()
    species_rank = sorted(
        by_species,
        key=lambda name: (-len(by_species[name]), name),
    )
    for species in species_rank:
        protein, sequence = by_species[species][0]
        selected.append((protein, sequence))
        selected_proteins.add(protein)
        if len(selected) >= limit:
            return selected

    remaining = [
        (protein, sequence)
        for protein, sequence in entries
        if protein not in selected_proteins
    ]
    remaining.sort(key=lambda item: len(item[1]))
    if remaining:
        # Legacy fallback strategy: sample across sequence lengths after species-level seeds.
        slots = limit - len(selected)
        if slots > 0:
            if slots == 1:
                indices = [len(remaining) - 1]
            else:
                indices = sorted(
                    {
                        round(position * (len(remaining) - 1) / (slots - 1))
                        for position in range(slots)
                    }
                )
            for index in indices:
                protein, sequence = remaining[index]
                if protein not in selected_proteins:
                    selected.append((protein, sequence))
                    selected_proteins.add(protein)
                if len(selected) >= limit:
                    break
    return selected


def cap_representative_candidates(
    entries: list[tuple[str, str]],
    reps_per_group: int,
    candidate_limit: int,
) -> list[tuple[str, str]]:
    if candidate_limit <= 0 or len(entries) <= candidate_limit:
        return entries

    target = max(reps_per_group, candidate_limit)
    selected: list[tuple[str, str]] = []
    selected_proteins: set[str] = set()

    by_species: dict[str, list[tuple[str, str]]] = {}
    for protein, sequence in entries:
        species = protein.split("|", 1)[0]
        by_species.setdefault(species, []).append((protein, sequence))
    for species_entries in by_species.values():
        species_entries.sort(key=lambda item: (len(item[1]), item[0]), reverse=True)

    for species in sorted(by_species, key=lambda name: (-len(by_species[name]), name)):
        protein, sequence = by_species[species][0]
        selected.append((protein, sequence))
        selected_proteins.add(protein)
        if len(selected) >= target:
            return selected

    remaining = [
        (protein, sequence)
        for protein, sequence in entries
        if protein not in selected_proteins
    ]
    remaining.sort(key=lambda item: (len(item[1]), item[0]), reverse=True)
    for protein, sequence in remaining:
        selected.append((protein, sequence))
        if len(selected) >= target:
            break
    return selected


def select_kmer_diverse_representatives(
    entries: list[tuple[str, str]],
    limit: int,
    rep_iterations: int,
    min_center_distance: float,
    k: int = 5,
    sketch_size: int = 256,
) -> list[tuple[str, str]]:
    if len(entries) <= 1:
        return entries

    sketches = {
        protein: sequence_sketch(sequence, k=k, sketch_size=sketch_size)
        for protein, sequence in entries
    }
    # Greedy k-center/farthest-first traversal over k-mer sketch distance.
    # The first center is the longest sequence as a deterministic proxy for completeness.
    seed = max(entries, key=lambda item: (len(item[1]), item[0]))
    selected = [seed]
    selected_proteins = {seed[0]}

    while len(selected) < limit:
        best = None
        best_score = None
        for protein, sequence in entries:
            if protein in selected_proteins:
                continue
            sketch = sketches[protein]
            if not sketch:
                min_distance = 0.0
            else:
                min_distance = min(
                    sketch_distance(sketch, sketches[selected_protein])
                    for selected_protein, _ in selected
                )
            score = (min_distance, len(sequence), protein)
            if best_score is None or score > best_score:
                best = (protein, sequence)
                best_score = score
        if best is None:
            break
        selected.append(best)
        selected_proteins.add(best[0])
    if rep_iterations > 0:
        selected = refine_kcenter_representatives(entries, selected, sketches, rep_iterations)
    return collapse_redundant_centers(selected, sketches, min_center_distance)


def collapse_redundant_centers(
    centers: list[tuple[str, str]],
    sketches: dict[str, frozenset[str]],
    min_center_distance: float,
) -> list[tuple[str, str]]:
    if min_center_distance <= 0:
        return centers
    kept: list[tuple[str, str]] = []
    for protein, sequence in centers:
        if not kept:
            kept.append((protein, sequence))
            continue
        nearest_distance = min(
            sketch_distance(sketches[protein], sketches[kept_protein])
            for kept_protein, _ in kept
        )
        if nearest_distance >= min_center_distance:
            kept.append((protein, sequence))
    return kept


def refine_kcenter_representatives(
    entries: list[tuple[str, str]],
    centers: list[tuple[str, str]],
    sketches: dict[str, frozenset[str]],
    iterations: int,
) -> list[tuple[str, str]]:
    current = centers
    entry_by_protein = dict(entries)
    for _ in range(iterations):
        clusters: dict[str, list[tuple[str, str]]] = {protein: [] for protein, _ in current}
        for protein, sequence in entries:
            nearest_center = min(
                (center_protein for center_protein, _ in current),
                key=lambda center_protein: (
                    sketch_distance(sketches[protein], sketches[center_protein]),
                    center_protein,
                ),
            )
            clusters[nearest_center].append((protein, sequence))

        updated: list[tuple[str, str]] = []
        for center_protein, center_sequence in current:
            cluster = clusters.get(center_protein, [])
            if not cluster:
                updated.append((center_protein, center_sequence))
                continue
            updated.append(choose_kcenter_medoid(cluster, center_protein, sketches))

        deduplicated: list[tuple[str, str]] = []
        seen: set[str] = set()
        for protein, sequence in updated:
            if protein in seen:
                continue
            deduplicated.append((protein, sequence))
            seen.add(protein)
        while len(deduplicated) < len(centers):
            filler = farthest_unselected_entry(entries, deduplicated, sketches)
            if filler is None or filler[0] in seen:
                break
            deduplicated.append(filler)
            seen.add(filler[0])

        if [protein for protein, _ in deduplicated] == [protein for protein, _ in current]:
            break
        current = [(protein, entry_by_protein[protein]) for protein, _ in deduplicated]
    return current


def choose_kcenter_medoid(
    cluster: list[tuple[str, str]],
    current_center: str,
    sketches: dict[str, frozenset[str]],
    candidate_limit: int = 64,
) -> tuple[str, str]:
    candidates = candidate_medoid_pool(cluster, current_center, sketches, candidate_limit)
    best = None
    best_score = None
    for protein, sequence in candidates:
        distances = [
            sketch_distance(sketches[protein], sketches[member_protein])
            for member_protein, _ in cluster
        ]
        max_distance = max(distances) if distances else 0.0
        mean_distance = sum(distances) / len(distances) if distances else 0.0
        score = (max_distance, mean_distance, -len(sequence), protein)
        if best_score is None or score < best_score:
            best = (protein, sequence)
            best_score = score
    if best is None:
        return cluster[0]
    return best


def candidate_medoid_pool(
    cluster: list[tuple[str, str]],
    current_center: str,
    sketches: dict[str, frozenset[str]],
    candidate_limit: int,
) -> list[tuple[str, str]]:
    by_protein = dict(cluster)
    candidates: list[tuple[str, str]] = []
    seen: set[str] = set()

    def add(protein: str) -> None:
        if protein in by_protein and protein not in seen:
            candidates.append((protein, by_protein[protein]))
            seen.add(protein)

    add(current_center)
    for protein, _ in sorted(cluster, key=lambda item: len(item[1]), reverse=True)[: candidate_limit // 2]:
        add(protein)
    farthest = sorted(
        cluster,
        key=lambda item: sketch_distance(sketches[item[0]], sketches[current_center]),
        reverse=True,
    )
    for protein, _ in farthest[: candidate_limit // 2]:
        add(protein)
    return candidates[:candidate_limit]


def farthest_unselected_entry(
    entries: list[tuple[str, str]],
    centers: list[tuple[str, str]],
    sketches: dict[str, frozenset[str]],
) -> tuple[str, str] | None:
    selected = {protein for protein, _ in centers}
    best = None
    best_score = None
    for protein, sequence in entries:
        if protein in selected:
            continue
        min_distance = min(
            sketch_distance(sketches[protein], sketches[center_protein])
            for center_protein, _ in centers
        )
        score = (min_distance, len(sequence), protein)
        if best_score is None or score > best_score:
            best = (protein, sequence)
            best_score = score
    return best


def sequence_sketch(sequence: str, k: int, sketch_size: int) -> frozenset[str]:
    normalized = "".join(char for char in sequence.upper() if char.isalpha() and char != "X")
    if len(normalized) < k:
        return frozenset([normalized]) if normalized else frozenset()
    kmers = {normalized[index : index + k] for index in range(len(normalized) - k + 1)}
    if len(kmers) <= sketch_size:
        return frozenset(kmers)
    return frozenset(sorted(kmers)[:sketch_size])


def sketch_distance(left: frozenset[str], right: frozenset[str]) -> float:
    if not left and not right:
        return 0.0
    union = len(left | right)
    if union == 0:
        return 0.0
    return 1.0 - (len(left & right) / union)


def run_mmseqs_representative_search(config: MergeConfig, reps_fasta: Path, hits_tsv: Path) -> None:
    if shutil.which(config.mmseqs_binary) is None:
        raise FileNotFoundError(f"Could not find MMseqs binary: {config.mmseqs_binary}")
    start = time.perf_counter()
    work_dir = hits_tsv.parent
    db = work_dir / "mmseqs_group_reps"
    result = work_dir / "mmseqs_group_rep_result"
    tmp = work_dir / "mmseqs_tmp"
    for prefix in (db, result, hits_tsv):
        remove_mmseqs_prefix(prefix)
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    commands = [
        [config.mmseqs_binary, "createdb", str(reps_fasta), str(db)],
        [
            config.mmseqs_binary,
            "search",
            str(db),
            str(db),
            str(result),
            str(tmp),
            "--threads",
            str(config.threads),
            "-s",
            str(config.sensitivity),
            "-e",
            str(config.evalue),
            "--max-seqs",
            str(config.max_seqs),
        ],
        [
            config.mmseqs_binary,
            "convertalis",
            str(db),
            str(db),
            str(result),
            str(hits_tsv),
            "--format-output",
            "query,target,evalue,bits,pident,alnlen,qlen,tlen,qcov,tcov",
        ],
    ]
    log_path = work_dir / "mmseqs_group_merge.log"
    with log_path.open("w") as log:
        for command in commands:
            log.write(shlex.join(command) + "\n")
            log.flush()
            completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
            if completed.returncode != 0:
                raise RuntimeError(f"MMseqs group merge command failed; see {log_path}")
    print(
        f"[tree_partition] MMseqs representative search complete in "
        f"{format_duration(time.perf_counter() - start)}; hits={hits_tsv}"
    )


def remove_mmseqs_prefix(prefix: Path) -> None:
    parent = prefix.parent
    name = prefix.name
    if not parent.exists():
        return
    for path in parent.glob(f"{name}*"):
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()


def write_group_edges(config: MergeConfig, groups: list[CladeGroup], hits_tsv: Path, edges_path: Path) -> None:
    start = time.perf_counter()
    group_to_clade = {group.key: group.clade for group in groups}
    directed_best: dict[tuple[str, str], float] = {}
    directed_support: dict[tuple[str, str], set[tuple[str, str]]] = {}
    best_by_query_group: dict[str, float] = {}
    with hits_tsv.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 10:
                continue
            query_group, query_rep = parse_representative_id(fields[0])
            target_group, target_rep = parse_representative_id(fields[1])
            if query_group == target_group:
                continue
            if group_to_clade.get(query_group) == group_to_clade.get(target_group):
                continue
            qcov = float(fields[8])
            tcov = float(fields[9])
            bits = float(fields[3])
            if qcov < config.min_query_cov or tcov < config.min_target_cov or bits < config.min_bits:
                continue
            key = (query_group, target_group)
            if bits > directed_best.get(key, 0.0):
                directed_best[key] = bits
            if bits > best_by_query_group.get(query_group, 0.0):
                best_by_query_group[query_group] = bits
            directed_support.setdefault(key, set()).add((query_rep, target_rep))

    undirected: dict[tuple[str, str], float] = {}
    ratio = min(max(config.reciprocal_best_ratio, 0.0), 1.0)
    min_support = max(1, config.min_reciprocal_rep_hits)
    for (left, right), bits in directed_best.items():
        reverse = directed_best.get((right, left))
        if reverse is None:
            continue
        left_best = best_by_query_group.get(left, bits)
        right_best = best_by_query_group.get(right, reverse)
        if bits < left_best * ratio or reverse < right_best * ratio:
            continue
        forward_support = len(directed_support.get((left, right), ()))
        reverse_support = len(directed_support.get((right, left), ()))
        if min(forward_support, reverse_support) < min_support:
            continue
        edge = tuple(sorted((left, right)))
        score = (bits + reverse) / 2.0
        if score > undirected.get(edge, 0.0):
            undirected[edge] = score

    with edges_path.open("w") as handle:
        for (left, right), score in sorted(undirected.items()):
            handle.write(f"{left}\t{right}\t{score:.6g}\n")
    print(
        f"[tree_partition] wrote {len(undirected)} reciprocal-best group edges to {edges_path} "
        f"(ratio={ratio}, min_rep_hits={min_support}) "
        f"in {format_duration(time.perf_counter() - start)}"
    )


def parse_representative_id(value: str) -> tuple[str, str]:
    fields = value.split("|", 2)
    if len(fields) >= 2:
        return fields[0], fields[1]
    return value, value


def run_mcl_graph(config: MergeConfig, edges_path: Path, output_path: Path) -> None:
    mcl_binary = resolve_tool(config.mcl_binary, "mcl")
    mcxload_binary = resolve_tool(config.mcxload_binary, "mcxload")
    matrix_path = edges_path.with_suffix(edges_path.suffix + ".mci")
    tab_path = edges_path.with_suffix(edges_path.suffix + ".tab")
    load_command = [
        mcxload_binary,
        "-abc",
        str(edges_path),
        "-ri",
        "max",
        "--write-binary",
        "-write-tab",
        str(tab_path),
        "-o",
        str(matrix_path),
    ]
    mcl_command = [
        mcl_binary,
        str(matrix_path),
        "-use-tab",
        str(tab_path),
        "-I",
        str(config.mcl_inflation),
        "-o",
        str(output_path),
    ]
    if config.mcl_threads is not None and config.mcl_threads > 0:
        mcl_command.extend(["-te", str(config.mcl_threads)])

    start = time.perf_counter()
    subprocess.run(load_command, check=True)
    subprocess.run(mcl_command, check=True)
    print(f"[tree_partition] MCL group merge complete in {format_duration(time.perf_counter() - start)}")


def resolve_tool(binary: str, tool_name: str) -> str:
    if binary != tool_name:
        resolved = shutil.which(binary)
        if resolved is not None:
            return resolved
        raise FileNotFoundError(f"Could not find {tool_name} tool: {binary}")

    root = Path(__file__).resolve().parents[3]
    bundled = root / "build" / tool_name
    if bundled.exists() and os.access(bundled, os.X_OK):
        return str(bundled)
    resolved = shutil.which(binary)
    if resolved is not None:
        return resolved
    raise FileNotFoundError(f"Could not find {tool_name}; pass --{tool_name}-binary")


def expand_mcl_groups(
    groups: list[CladeGroup],
    mcl_output: Path,
    merged_groups_path: Path,
    prefix: str,
    start_id: int,
) -> None:
    group_by_key = {group.key: group for group in groups}
    clustered: set[str] = set()
    current_id = start_id
    with mcl_output.open() as mcl_handle, merged_groups_path.open("w") as out:
        for raw_line in mcl_handle:
            keys = raw_line.strip().split()
            if not keys:
                continue
            proteins: list[str] = []
            for key in keys:
                group = group_by_key.get(key)
                if group is None:
                    continue
                clustered.add(key)
                proteins.extend(group.proteins)
            if proteins:
                out.write(f"{prefix}{current_id}: {' '.join(sorted(set(proteins)))}\n")
                current_id += 1
        for group in groups:
            if group.key not in clustered:
                out.write(f"{prefix}{current_id}: {' '.join(sorted(set(group.proteins)))}\n")
                current_id += 1


def write_groups_file(groups: list[CladeGroup], output_path: Path) -> None:
    with output_path.open("w") as handle:
        for index, group in enumerate(groups, start=1):
            handle.write(f"HOG{index}: {' '.join(sorted(set(group.proteins)))}\n")
