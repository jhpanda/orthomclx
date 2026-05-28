#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


FASTA_SUFFIXES = (".faa", ".fa", ".fasta", ".fna", ".pep")


def log(message: str) -> None:
    print(message, flush=True)


def main() -> int:
    try:
        sys.stdout.reconfigure(line_buffering=True)
        sys.stderr.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    parser = argparse.ArgumentParser(
        description=(
            "Build a fast guide tree from marker proteins using MMseqs. "
            "This is a lightweight alternative to full BUSCO classification."
        )
    )
    parser.add_argument("--fasta-dir", type=Path, default=Path("tests/compliantFasta"))
    parser.add_argument("--markers", type=Path, required=True, help="Marker protein FASTA, e.g. eukaryota_odb12/refseq_db.faa.gz.")
    parser.add_argument("--out", type=Path, default=Path("tree_partition/run_mmseqs_marker_tree"))
    parser.add_argument("--species", type=Path, help="Optional species list. Defaults to FASTA basenames.")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument(
        "--sensitivity",
        type=float,
        default=2.0,
        help="MMseqs sensitivity for marker lookup. Keep low for fast guide-tree construction.",
    )
    parser.add_argument("--evalue", default="1e-5")
    parser.add_argument(
        "--mmseqs-max-seqs",
        type=int,
        default=3,
        help="Maximum marker database hits retained per query protein during MMseqs search.",
    )
    parser.add_argument("--min-query-cov", type=float, default=0.5)
    parser.add_argument("--min-target-cov", type=float, default=0.3)
    parser.add_argument("--min-marker-fraction", type=float, default=0.5)
    parser.add_argument(
        "--marker-representatives",
        type=int,
        default=1,
        help="Keep this many longest marker references per marker ID before MMseqs search; use 0 to keep all.",
    )
    parser.add_argument("--max-hits-per-marker-species", type=int, default=3)
    parser.add_argument(
        "--species-jobs",
        type=int,
        default=1,
        help="Number of species-level MMseqs searches to run concurrently.",
    )
    parser.add_argument("--mmseqs-binary", default="mmseqs")
    parser.add_argument("--mafft-binary", default="mafft")
    parser.add_argument("--fasttree-binary", default="FastTreeMP")
    parser.add_argument(
        "--fasttree-threads",
        type=int,
        default=4,
        help="OpenMP threads for FastTreeMP. Ignored by non-OpenMP FastTree builds.",
    )
    parser.add_argument("--mafft-threads", type=int, default=4)
    parser.add_argument(
        "--fasttree-ml",
        action="store_true",
        help="Enable FastTree ML refinement. By default, -noml is used for faster guide-tree partitioning.",
    )
    parser.add_argument(
        "--fasttree-support",
        action="store_true",
        help="Enable FastTree SH-like support values. Disabled by default for speed.",
    )
    parser.add_argument("--trim-gap-fraction", type=float, default=0.8, help="Remove alignment columns with gap fraction above this value.")
    parser.add_argument("--trim-min-columns", type=int, default=30, help="Skip markers shorter than this after trimming.")
    parser.add_argument("--skip-mmseqs", action="store_true", help="Reuse existing MMseqs result TSV.")
    parser.add_argument("--skip-align", action="store_true", help="Reuse existing marker alignments.")
    parser.add_argument("--check-inputs", action="store_true", help="Only validate inputs and write species list.")
    parser.add_argument("--stop-after-markers", action="store_true", help="Stop after MMseqs search and marker FASTA extraction.")
    args = parser.parse_args()

    total_start = time.perf_counter()
    args.out.mkdir(parents=True, exist_ok=True)
    log_dir = args.out / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    species = read_species(args.fasta_dir, args.species)
    species_file = args.out / "species.txt"
    species_file.write_text("".join(f"{name}\n" for name in species))
    log(f"[mmseqs_marker_tree] species={len(species)} list={species_file}")
    log(f"[mmseqs_marker_tree] markers={args.markers}")
    if args.check_inputs:
        log("[mmseqs_marker_tree] input check complete")
        return 0

    check_required_tools(args)

    search_tsv = args.out / "marker_vs_proteomes.tsv"
    marker_fastas = args.out / "marker_fastas"
    marker_alignments = args.out / "marker_alignments"
    trimmed_alignments = args.out / "marker_alignments_trimmed"
    supermatrix = args.out / "marker_supermatrix.faa"
    partitions = args.out / "marker_partitions.tsv"
    tree_path = args.out / "species_tree.nwk"

    marker_fasta, marker_ids = prepare_marker_fasta(args.markers, args.out, args.marker_representatives)

    if not args.skip_mmseqs:
        run_mmseqs_species_searches(args, species, marker_fasta, search_tsv, log_dir)

    extract_marker_hits(
        species=species,
        marker_ids=marker_ids,
        search_tsv=search_tsv,
        fasta_dir=args.fasta_dir,
        out_dir=marker_fastas,
        min_query_cov=args.min_query_cov,
        min_target_cov=args.min_target_cov,
        min_marker_fraction=args.min_marker_fraction,
        max_hits=args.max_hits_per_marker_species,
    )
    if args.stop_after_markers:
        log("[mmseqs_marker_tree] stopped after marker extraction")
        log(f"[mmseqs_marker_tree] finished in {format_duration(time.perf_counter() - total_start)}")
        return 0
    if not args.skip_align:
        align_markers(args.mafft_binary, marker_fastas, marker_alignments, args.mafft_threads, log_dir)
    trim_alignments(marker_alignments, trimmed_alignments, args.trim_gap_fraction, args.trim_min_columns)
    build_supermatrix(species, trimmed_alignments, supermatrix, partitions)
    infer_tree(args, supermatrix, tree_path, log_dir)

    log(f"[mmseqs_marker_tree] tree written: {tree_path}")
    log(f"[mmseqs_marker_tree] finished in {format_duration(time.perf_counter() - total_start)}")
    return 0


def read_species(fasta_dir: Path, species_path: Path | None) -> list[str]:
    if species_path is not None:
        species = []
        seen = set()
        with species_path.open() as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                name = line.split()[0]
                if name in seen:
                    raise ValueError(f"Duplicate species '{name}' in {species_path}:{line_number}")
                seen.add(name)
                species.append(name)
        if not species:
            raise ValueError(f"No species found in {species_path}")
        return species

    species = []
    for path in sorted(fasta_dir.iterdir()):
        if path.name.startswith(".") or not path.is_file():
            continue
        if path.suffix.lower() in FASTA_SUFFIXES:
            species.append(path.stem)
    if not species:
        raise ValueError(f"No FASTA files found in {fasta_dir}")
    return species


def resolve_species_fasta(fasta_dir: Path, species: str) -> Path:
    for suffix in FASTA_SUFFIXES:
        candidate = fasta_dir / f"{species}{suffix}"
        if candidate.exists():
            return candidate
    raise FileNotFoundError(f"No FASTA found for {species} in {fasta_dir}")


def check_required_tools(args) -> None:
    missing = []
    if not args.skip_mmseqs and shutil.which(args.mmseqs_binary) is None:
        missing.append(args.mmseqs_binary)
    if args.stop_after_markers:
        if missing:
            raise RuntimeError("Missing required tool(s) on PATH: " + ", ".join(missing))
        return
    if not args.skip_align and shutil.which(args.mafft_binary) is None:
        missing.append(args.mafft_binary)
    if resolve_fasttree_binary(args.fasttree_binary) is None:
        missing.append(f"{args.fasttree_binary}/FastTreeMP/FastTree/fasttree")
    if missing:
        raise RuntimeError("Missing required tool(s) on PATH: " + ", ".join(missing))


def resolve_fasttree_binary(preferred: str) -> str | None:
    for candidate in (preferred, "FastTreeMP", "fasttreeMP", "FastTree", "fasttree"):
        resolved = shutil.which(candidate)
        if resolved is not None:
            return resolved
    return None


def combine_proteomes(species: list[str], fasta_dir: Path, out_path: Path) -> None:
    start = time.perf_counter()
    total = 0
    with out_path.open("w") as out:
        for name in species:
            fasta = resolve_species_fasta(fasta_dir, name)
            for header, sequence in read_fasta(fasta).items():
                token = header.split()[0]
                protein_id = token.rsplit("|", 1)[-1] if "|" in token else token
                write_fasta(out, f"{name}|{protein_id}", sequence)
                total += 1
    log(f"[mmseqs_marker_tree] combined {total} proteins into {out_path} in {format_duration(time.perf_counter() - start)}")


def run_mmseqs_species_searches(args, species: list[str], marker_fasta: Path, search_tsv: Path, log_dir: Path) -> None:
    species_jobs = max(1, args.species_jobs)
    parts_dir = args.out / "mmseqs_species_parts"
    parts_dir.mkdir(parents=True, exist_ok=True)
    marker_db = args.out / "mmseqs_markers"
    create_marker_db(args, marker_fasta, marker_db, log_dir)

    log(
        f"[mmseqs_marker_tree] running per-species MMseqs searches "
        f"species={len(species)} jobs={species_jobs} threads_per_job={args.threads} "
        f"sensitivity={args.sensitivity} max_seqs={args.mmseqs_max_seqs}"
    )
    start = time.perf_counter()
    part_paths: list[Path] = []
    with ThreadPoolExecutor(max_workers=species_jobs) as executor:
        futures = [
            executor.submit(run_mmseqs_one_species, args, species_name, marker_db, parts_dir, log_dir)
            for species_name in species
        ]
        for future in as_completed(futures):
            species_name, part_path, seconds = future.result()
            part_paths.append(part_path)
            log(f"[mmseqs_marker_tree] MMseqs ok {species_name} in {format_duration(seconds)}")

    with search_tsv.open("w") as out:
        for part in sorted(part_paths):
            if not part.exists():
                continue
            with part.open() as handle:
                shutil.copyfileobj(handle, out)
    log(
        f"[mmseqs_marker_tree] merged species MMseqs results into {search_tsv} "
        f"in {format_duration(time.perf_counter() - start)}"
    )


def create_marker_db(args, marker_fasta: Path, marker_db: Path, log_dir: Path) -> None:
    remove_mmseqs_prefix(marker_db)
    command = [args.mmseqs_binary, "createdb", str(marker_fasta), str(marker_db)]
    log_path = log_dir / "mmseqs_markers_createdb.log"
    log(f"[mmseqs_marker_tree] creating marker MMseqs DB: {marker_db}")
    with log_path.open("w", buffering=1) as log_handle:
        log_handle.write(" ".join(command) + "\n")
        log_handle.flush()
        completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
    if completed.returncode != 0:
        raise RuntimeError(f"MMseqs marker createdb failed; see {log_path}")


def run_mmseqs_one_species(args, species_name: str, marker_db: Path, parts_dir: Path, log_dir: Path) -> tuple[str, Path, float]:
    log(f"[mmseqs_marker_tree] MMseqs start {species_name}")
    tmp_dir = args.out / "mmseqs_tmp" / species_name
    target_fasta = resolve_species_fasta(args.fasta_dir, species_name)
    target_db = parts_dir / f"{species_name}.target_db"
    result_db = parts_dir / f"{species_name}.result_db"
    part_tsv = parts_dir / f"{species_name}.tsv"
    remove_mmseqs_prefix(target_db)
    remove_mmseqs_prefix(result_db)
    remove_mmseqs_prefix(part_tsv)
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    commands = [
        [args.mmseqs_binary, "createdb", str(target_fasta), str(target_db)],
        [
            args.mmseqs_binary,
            "search",
            str(marker_db),
            str(target_db),
            str(result_db),
            str(tmp_dir),
            "--threads",
            str(args.threads),
            "-s",
            str(args.sensitivity),
            "-e",
            str(args.evalue),
            "--max-seqs",
            str(args.mmseqs_max_seqs),
        ],
        [
            args.mmseqs_binary,
            "convertalis",
            str(marker_db),
            str(target_db),
            str(result_db),
            str(part_tsv),
            "--format-output",
            "query,target,evalue,bits,pident,alnlen,qlen,tlen,qstart,qend,tstart,tend,qcov,tcov",
        ],
    ]
    log_path = log_dir / f"{species_name}.mmseqs.log"
    with log_path.open("w", buffering=1) as log_handle:
        for command in commands:
            log_handle.write(" ".join(command) + "\n")
            log_handle.flush()
            completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
            if completed.returncode != 0:
                raise RuntimeError(f"MMseqs failed for {species_name}; see {log_path}")
    return species_name, part_tsv, time.perf_counter() - start


def run_mmseqs_search(args, marker_fasta: Path, combined_fasta: Path, search_tsv: Path, log_dir: Path) -> None:
    tmp_dir = args.out / "mmseqs_tmp"
    marker_db = args.out / "mmseqs_markers"
    target_db = args.out / "mmseqs_targets"
    result_db = args.out / "mmseqs_result"
    for prefix in (marker_db, target_db, result_db, search_tsv):
        remove_mmseqs_prefix(prefix)
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True, exist_ok=True)

    commands = [
        [args.mmseqs_binary, "createdb", str(marker_fasta), str(marker_db)],
        [args.mmseqs_binary, "createdb", str(combined_fasta), str(target_db)],
        [
            args.mmseqs_binary,
            "search",
            str(marker_db),
            str(target_db),
            str(result_db),
            str(tmp_dir),
            "--threads",
            str(args.threads),
            "-s",
            str(args.sensitivity),
            "-e",
            str(args.evalue),
            "--max-seqs",
            str(args.mmseqs_max_seqs),
        ],
        [
            args.mmseqs_binary,
            "convertalis",
            str(marker_db),
            str(target_db),
            str(result_db),
            str(search_tsv),
            "--format-output",
            "query,target,evalue,bits,pident,alnlen,qlen,tlen,qstart,qend,tstart,tend,qcov,tcov",
        ],
    ]

    log(f"[mmseqs_marker_tree] running MMseqs marker search")
    start = time.perf_counter()
    for index, command in enumerate(commands, start=1):
        log_path = log_dir / f"mmseqs_step_{index}.log"
        log(f"[mmseqs_marker_tree] MMseqs marker command {index}/{len(commands)}: {' '.join(command)}")
        with log_path.open("w", buffering=1) as log_handle:
            log_handle.write(" ".join(command) + "\n")
            log_handle.flush()
            completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"MMseqs command failed; see {log_path}")
    log(f"[mmseqs_marker_tree] MMseqs search complete in {format_duration(time.perf_counter() - start)}: {search_tsv}")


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


def extract_marker_hits(
    species: list[str],
    marker_ids: set[str],
    search_tsv: Path,
    fasta_dir: Path,
    out_dir: Path,
    min_query_cov: float,
    min_target_cov: float,
    min_marker_fraction: float,
    max_hits: int,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    protein_maps: dict[str, dict[str, str]] = {}
    hits_by_marker_species: dict[tuple[str, str], list[dict[str, float | str]]] = defaultdict(list)
    with search_tsv.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 14:
                raise ValueError(f"Expected 14 MMseqs columns in {search_tsv}:{line_number}")
            marker_token, protein_id = fields[0], fields[1]
            marker_id = marker_id_from_token(marker_token)
            species_name = protein_id.split("|", 1)[0]
            if species_name not in species:
                continue
            marker_cov = float(fields[12])
            protein_cov = float(fields[13])
            if marker_cov < min_query_cov or protein_cov < min_target_cov:
                continue
            hits_by_marker_species[(marker_id, species_name)].append(
                {
                    "query": marker_token,
                    "target": protein_id,
                    "evalue": float(fields[2]),
                    "bits": float(fields[3]),
                    "qcov": marker_cov,
                    "tcov": protein_cov,
                }
            )

    min_species = max(4, int(len(species) * min_marker_fraction + 0.999999))
    written = 0
    summary_path = out_dir / "marker_hit_summary.tsv"
    with summary_path.open("w") as summary:
        summary.write("marker\tpresent_species\tmulti_hit_species\twritten\n")
        for marker in sorted(marker_ids):
            entries: list[tuple[str, str, str]] = []
            multi_hit_species = 0
            for species_name in species:
                hits = hits_by_marker_species.get((marker, species_name), [])
                if not hits:
                    continue
                hits.sort(key=lambda item: (-float(item["bits"]), float(item["evalue"])))
                if len(hits) > 1:
                    multi_hit_species += 1
                selected = hits[:max(1, max_hits)]
                best = selected[0]
                target = str(best["target"])
                if species_name not in protein_maps:
                    protein_maps[species_name] = index_species_fasta(resolve_species_fasta(fasta_dir, species_name))
                sequence = protein_maps[species_name].get(target)
                if sequence is None:
                    sequence = protein_maps[species_name].get(target.split()[0])
                if sequence is None and "|" in target:
                    sequence = protein_maps[species_name].get(target.rsplit("|", 1)[-1])
                if sequence is None:
                    raise KeyError(f"MMseqs target {target!r} not found in FASTA for {species_name}")
                entries.append((species_name, target, sequence))
            keep = len({entry[0] for entry in entries}) >= min_species
            summary.write(f"{marker}\t{len(set(entry[0] for entry in entries))}\t{multi_hit_species}\t{int(keep)}\n")
            if not keep:
                continue
            with (out_dir / f"{marker}.faa").open("w") as out:
                for species_name, target, sequence in entries:
                    write_fasta(out, f"{species_name}|{target}", sequence)
            written += 1
    log(f"[mmseqs_marker_tree] extracted {written} marker FASTAs to {out_dir}; summary={summary_path}")


def prepare_marker_fasta(path: Path, out_dir: Path, representatives: int) -> tuple[Path, set[str]]:
    markers = read_fasta(path)
    if not markers:
        raise ValueError(f"No markers found in {path}")
    grouped: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for header, sequence in markers.items():
        token = header.split()[0]
        grouped[marker_id_from_token(token)].append((token, sequence))

    marker_ids = set(grouped)
    if representatives <= 0:
        log(
            f"[mmseqs_marker_tree] loaded {len(markers)} marker reference sequences "
            f"for {len(marker_ids)} marker IDs"
        )
        return path, marker_ids

    reduced_path = out_dir / f"markers.top{representatives}.faa"
    kept = 0
    with reduced_path.open("w") as handle:
        for marker_id in sorted(grouped):
            entries = sorted(grouped[marker_id], key=lambda item: len(item[1]), reverse=True)
            for rep_index, (token, sequence) in enumerate(entries[:representatives], start=1):
                safe_token = token.replace("|", "_")
                write_fasta(handle, f"{marker_id}|rep{rep_index}|{safe_token}", sequence)
                kept += 1
    log(
        f"[mmseqs_marker_tree] reduced marker references from {len(markers)} sequences "
        f"to {kept} representatives across {len(marker_ids)} marker IDs: {reduced_path}"
    )
    return reduced_path, marker_ids


def marker_id_from_token(token: str) -> str:
    first = token.split()[0]
    if "|" in first:
        return first.split("|", 1)[0]
    if "_" in first:
        return first.split("_", 1)[0]
    return first


def read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    records: dict[str, str] = {}
    header = None
    parts: list[str] = []
    with opener(path, "rt") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header] = "".join(parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records[header] = "".join(parts)
    return records


def index_species_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    for header, sequence in read_fasta(path).items():
        records[header] = sequence
        token = header.split()[0]
        records[token] = sequence
        if "|" in token:
            records[token.rsplit("|", 1)[-1]] = sequence
    return records


def write_fasta(handle, header: str, sequence: str) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), 60):
        handle.write(sequence[start : start + 60] + "\n")


def align_markers(mafft_binary: str, marker_dir: Path, out_dir: Path, threads: int, log_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    marker_files = sorted(marker_dir.glob("*.faa"))
    if not marker_files:
        raise RuntimeError(f"No marker FASTA files found in {marker_dir}")
    log(f"[mmseqs_marker_tree] aligning {len(marker_files)} markers with MAFFT")
    for marker in marker_files:
        out_path = out_dir / f"{marker.stem}.aln"
        log_path = log_dir / f"{marker.stem}.mafft.log"
        command = [mafft_binary, "--thread", str(threads), "--auto", str(marker)]
        marker_start = time.perf_counter()
        log(f"[mmseqs_marker_tree] MAFFT start {marker.name}")
        with out_path.open("w", buffering=1) as out_handle, log_path.open("w", buffering=1) as log_handle:
            completed = subprocess.run(command, stdout=out_handle, stderr=log_handle, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"MAFFT failed for {marker}; see {log_path}")
        log(f"[mmseqs_marker_tree] MAFFT ok {marker.name} in {format_duration(time.perf_counter() - marker_start)}")
    log(f"[mmseqs_marker_tree] marker alignments written to {out_dir}")


def trim_alignments(aligned_dir: Path, out_dir: Path, max_gap_fraction: float, min_columns: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    alignments = sorted(aligned_dir.glob("*.aln"))
    if not alignments:
        raise RuntimeError(f"No marker alignments found in {aligned_dir}")
    kept = 0
    skipped = 0
    summary_path = out_dir / "trim_summary.tsv"
    with summary_path.open("w") as summary:
        summary.write("marker\toriginal_columns\ttrimmed_columns\tkept\n")
        for alignment in alignments:
            records = read_fasta(alignment)
            lengths = {len(sequence) for sequence in records.values()}
            if len(lengths) != 1:
                raise ValueError(f"Unequal alignment lengths in {alignment}: {sorted(lengths)}")
            original_columns = lengths.pop()
            keep_columns = []
            names = list(records)
            for column in range(original_columns):
                gap_count = 0
                for name in names:
                    char = records[name][column]
                    if char == "-" or char == "." or char.upper() == "X":
                        gap_count += 1
                if gap_count / len(names) <= max_gap_fraction:
                    keep_columns.append(column)
            trimmed_columns = len(keep_columns)
            should_keep = trimmed_columns >= min_columns
            summary.write(f"{alignment.stem}\t{original_columns}\t{trimmed_columns}\t{int(should_keep)}\n")
            if not should_keep:
                skipped += 1
                continue
            with (out_dir / alignment.name).open("w") as handle:
                for name in names:
                    trimmed = "".join(records[name][idx] for idx in keep_columns)
                    write_fasta(handle, name, trimmed)
            kept += 1
    log(
        f"[mmseqs_marker_tree] trimmed alignments written to {out_dir} "
        f"({kept} kept, {skipped} skipped); summary={summary_path}"
    )


def build_supermatrix(species: list[str], aligned_dir: Path, out_fasta: Path, partitions_path: Path) -> None:
    alignments = sorted(aligned_dir.glob("*.aln"))
    if not alignments:
        raise RuntimeError(f"No marker alignments found in {aligned_dir}")
    matrix = {name: [] for name in species}
    cursor = 1
    with partitions_path.open("w") as partitions:
        partitions.write("marker\tstart\tend\tlength\tpresent_species\n")
        for alignment in alignments:
            records = read_fasta(alignment)
            lengths = {len(seq) for seq in records.values()}
            if len(lengths) != 1:
                raise ValueError(f"Unequal alignment lengths in {alignment}: {sorted(lengths)}")
            length = lengths.pop()
            by_species = {}
            for header, sequence in records.items():
                species_name = header.split("|", 1)[0].split()[0]
                by_species[species_name] = sequence
            for species_name in species:
                matrix[species_name].append(by_species.get(species_name, "-" * length))
            start = cursor
            end = cursor + length - 1
            partitions.write(f"{alignment.stem}\t{start}\t{end}\t{length}\t{len(by_species)}\n")
            cursor = end + 1
    with out_fasta.open("w") as handle:
        for species_name in species:
            write_fasta(handle, species_name, "".join(matrix[species_name]))
    log(f"[mmseqs_marker_tree] supermatrix written to {out_fasta} ({cursor - 1} columns)")


def infer_tree(args, supermatrix: Path, tree_path: Path, log_dir: Path) -> None:
    fasttree = resolve_fasttree_binary(args.fasttree_binary)
    if fasttree is None:
        raise RuntimeError("No FastTree builder found: need FastTreeMP, FastTree, or fasttree")

    command = [fasttree, "-lg", "-fastest"]
    if not args.fasttree_support:
        command.append("-nosupport")
    if not args.fasttree_ml:
        command.append("-noml")
    command.extend(["-out", str(tree_path), str(supermatrix)])

    log_path = log_dir / "fasttree.log"
    fasttree_threads = max(1, args.fasttree_threads)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(fasttree_threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    log(
        f"[mmseqs_marker_tree] inferring guide tree with FastTree: {' '.join(command)} "
        f"(OMP_NUM_THREADS={fasttree_threads})"
    )
    start = time.perf_counter()
    with log_path.open("w", buffering=1) as log_handle:
        completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=False, env=env)
    if completed.returncode != 0:
        raise RuntimeError(f"FastTree failed; see {log_path}")
    log(f"[mmseqs_marker_tree] FastTree complete in {format_duration(time.perf_counter() - start)}; log={log_path}")


def format_duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.2f}s"
    minutes, seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m {seconds:.2f}s"
    hours, minutes = divmod(minutes, 60)
    return f"{int(hours)}h {int(minutes)}m {seconds:.2f}s"


if __name__ == "__main__":
    raise SystemExit(main())
