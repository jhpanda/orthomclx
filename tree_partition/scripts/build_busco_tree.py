#!/usr/bin/env python3
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


FASTA_SUFFIXES = (".faa", ".fa", ".fasta", ".fna", ".pep")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build a BUSCO-marker guide tree from per-species protein FASTA files. "
            "This script is designed for HPC/Linux environments with BUSCO, MAFFT, "
            "and IQ-TREE2 or FastTree installed."
        )
    )
    parser.add_argument("--fasta-dir", type=Path, default=Path("tests/compliantFasta"))
    parser.add_argument("--out", type=Path, default=Path("tree_partition/run_busco_tree"))
    parser.add_argument("--species", type=Path, help="Optional species list. Defaults to FASTA basenames.")
    parser.add_argument("--lineage", default="eukaryota_odb12")
    parser.add_argument("--busco-threads", type=int, default=8)
    parser.add_argument("--busco-jobs", type=int, default=4)
    parser.add_argument("--mafft-threads", type=int, default=4)
    parser.add_argument("--tree-threads", type=int, default=8)
    parser.add_argument("--min-marker-fraction", type=float, default=0.5)
    parser.add_argument("--busco-binary", default="busco")
    parser.add_argument("--mafft-binary", default="mafft")
    parser.add_argument("--iqtree-binary", default="iqtree2")
    parser.add_argument("--fasttree-binary", default="FastTree")
    parser.add_argument("--force-busco", action="store_true", help="Pass --force to BUSCO.")
    parser.add_argument("--offline", action="store_true", help="Pass --offline to BUSCO.")
    parser.add_argument("--download-path", type=Path, help="BUSCO download/cache path.")
    parser.add_argument("--skip-busco", action="store_true", help="Reuse existing BUSCO output.")
    parser.add_argument("--skip-align", action="store_true", help="Reuse existing marker alignments.")
    parser.add_argument("--check-inputs", action="store_true", help="Only write/check the species list, then stop.")
    args = parser.parse_args()

    total_start = time.perf_counter()
    args.out.mkdir(parents=True, exist_ok=True)
    log_dir = args.out / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    species = read_species(args.fasta_dir, args.species)
    species_file = args.out / "species.txt"
    species_file.write_text("".join(f"{name}\n" for name in species))
    print(f"[busco_tree] species={len(species)} list={species_file}")
    if args.check_inputs:
        print("[busco_tree] input check complete")
        return 0

    check_required_tools(args, skip_busco=args.skip_busco, skip_align=args.skip_align)

    busco_out = args.out / "busco_out"
    marker_fastas = args.out / "marker_fastas"
    marker_alignments = args.out / "marker_alignments"
    supermatrix = args.out / "busco_supermatrix.faa"
    partitions = args.out / "busco_partitions.tsv"
    tree_path = args.out / "species_tree.nwk"

    if not args.skip_busco:
        run_busco_batch(args, species, busco_out, log_dir)
    summarize_busco(species, busco_out, args.lineage, args.out / "markers")
    extract_single_copy_markers(
        species,
        args.fasta_dir,
        busco_out,
        args.lineage,
        marker_fastas,
        args.min_marker_fraction,
    )
    if not args.skip_align:
        align_markers(args.mafft_binary, marker_fastas, marker_alignments, args.mafft_threads, log_dir)
    build_supermatrix(species, marker_alignments, supermatrix, partitions)
    infer_tree(args, supermatrix, tree_path, log_dir)

    print(f"[busco_tree] tree written: {tree_path}")
    print(f"[busco_tree] finished in {format_duration(time.perf_counter() - total_start)}")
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


def check_required_tools(args, skip_busco: bool, skip_align: bool) -> None:
    missing = []
    if not skip_busco and shutil.which(args.busco_binary) is None:
        missing.append(args.busco_binary)
    if not skip_align and shutil.which(args.mafft_binary) is None:
        missing.append(args.mafft_binary)
    has_iqtree = shutil.which(args.iqtree_binary) is not None
    has_fasttree = shutil.which(args.fasttree_binary) is not None or shutil.which(args.fasttree_binary.lower()) is not None
    if not has_iqtree and not has_fasttree:
        missing.append(f"{args.iqtree_binary} or {args.fasttree_binary}/fasttree")
    if missing:
        raise RuntimeError("Missing required tool(s) on PATH: " + ", ".join(missing))


def run_busco_batch(args, species: list[str], busco_out: Path, log_dir: Path) -> None:
    busco_out.mkdir(parents=True, exist_ok=True)
    jobs = max(1, args.busco_jobs)
    print(
        f"[busco_tree] running BUSCO lineage={args.lineage} "
        f"jobs={jobs} threads_per_job={args.busco_threads}"
    )
    start = time.perf_counter()
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = [
            executor.submit(run_busco_one, args, name, busco_out, log_dir)
            for name in species
        ]
        for future in as_completed(futures):
            name, seconds, return_code = future.result()
            if return_code != 0:
                raise RuntimeError(f"BUSCO failed for {name}; see {log_dir / (name + '.busco.log')}")
            print(f"[busco_tree] BUSCO ok {name} in {format_duration(seconds)}")
    print(f"[busco_tree] BUSCO batch complete in {format_duration(time.perf_counter() - start)}")


def run_busco_one(args, species: str, busco_out: Path, log_dir: Path) -> tuple[str, float, int]:
    fasta = resolve_species_fasta(args.fasta_dir, species)
    command = [
        args.busco_binary,
        "-i",
        str(fasta),
        "-m",
        "proteins",
        "-l",
        args.lineage,
        "-o",
        species,
        "--out_path",
        str(busco_out),
        "-c",
        str(args.busco_threads),
    ]
    if args.force_busco:
        command.append("--force")
    if args.offline:
        command.append("--offline")
    if args.download_path is not None:
        command.extend(["--download_path", str(args.download_path)])

    log_path = log_dir / f"{species}.busco.log"
    start = time.perf_counter()
    with log_path.open("w") as log:
        log.write(" ".join(command) + "\n")
        log.flush()
        completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
    return species, time.perf_counter() - start, completed.returncode


def summarize_busco(species: list[str], busco_out: Path, lineage: str, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    marker_status: dict[str, dict[str, str]] = {}
    marker_seq: dict[str, dict[str, str]] = {}
    markers = set()

    for name in species:
        table = find_full_table(busco_out, name, lineage)
        marker_status[name] = {}
        marker_seq[name] = {}
        for hit in parse_busco_table(table):
            markers.add(hit["busco_id"])
            marker_status[name][hit["busco_id"]] = normalize_status(hit["status"])
            if normalize_status(hit["status"]) == "Complete":
                marker_seq[name][hit["busco_id"]] = hit["sequence_id"]

    marker_ids = sorted(markers)
    with (out_dir / "busco_status_matrix.tsv").open("w") as handle:
        handle.write("species\t" + "\t".join(marker_ids) + "\n")
        for name in species:
            row = [marker_status[name].get(marker, "Missing") for marker in marker_ids]
            handle.write(name + "\t" + "\t".join(row) + "\n")

    with (out_dir / "marker_occupancy.tsv").open("w") as handle:
        handle.write("busco_id\tcomplete\tduplicated\tfragmented\tmissing\tcomplete_fraction\n")
        for marker in marker_ids:
            counts = {"Complete": 0, "Duplicated": 0, "Fragmented": 0, "Missing": 0}
            for name in species:
                status = marker_status[name].get(marker, "Missing")
                counts[status] = counts.get(status, 0) + 1
            handle.write(
                f"{marker}\t{counts['Complete']}\t{counts['Duplicated']}\t"
                f"{counts['Fragmented']}\t{counts['Missing']}\t{counts['Complete'] / len(species):.6f}\n"
            )

    with (out_dir / "single_copy_markers.tsv").open("w") as handle:
        handle.write("busco_id\tspecies\tsequence_id\n")
        for marker in marker_ids:
            for name in species:
                sequence_id = marker_seq[name].get(marker)
                if sequence_id:
                    handle.write(f"{marker}\t{name}\t{sequence_id}\n")
    print(f"[busco_tree] BUSCO summaries written to {out_dir}")


def find_full_table(busco_out: Path, species: str, lineage: str) -> Path:
    exact = busco_out / species / f"run_{lineage}" / "full_table.tsv"
    if exact.exists():
        return exact
    matches = sorted((busco_out / species).glob("run_*/full_table.tsv"))
    if len(matches) == 1:
        return matches[0]
    if not matches:
        raise FileNotFoundError(f"No full_table.tsv found for {species} under {busco_out / species}")
    raise RuntimeError(f"Multiple BUSCO full_table.tsv files found for {species}: {matches}")


def parse_busco_table(path: Path) -> list[dict[str, str]]:
    hits = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            hits.append(
                {
                    "busco_id": fields[0],
                    "status": fields[1],
                    "sequence_id": fields[2] if len(fields) > 2 else "",
                }
            )
    return hits


def normalize_status(status: str) -> str:
    normalized = status.lower().replace("_", " ").replace("-", " ")
    if "duplicated" in normalized:
        return "Duplicated"
    if "fragmented" in normalized:
        return "Fragmented"
    if "missing" in normalized:
        return "Missing"
    if "complete" in normalized:
        return "Complete"
    return status or "Missing"


def extract_single_copy_markers(
    species: list[str],
    fasta_dir: Path,
    busco_out: Path,
    lineage: str,
    out_dir: Path,
    min_fraction: float,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    marker_entries: dict[str, list[tuple[str, str, str]]] = {}
    min_species = max(4, int(len(species) * min_fraction + 0.999999))

    for name in species:
        fasta_index = index_fasta(resolve_species_fasta(fasta_dir, name))
        table = find_full_table(busco_out, name, lineage)
        for hit in parse_busco_table(table):
            if normalize_status(hit["status"]) != "Complete":
                continue
            sequence_id = hit["sequence_id"]
            sequence = fasta_index.get(sequence_id)
            if sequence is None:
                sequence = fasta_index.get(sequence_id.split()[0])
            if sequence is None:
                sequence = fasta_index.get(sequence_id.rsplit("|", 1)[-1])
            if sequence is None:
                raise KeyError(f"{name}: BUSCO sequence {sequence_id!r} not found in FASTA")
            marker_entries.setdefault(hit["busco_id"], []).append((name, sequence_id, sequence))

    written = 0
    with (out_dir / "extracted_marker_summary.tsv").open("w") as summary:
        summary.write("busco_id\tcomplete_species\twritten\n")
        for marker, entries in sorted(marker_entries.items()):
            keep = len(entries) >= min_species
            summary.write(f"{marker}\t{len(entries)}\t{int(keep)}\n")
            if not keep:
                continue
            with (out_dir / f"{marker}.faa").open("w") as handle:
                for name, sequence_id, sequence in sorted(entries):
                    write_fasta(handle, f"{name}|{sequence_id}", sequence)
            written += 1
    print(f"[busco_tree] extracted {written} markers to {out_dir} using min_species={min_species}")


def index_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    header = None
    parts: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    add_fasta_record(records, header, "".join(parts))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        add_fasta_record(records, header, "".join(parts))
    return records


def add_fasta_record(records: dict[str, str], header: str, sequence: str) -> None:
    records[header] = sequence
    token = header.split()[0]
    records[token] = sequence
    if "|" in token:
        records[token.rsplit("|", 1)[-1]] = sequence


def write_fasta(handle, header: str, sequence: str) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), 60):
        handle.write(sequence[start : start + 60] + "\n")


def align_markers(mafft_binary: str, marker_dir: Path, out_dir: Path, threads: int, log_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    marker_files = sorted(marker_dir.glob("*.faa"))
    if not marker_files:
        raise RuntimeError(f"No marker FASTA files found in {marker_dir}")
    print(f"[busco_tree] aligning {len(marker_files)} markers with MAFFT")
    for marker in marker_files:
        out_path = out_dir / f"{marker.stem}.aln"
        log_path = log_dir / f"{marker.stem}.mafft.log"
        command = [mafft_binary, "--thread", str(threads), "--auto", str(marker)]
        with out_path.open("w") as out_handle, log_path.open("w") as log_handle:
            completed = subprocess.run(command, stdout=out_handle, stderr=log_handle, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"MAFFT failed for {marker}; see {log_path}")
    print(f"[busco_tree] marker alignments written to {out_dir}")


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
                name = header.split("|", 1)[0].split()[0]
                by_species[name] = sequence
            for name in species:
                matrix[name].append(by_species.get(name, "-" * length))
            start = cursor
            end = cursor + length - 1
            partitions.write(f"{alignment.stem}\t{start}\t{end}\t{length}\t{len(by_species)}\n")
            cursor = end + 1
    with out_fasta.open("w") as handle:
        for name in species:
            write_fasta(handle, name, "".join(matrix[name]))
    print(f"[busco_tree] supermatrix written to {out_fasta} ({cursor - 1} columns)")


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    header = None
    parts: list[str] = []
    with path.open() as handle:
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


def infer_tree(args, supermatrix: Path, tree_path: Path, log_dir: Path) -> None:
    iqtree = shutil.which(args.iqtree_binary)
    if iqtree:
        prefix = tree_path.parent / "busco_iqtree"
        command = [
            iqtree,
            "-s",
            str(supermatrix),
            "-m",
            "MFP",
            "-B",
            "1000",
            "-T",
            str(args.tree_threads),
            "--prefix",
            str(prefix),
        ]
        log_path = log_dir / "iqtree.log"
        with log_path.open("w") as log:
            completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"IQ-TREE failed; see {log_path}")
        inferred = Path(f"{prefix}.treefile")
        if not inferred.exists():
            raise RuntimeError(f"IQ-TREE finished but {inferred} was not created")
        tree_path.write_text(inferred.read_text())
        return

    fasttree = shutil.which(args.fasttree_binary) or shutil.which(args.fasttree_binary.lower())
    if fasttree:
        command = [fasttree, str(supermatrix)]
        log_path = log_dir / "fasttree.log"
        with tree_path.open("w") as out, log_path.open("w") as log:
            completed = subprocess.run(command, stdout=out, stderr=log, check=False)
        if completed.returncode != 0:
            raise RuntimeError(f"FastTree failed; see {log_path}")
        return

    raise RuntimeError("No tree builder found: need iqtree2 or FastTree/fasttree")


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
