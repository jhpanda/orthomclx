from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from tree_partition.busco import find_full_table, normalize_status, parse_full_table
from tree_partition.fasta import FastaRecord, read_fasta_records, write_fasta_record
from tree_partition.species import resolve_species_fasta


def write_species_from_fasta_dir(fasta_dir: str | Path, out_path: str | Path) -> list[str]:
    directory = Path(fasta_dir)
    names = []
    for path in sorted(directory.iterdir()):
        if path.name.startswith(".") or not path.is_file():
            continue
        if path.suffix.lower() in {".faa", ".fa", ".fasta", ".fna", ".pep"}:
            names.append(path.stem)
    if not names:
        raise ValueError(f"No FASTA files found in {directory}")
    with Path(out_path).open("w") as handle:
        for name in names:
            handle.write(f"{name}\n")
    return names


def extract_single_copy_markers(
    species: list[str],
    fasta_dir: str | Path,
    busco_out: str | Path,
    lineage: str,
    out_dir: str | Path,
    min_species: int = 4,
    min_fraction: float = 0.0,
) -> None:
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sequences_by_marker: dict[str, list[tuple[str, str, str]]] = defaultdict(list)

    min_required = max(min_species, int(len(species) * min_fraction + 0.999999))
    print(
        f"[tree_partition] extracting BUSCO single-copy markers "
        f"min_species={min_required}/{len(species)}"
    )

    for species_name in species:
        fasta_records = index_fasta_by_id(resolve_species_fasta(fasta_dir, species_name))
        table = find_full_table(busco_out, species_name, lineage)
        for hit in parse_full_table(table, species_name):
            if normalize_status(hit.status) != "Complete":
                continue
            record = fasta_records.get(hit.sequence_id)
            if record is None:
                raise KeyError(
                    f"BUSCO sequence '{hit.sequence_id}' for {species_name}/{hit.busco_id} "
                    f"was not found in {resolve_species_fasta(fasta_dir, species_name)}"
                )
            sequences_by_marker[hit.busco_id].append((species_name, hit.sequence_id, record.sequence))

    written = 0
    skipped = 0
    summary_path = output_dir / "extracted_marker_summary.tsv"
    with summary_path.open("w") as summary:
        summary.write("busco_id\tcomplete_species\twritten\n")
        for marker_id in sorted(sequences_by_marker):
            entries = sorted(sequences_by_marker[marker_id], key=lambda item: item[0])
            keep = len(entries) >= min_required
            summary.write(f"{marker_id}\t{len(entries)}\t{int(keep)}\n")
            if not keep:
                skipped += 1
                continue
            marker_path = output_dir / f"{marker_id}.faa"
            with marker_path.open("w") as handle:
                for species_name, sequence_id, sequence in entries:
                    write_fasta_record(handle, f"{species_name}|{sequence_id}", sequence)
            written += 1

    print(
        f"[tree_partition] wrote {written} marker FASTA files to {output_dir} "
        f"({skipped} skipped); summary={summary_path}"
    )


def build_supermatrix(
    species: list[str],
    aligned_marker_dir: str | Path,
    out_fasta: str | Path,
    partitions_path: str | Path,
) -> None:
    align_dir = Path(aligned_marker_dir)
    marker_files = sorted(
        path for path in align_dir.iterdir() if path.is_file() and path.suffix.lower() in {".aln", ".faa", ".fa", ".fasta"}
    )
    if not marker_files:
        raise ValueError(f"No aligned marker FASTA files found in {align_dir}")

    matrix: dict[str, list[str]] = {name: [] for name in species}
    cursor = 1
    with Path(partitions_path).open("w") as partitions:
        partitions.write("marker\tstart\tend\tlength\tpresent_species\n")
        for marker_path in marker_files:
            marker_id = marker_path.stem
            records = list(read_fasta_records(marker_path))
            if not records:
                continue
            lengths = {len(record.sequence) for record in records}
            if len(lengths) != 1:
                raise ValueError(f"Alignment {marker_path} has unequal sequence lengths: {sorted(lengths)}")
            marker_length = lengths.pop()
            by_species: dict[str, str] = {}
            for record in records:
                species_name = record.header.split("|", 1)[0].split()[0]
                if species_name in by_species:
                    raise ValueError(f"Duplicate species '{species_name}' in alignment {marker_path}")
                by_species[species_name] = record.sequence
            for species_name in species:
                matrix[species_name].append(by_species.get(species_name, "-" * marker_length))
            start = cursor
            end = cursor + marker_length - 1
            partitions.write(f"{marker_id}\t{start}\t{end}\t{marker_length}\t{len(by_species)}\n")
            cursor = end + 1

    with Path(out_fasta).open("w") as handle:
        for species_name in species:
            write_fasta_record(handle, species_name, "".join(matrix[species_name]), wrap=80)
    print(
        f"[tree_partition] wrote supermatrix {out_fasta} with {len(species)} species "
        f"and {cursor - 1} columns"
    )


def write_tree_script(
    script_path: str | Path,
    species_file: str | Path,
    fasta_dir: str | Path,
    run_dir: str | Path,
    lineage: str = "eukaryota_odb12",
    busco_threads: int = 8,
    busco_jobs: int = 4,
    mafft_threads: int = 4,
    tree_threads: int = 8,
) -> None:
    script = f"""#!/usr/bin/env bash
set -euo pipefail

species_file="{species_file}"
fasta_dir="{fasta_dir}"
run_dir="{run_dir}"
lineage="{lineage}"

mkdir -p "$run_dir"

echo "[tree_partition] running BUSCO"
tree-partition busco \\
  --species "$species_file" \\
  --fasta-dir "$fasta_dir" \\
  --out "$run_dir/busco_out" \\
  --lineage "$lineage" \\
  --threads {busco_threads} \\
  --jobs {busco_jobs}

echo "[tree_partition] summarizing BUSCO"
tree-partition summarize-busco \\
  --species "$species_file" \\
  --busco-out "$run_dir/busco_out" \\
  --lineage "$lineage" \\
  --out "$run_dir/markers"

echo "[tree_partition] extracting single-copy markers"
tree-partition extract-markers \\
  --species "$species_file" \\
  --fasta-dir "$fasta_dir" \\
  --busco-out "$run_dir/busco_out" \\
  --lineage "$lineage" \\
  --out "$run_dir/marker_fastas" \\
  --min-fraction 0.5

echo "[tree_partition] aligning markers with MAFFT"
mkdir -p "$run_dir/marker_alignments"
for marker in "$run_dir"/marker_fastas/*.faa; do
  base="$(basename "$marker" .faa)"
  mafft --thread {mafft_threads} --auto "$marker" > "$run_dir/marker_alignments/$base.aln"
done

echo "[tree_partition] building supermatrix"
tree-partition build-supermatrix \\
  --species "$species_file" \\
  --aligned-marker-dir "$run_dir/marker_alignments" \\
  --out "$run_dir/busco_supermatrix.faa" \\
  --partitions "$run_dir/busco_partitions.tsv"

echo "[tree_partition] inferring species tree"
if command -v iqtree2 >/dev/null 2>&1; then
  iqtree2 -s "$run_dir/busco_supermatrix.faa" -m MFP -B 1000 -T {tree_threads} --prefix "$run_dir/busco_iqtree"
  cp "$run_dir/busco_iqtree.treefile" "$run_dir/species_tree.nwk"
elif command -v FastTree >/dev/null 2>&1; then
  FastTree "$run_dir/busco_supermatrix.faa" > "$run_dir/species_tree.nwk"
elif command -v fasttree >/dev/null 2>&1; then
  fasttree "$run_dir/busco_supermatrix.faa" > "$run_dir/species_tree.nwk"
else
  echo "Neither iqtree2 nor FastTree/fasttree was found on PATH" >&2
  exit 1
fi

echo "[tree_partition] species tree written to $run_dir/species_tree.nwk"
"""
    path = Path(script_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(script)
    path.chmod(0o755)
    print(f"[tree_partition] wrote tree workflow script to {path}")


def index_fasta_by_id(path: str | Path) -> dict[str, FastaRecord]:
    records: dict[str, FastaRecord] = {}
    for record in read_fasta_records(path):
        full_id = record.header
        first_token = record.header.split()[0]
        records[full_id] = record
        records[first_token] = record
        if "|" in first_token:
            records[first_token.rsplit("|", 1)[-1]] = record
    return records

