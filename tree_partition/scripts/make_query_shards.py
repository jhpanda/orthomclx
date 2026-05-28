#!/usr/bin/env python3
from __future__ import annotations

import argparse
import heapq
import sys
import time
from dataclasses import dataclass
from pathlib import Path


FASTA_SUFFIXES = (".faa", ".fa", ".fasta", ".fna", ".pep")


@dataclass
class ProteinRecord:
    protein_id: str
    species: str
    sequence: str
    length: int
    cost: int


def main() -> int:
    try:
        sys.stdout.reconfigure(line_buffering=True)
        sys.stderr.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    parser = argparse.ArgumentParser(description="Create balanced protein-level MMseqs query shards.")
    parser.add_argument("--species", required=True, type=Path, help="Species list, one species per line.")
    parser.add_argument("--fasta-dir", required=True, type=Path, help="Directory containing per-species FASTA files.")
    parser.add_argument("--out-dir", required=True, type=Path, help="Output directory for query shard FASTA files.")
    parser.add_argument("--num-shards", type=int, default=200, help="Number of balanced query shards to create.")
    parser.add_argument("--metadata", required=True, type=Path, help="Output TSV describing protein-to-shard assignments.")
    parser.add_argument(
        "--cost-mode",
        choices=("length", "length_squared", "length_low_complexity"),
        default="length",
        help="Protein cost proxy used for balancing shards.",
    )
    args = parser.parse_args()

    if args.num_shards < 1:
        raise SystemExit("--num-shards must be at least 1")

    start = time.perf_counter()
    species = read_species(args.species)
    records = load_proteins(species, args.fasta_dir, args.cost_mode)
    if not records:
        raise SystemExit("No proteins found for requested species")

    assignments = assign_records(records, args.num_shards)
    write_outputs(assignments, args.out_dir, args.metadata)

    shard_costs = [sum(record.cost for record in shard) for shard in assignments]
    shard_lengths = [sum(record.length for record in shard) for shard in assignments]
    nonempty = sum(1 for shard in assignments if shard)
    print(
        "[make_query_shards] wrote "
        f"{len(records)} proteins across {nonempty}/{args.num_shards} shards "
        f"in {time.perf_counter() - start:.2f}s"
    )
    print(
        "[make_query_shards] shard amino acids "
        f"min={min(shard_lengths)} max={max(shard_lengths)} total={sum(shard_lengths)}"
    )
    print(
        "[make_query_shards] shard costs "
        f"min={min(shard_costs)} max={max(shard_costs)} total={sum(shard_costs)}"
    )
    return 0


def read_species(path: Path) -> list[str]:
    species: list[str] = []
    seen: set[str] = set()
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            name = line.split()[0]
            if name in seen:
                raise ValueError(f"Duplicate species {name!r} in {path}:{line_number}")
            seen.add(name)
            species.append(name)
    if not species:
        raise ValueError(f"No species found in {path}")
    return species


def load_proteins(species: list[str], fasta_dir: Path, cost_mode: str) -> list[ProteinRecord]:
    records: list[ProteinRecord] = []
    for species_name in species:
        fasta_path = resolve_species_fasta(fasta_dir, species_name)
        loaded = 0
        for header, sequence in read_fasta(fasta_path):
            token = header.split()[0]
            protein_id = token.rsplit("|", 1)[-1] if "|" in token else token
            full_id = f"{species_name}|{protein_id}"
            length = len(sequence)
            records.append(
                ProteinRecord(
                    protein_id=full_id,
                    species=species_name,
                    sequence=sequence,
                    length=length,
                    cost=protein_cost(sequence, cost_mode),
                )
            )
            loaded += 1
        print(f"[make_query_shards] loaded {loaded} proteins from {species_name}")
    return records


def protein_cost(sequence: str, cost_mode: str) -> int:
    length = len(sequence)
    if cost_mode == "length":
        return length
    if cost_mode == "length_squared":
        return length * length
    if cost_mode == "length_low_complexity":
        if not sequence:
            return 0
        counts: dict[str, int] = {}
        for residue in sequence.upper():
            counts[residue] = counts.get(residue, 0) + 1
        max_fraction = max(counts.values()) / length
        return int(round(length * (1.0 + max_fraction)))
    raise ValueError(f"Unknown cost mode: {cost_mode}")


def assign_records(records: list[ProteinRecord], num_shards: int) -> list[list[ProteinRecord]]:
    shards: list[list[ProteinRecord]] = [[] for _ in range(num_shards)]
    heap: list[tuple[int, int]] = [(0, index) for index in range(num_shards)]
    heapq.heapify(heap)
    for record in sorted(records, key=lambda item: (item.cost, item.length), reverse=True):
        current_cost, shard_id = heapq.heappop(heap)
        shards[shard_id].append(record)
        heapq.heappush(heap, (current_cost + record.cost, shard_id))
    return shards


def write_outputs(assignments: list[list[ProteinRecord]], out_dir: Path, metadata: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    metadata.parent.mkdir(parents=True, exist_ok=True)
    for old_file in out_dir.glob("query_shard_*.faa"):
        old_file.unlink()

    with metadata.open("w") as meta:
        meta.write("protein_id\tspecies\tlength\tshard_id\n")
        for shard_index, records in enumerate(assignments, start=1):
            shard_id = f"{shard_index:06d}"
            shard_path = out_dir / f"query_shard_{shard_id}.faa"
            with shard_path.open("w") as shard:
                for record in records:
                    write_fasta_record(shard, record.protein_id, record.sequence)
                    meta.write(f"{record.protein_id}\t{record.species}\t{record.length}\t{shard_id}\n")


def resolve_species_fasta(fasta_dir: Path, species: str) -> Path:
    direct = fasta_dir / species
    if direct.exists() and direct.is_file():
        return direct
    for suffix in FASTA_SUFFIXES:
        candidate = fasta_dir / f"{species}{suffix}"
        if candidate.exists():
            return candidate
    suffixes = ", ".join(FASTA_SUFFIXES)
    raise FileNotFoundError(f"Could not find FASTA for {species!r} in {fasta_dir}; tried {suffixes}")


def read_fasta(path: Path):
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        yield header, "".join(parts)


def write_fasta_record(handle, header: str, sequence: str) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), 60):
        handle.write(sequence[start : start + 60] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
