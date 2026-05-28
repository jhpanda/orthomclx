from __future__ import annotations

import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Optional

from tree_partition.compat import dataclass
from tree_partition.species import resolve_species_fasta
from tree_partition.timing import format_duration


@dataclass(slots=True)
class BuscoRunConfig:
    species: list[str]
    fasta_dir: Path
    out_dir: Path
    lineage: str = "eukaryota_odb12"
    threads: int = 1
    jobs: int = 1
    busco_binary: str = "busco"
    force: bool = False
    offline: bool = False
    download_path: Optional[Path] = None


@dataclass(slots=True)
class BuscoRunResult:
    species: str
    fasta_path: Path
    out_dir: Path
    log_path: Path
    return_code: int
    seconds: float


@dataclass(slots=True)
class BuscoHit:
    species: str
    busco_id: str
    status: str
    sequence_id: str
    score: Optional[float]
    length: Optional[int]
    description: str = ""


def busco_species_dir(busco_out: str | Path, species: str) -> Path:
    return Path(busco_out) / species


def find_full_table(busco_out: str | Path, species: str, lineage: str) -> Path:
    species_dir = busco_species_dir(busco_out, species)
    exact = species_dir / f"run_{lineage}" / "full_table.tsv"
    if exact.exists():
        return exact
    matches = sorted(species_dir.glob("run_*/full_table.tsv"))
    if len(matches) == 1:
        return matches[0]
    if not matches:
        raise FileNotFoundError(f"No BUSCO full_table.tsv found for species '{species}' in {species_dir}")
    raise FileNotFoundError(
        f"Multiple BUSCO run directories found for species '{species}'. "
        f"Pass the matching lineage explicitly. Candidates: {', '.join(str(path) for path in matches)}"
    )


def parse_full_table(path: str | Path, species: str) -> list[BuscoHit]:
    hits: list[BuscoHit] = []
    with Path(path).open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            busco_id = fields[0]
            status = fields[1]
            sequence_id = fields[2] if len(fields) > 2 else ""
            score = _parse_float(fields[3]) if len(fields) > 3 else None
            length = _parse_int(fields[4]) if len(fields) > 4 else None
            description = fields[-1] if len(fields) > 5 else ""
            hits.append(
                BuscoHit(
                    species=species,
                    busco_id=busco_id,
                    status=status,
                    sequence_id=sequence_id,
                    score=score,
                    length=length,
                    description=description,
                )
            )
    return hits


def run_busco_batch(config: BuscoRunConfig) -> list[BuscoRunResult]:
    config.out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = config.out_dir / "_logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    jobs = max(1, config.jobs)

    print(
        f"[tree_partition] running BUSCO lineage={config.lineage} "
        f"species={len(config.species)} jobs={jobs} threads_per_job={config.threads}"
    )
    start = time.perf_counter()
    results: list[BuscoRunResult] = []
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = [
            executor.submit(run_busco_for_species, config, species, log_dir)
            for species in config.species
        ]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            status = "ok" if result.return_code == 0 else f"failed:{result.return_code}"
            print(
                f"[tree_partition] BUSCO {status} {result.species} "
                f"in {format_duration(result.seconds)}"
            )

    failures = [result for result in results if result.return_code != 0]
    print(
        f"[tree_partition] BUSCO batch finished in {format_duration(time.perf_counter() - start)} "
        f"({len(results) - len(failures)} ok, {len(failures)} failed)"
    )
    if failures:
        failed = ", ".join(result.species for result in failures[:10])
        raise RuntimeError(f"BUSCO failed for {len(failures)} species: {failed}")
    return sorted(results, key=lambda item: item.species)


def run_busco_for_species(config: BuscoRunConfig, species: str, log_dir: Path) -> BuscoRunResult:
    fasta_path = resolve_species_fasta(config.fasta_dir, species)
    log_path = log_dir / f"{species}.busco.log"
    command = [
        config.busco_binary,
        "-i",
        str(fasta_path),
        "-m",
        "proteins",
        "-l",
        config.lineage,
        "-o",
        species,
        "--out_path",
        str(config.out_dir),
        "-c",
        str(config.threads),
    ]
    if config.force:
        command.append("--force")
    if config.offline:
        command.append("--offline")
    if config.download_path is not None:
        command.extend(["--download_path", str(config.download_path)])

    start = time.perf_counter()
    with log_path.open("w") as log_handle:
        log_handle.write(" ".join(command) + "\n")
        log_handle.flush()
        completed = subprocess.run(
            command,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return BuscoRunResult(
        species=species,
        fasta_path=fasta_path,
        out_dir=busco_species_dir(config.out_dir, species),
        log_path=log_path,
        return_code=completed.returncode,
        seconds=time.perf_counter() - start,
    )


def summarize_busco(
    species: list[str],
    busco_out: str | Path,
    lineage: str,
    out_dir: str | Path,
) -> None:
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    hits_by_species: dict[str, list[BuscoHit]] = {}
    all_buscos: set[str] = set()
    for name in species:
        table = find_full_table(busco_out, name, lineage)
        hits = parse_full_table(table, name)
        hits_by_species[name] = hits
        all_buscos.update(hit.busco_id for hit in hits)

    marker_ids = sorted(all_buscos)
    write_status_matrix(output_dir / "busco_status_matrix.tsv", species, marker_ids, hits_by_species)
    write_single_copy_table(output_dir / "single_copy_markers.tsv", species, marker_ids, hits_by_species)
    write_marker_occupancy(output_dir / "marker_occupancy.tsv", species, marker_ids, hits_by_species)
    write_species_summary(output_dir / "species_busco_summary.tsv", species, hits_by_species)
    print(f"[tree_partition] wrote BUSCO marker summaries to {output_dir}")


def write_status_matrix(
    path: Path,
    species: list[str],
    marker_ids: list[str],
    hits_by_species: dict[str, list[BuscoHit]],
) -> None:
    status_by_species = {
        name: {hit.busco_id: normalize_status(hit.status) for hit in hits}
        for name, hits in hits_by_species.items()
    }
    with path.open("w") as handle:
        handle.write("species\t" + "\t".join(marker_ids) + "\n")
        for name in species:
            row = [status_by_species.get(name, {}).get(marker_id, "Missing") for marker_id in marker_ids]
            handle.write(name + "\t" + "\t".join(row) + "\n")


def write_single_copy_table(
    path: Path,
    species: list[str],
    marker_ids: list[str],
    hits_by_species: dict[str, list[BuscoHit]],
) -> None:
    single_by_species: dict[str, dict[str, str]] = {}
    for name, hits in hits_by_species.items():
        entries: dict[str, str] = {}
        for hit in hits:
            if normalize_status(hit.status) == "Complete":
                entries[hit.busco_id] = hit.sequence_id
        single_by_species[name] = entries

    with path.open("w") as handle:
        handle.write("busco_id\tspecies\tsequence_id\n")
        for marker_id in marker_ids:
            for name in species:
                sequence_id = single_by_species.get(name, {}).get(marker_id)
                if sequence_id:
                    handle.write(f"{marker_id}\t{name}\t{sequence_id}\n")


def write_marker_occupancy(
    path: Path,
    species: list[str],
    marker_ids: list[str],
    hits_by_species: dict[str, list[BuscoHit]],
) -> None:
    status_by_species = {
        name: {hit.busco_id: normalize_status(hit.status) for hit in hits}
        for name, hits in hits_by_species.items()
    }
    with path.open("w") as handle:
        handle.write("busco_id\tcomplete\tduplicated\tfragmented\tmissing\tcomplete_fraction\n")
        for marker_id in marker_ids:
            counts = {"Complete": 0, "Duplicated": 0, "Fragmented": 0, "Missing": 0}
            for name in species:
                status = status_by_species.get(name, {}).get(marker_id, "Missing")
                counts[status] = counts.get(status, 0) + 1
            complete_fraction = counts["Complete"] / len(species) if species else 0.0
            handle.write(
                f"{marker_id}\t{counts['Complete']}\t{counts['Duplicated']}\t"
                f"{counts['Fragmented']}\t{counts['Missing']}\t{complete_fraction:.6f}\n"
            )


def write_species_summary(path: Path, species: list[str], hits_by_species: dict[str, list[BuscoHit]]) -> None:
    with path.open("w") as handle:
        handle.write("species\tcomplete\tduplicated\tfragmented\tmissing\ttotal_markers\n")
        for name in species:
            counts = {"Complete": 0, "Duplicated": 0, "Fragmented": 0, "Missing": 0}
            for hit in hits_by_species.get(name, []):
                status = normalize_status(hit.status)
                counts[status] = counts.get(status, 0) + 1
            total = sum(counts.values())
            handle.write(
                f"{name}\t{counts['Complete']}\t{counts['Duplicated']}\t"
                f"{counts['Fragmented']}\t{counts['Missing']}\t{total}\n"
            )


def normalize_status(status: str) -> str:
    normalized = status.strip().lower().replace("_", " ").replace("-", " ")
    if "duplicated" in normalized:
        return "Duplicated"
    if "fragmented" in normalized:
        return "Fragmented"
    if "missing" in normalized:
        return "Missing"
    if "complete" in normalized:
        return "Complete"
    return status.strip() or "Missing"


def _parse_float(value: str) -> Optional[float]:
    try:
        return float(value)
    except ValueError:
        return None


def _parse_int(value: str) -> Optional[int]:
    try:
        return int(value)
    except ValueError:
        return None

