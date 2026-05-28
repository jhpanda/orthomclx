from __future__ import annotations

from pathlib import Path
from typing import Iterable


FASTA_SUFFIXES = (".faa", ".fa", ".fasta", ".fna", ".pep")


def read_species_list(path: str | Path) -> list[str]:
    species: list[str] = []
    seen: set[str] = set()
    with Path(path).open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            name = line.split()[0]
            if name in seen:
                raise ValueError(f"Duplicate species '{name}' in {path}:{line_number}")
            seen.add(name)
            species.append(name)
    if not species:
        raise ValueError(f"No species found in {path}")
    return species


def resolve_species_fasta(fasta_dir: str | Path, species: str) -> Path:
    directory = Path(fasta_dir)
    direct = directory / species
    if direct.exists() and direct.is_file():
        return direct
    for suffix in FASTA_SUFFIXES:
        candidate = directory / f"{species}{suffix}"
        if candidate.exists():
            return candidate
    suffixes = ", ".join(FASTA_SUFFIXES)
    raise FileNotFoundError(
        f"Could not find FASTA for species '{species}' in {directory}; tried {suffixes}"
    )


def write_species_list(path: str | Path, species: Iterable[str]) -> None:
    with Path(path).open("w") as handle:
        for name in species:
            handle.write(f"{name}\n")

