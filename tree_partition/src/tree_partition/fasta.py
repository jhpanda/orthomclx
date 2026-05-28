from __future__ import annotations

from pathlib import Path
from typing import Iterator, Optional, Union

from tree_partition.compat import dataclass


@dataclass(slots=True)
class FastaRecord:
    header: str
    sequence: str


def read_fasta_records(path: Union[str, Path]) -> Iterator[FastaRecord]:
    file_path = Path(path)
    header: Optional[str] = None
    sequence_parts: list[str] = []

    with file_path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield FastaRecord(header=header, sequence="".join(sequence_parts))
                header = line[1:]
                sequence_parts = []
            else:
                sequence_parts.append(line)

    if header is not None:
        yield FastaRecord(header=header, sequence="".join(sequence_parts))


def write_fasta_record(handle, header: str, sequence: str, wrap: int = 60) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), wrap):
        handle.write(sequence[start : start + wrap] + "\n")

