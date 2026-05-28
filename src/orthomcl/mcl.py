from __future__ import annotations

import os
import shutil
import shlex
import subprocess
import time
from pathlib import Path
from typing import Optional, Sequence

from orthomcl.compat import dataclass
from orthomcl.process_monitor import run_monitored


@dataclass(slots=True)
class MclRunConfig:
    input_path: Path
    output_path: Path
    inflation: float = 1.5
    threads: Optional[int] = None
    binary: str = "mcl"
    mcxload_binary: str = "mcxload"
    scheme: Optional[int] = None
    resource: Optional[int] = None
    input_parts: Optional[Sequence[Path]] = None
    cat_binary: str = "orthomclx_cat_edges"
    numeric_input: bool = False
    tab_path: Optional[Path] = None
    numeric_domain_size: Optional[int] = None


def format_duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.2f}s"
    minutes, remaining_seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m {remaining_seconds:.2f}s"
    hours, remaining_minutes = divmod(minutes, 60)
    return f"{int(hours)}h {int(remaining_minutes)}m {remaining_seconds:.2f}s"


def resolve_mcl_tool(binary: str, tool_name: str) -> str:
    if binary != tool_name:
        resolved = shutil.which(binary)
        if resolved is None:
            raise FileNotFoundError(
                f"Could not find MCL tool '{binary}' on PATH or as an executable path."
            )
        return resolved

    root = Path(__file__).resolve().parents[2]
    bundled = root / "build" / tool_name
    if bundled.exists() and bundled.is_file() and os.access(bundled, os.X_OK):
        return str(bundled)

    resolved = shutil.which(binary)
    if resolved is None:
        raise FileNotFoundError(
            f"Could not find MCL tool '{tool_name}' on PATH and no bundled build/{tool_name} was found. "
            "Install MCL, vendor it under src/mcl and build it, or pass an explicit binary path."
        )
    return resolved


def resolve_mcl_binary(binary: str) -> str:
    return resolve_mcl_tool(binary, "mcl")


def resolve_mcxload_binary(binary: str) -> str:
    return resolve_mcl_tool(binary, "mcxload")


def resolve_cat_binary(binary: str) -> str:
    return resolve_mcl_tool(binary, "orthomclx_cat_edges")


def path_has_content(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def run_mcl(config: MclRunConfig) -> Path:
    done_marker = Path(str(config.output_path) + ".done")
    if path_has_content(config.output_path) and path_has_content(done_marker):
        print(f"[orthomclx] reusing MCL output from {config.output_path}")
        return config.output_path

    mcl_binary = resolve_mcl_binary(config.binary)
    mcxload_binary = resolve_mcxload_binary(config.mcxload_binary)
    cat_binary = resolve_cat_binary(config.cat_binary) if config.input_parts else None

    config.output_path.parent.mkdir(parents=True, exist_ok=True)
    matrix_path = config.input_path.with_suffix(config.input_path.suffix + ".mci")
    tab_path = config.tab_path or config.input_path.with_suffix(config.input_path.suffix + ".tab")
    abc_input = "-" if config.input_parts else str(config.input_path)

    load_command = [
        mcxload_binary,
        "-123" if config.numeric_input else "-abc",
        abc_input,
        "-ri",
        "max",
        "--write-binary",
    ]
    if config.numeric_input and config.numeric_domain_size is not None:
        load_command.extend(["-123-max", str(config.numeric_domain_size)])
    if not config.numeric_input:
        load_command.extend(["-write-tab", str(tab_path)])
    load_command.extend(["-o", str(matrix_path)])
    stage_start = time.perf_counter()
    if path_has_content(matrix_path):
        print(f"[orthomclx] reusing MCL binary matrix from {matrix_path}")
    else:
        print(f"[orthomclx] loading MCL matrix with mcxload: {shlex.join(load_command)}")
        if config.input_parts:
            assert cat_binary is not None
            cat_command = [cat_binary, *[str(path) for path in config.input_parts]]
            print(f"[orthomclx] streaming MCL edge input with: {shlex.join(cat_command)}")
            cat_process = subprocess.Popen(cat_command, stdout=subprocess.PIPE)
            try:
                assert cat_process.stdout is not None
                run_monitored(load_command, stdin=cat_process.stdout, check=True, label="mcxload")
            finally:
                if cat_process.stdout is not None:
                    cat_process.stdout.close()
            cat_return = cat_process.wait()
            if cat_return != 0:
                raise subprocess.CalledProcessError(cat_return, cat_command)
        else:
            run_monitored(load_command, check=True, label="mcxload")
        print(f"[orthomclx] mcxload complete in {format_duration(time.perf_counter() - stage_start)}")

    mcl_command = [
        mcl_binary,
        str(matrix_path),
        "-use-tab",
        str(tab_path),
        "-I",
        str(config.inflation),
        "-o",
        str(config.output_path),
    ]
    if config.threads is not None and config.threads > 0:
        mcl_command.extend(["-te", str(config.threads)])
    if config.scheme is not None:
        mcl_command.extend(["-scheme", str(config.scheme)])
    if config.resource is not None:
        mcl_command.extend(["-resource", str(config.resource)])

    print(f"[orthomclx] running MCL: {shlex.join(mcl_command)}")
    run_monitored(mcl_command, check=True, label="mcl")
    done_marker.write_text("ok\n", encoding="utf-8")
    return config.output_path
