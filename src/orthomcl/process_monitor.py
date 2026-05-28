from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path
from typing import IO, Optional, Sequence, Union


MONITOR_INTERVAL_SECONDS = 60.0


def format_duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f}s"
    minutes, remaining_seconds = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m {remaining_seconds:.1f}s"
    hours, remaining_minutes = divmod(minutes, 60)
    return f"{int(hours)}h {int(remaining_minutes)}m {remaining_seconds:.1f}s"


def _format_kb(value: Optional[int]) -> str:
    if value is None:
        return "n/a"
    if value >= 1024 * 1024:
        return f"{value / (1024 * 1024):.1f}G"
    if value >= 1024:
        return f"{value / 1024:.1f}M"
    return f"{value}K"


def _read_proc_status(pid: int) -> dict[str, str]:
    path = Path("/proc") / str(pid) / "status"
    values: dict[str, str] = {}
    try:
        with path.open("r", encoding="utf-8") as handle:
            for raw_line in handle:
                if ":" not in raw_line:
                    continue
                key, value = raw_line.split(":", 1)
                values[key] = value.strip()
    except OSError:
        pass
    return values


def _status_kb(status: dict[str, str], key: str) -> Optional[int]:
    raw = status.get(key)
    if not raw:
        return None
    fields = raw.split()
    if not fields:
        return None
    try:
        return int(fields[0])
    except ValueError:
        return None


def process_status_text(pid: int) -> str:
    status = _read_proc_status(pid)
    if not status:
        return "status unavailable"
    state = status.get("State", "n/a")
    threads = status.get("Threads", "n/a")
    rss = _format_kb(_status_kb(status, "VmRSS"))
    hwm = _format_kb(_status_kb(status, "VmHWM"))
    return f"state={state}, threads={threads}, memory={rss} used, peak={hwm}"


def run_monitored(
    command: Sequence[Union[str, os.PathLike[str]]],
    *,
    label: str,
    env: Optional[dict[str, str]] = None,
    cwd: Optional[Union[str, os.PathLike[str]]] = None,
    stdin: Optional[IO[bytes]] = None,
    check: bool = True,
    monitor_interval: float = MONITOR_INTERVAL_SECONDS,
) -> subprocess.CompletedProcess[None]:
    cmd = [os.fspath(part) for part in command]
    start = time.perf_counter()
    next_report = start + monitor_interval
    print(f"[orthomclx] {label} started: pid=pending")
    process = subprocess.Popen(cmd, env=env, cwd=cwd, stdin=stdin)
    print(f"[orthomclx] {label} running: pid={process.pid}")
    while True:
        return_code = process.poll()
        now = time.perf_counter()
        if return_code is not None:
            elapsed = now - start
            print(
                f"[orthomclx] {label} finished: rc={return_code}, "
                f"elapsed={format_duration(elapsed)}, {process_status_text(process.pid)}"
            )
            if check and return_code != 0:
                raise subprocess.CalledProcessError(return_code, cmd)
            return subprocess.CompletedProcess(cmd, return_code)
        if now >= next_report:
            print(
                f"[orthomclx] {label} status: elapsed={format_duration(now - start)}, "
                f"{process_status_text(process.pid)}"
            )
            next_report = now + monitor_interval
        time.sleep(min(5.0, max(0.5, next_report - now)))
