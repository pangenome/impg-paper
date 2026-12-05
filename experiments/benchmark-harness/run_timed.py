#!/usr/bin/env python3
"""Run a command under `/usr/bin/time -v` and record what it cost.

The point is that every number in the paper comes with the wall time, the peak
resident set size, the exit code and the identity of the binary that produced
it. Without the last one a rebuild silently changes the measurement.

Usage:
    run_timed.py OUT.json -- impg query -a idx -r chr1:1-1000 -d 1000 -o bed

`OUT.json` receives:

    {
      "argv": [...],
      "cwd": "/abs/path",
      "executable": "/abs/path/impg",
      "executable_sha256": "…" | null,
      "exit_code": 0,
      "wall_seconds": 12.34,
      "user_seconds": 10.0,
      "system_seconds": 1.2,
      "max_rss_kb": 123456,
      "stdout_lines": 42,
      "stderr_lines": 3,
      "stdout_path": "...", "stderr_path": "..."
    }

Stdout and stderr go to `<OUT.json>.stdout` and `<OUT.json>.stderr`.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time


TIME_BIN = "/usr/bin/time"


def sha256_of(path):
    """Hash the file a command runs, so a rebuild cannot hide."""
    try:
        with open(path, "rb") as handle:
            digest = hashlib.sha256()
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
            return digest.hexdigest()
    except OSError:
        return None


def parse_time_output(text):
    """Turn the `-v` report into numbers, tolerating the alternate formats."""
    out = {}
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)", text)
    if wall:
        out["wall_seconds"] = hms_to_seconds(wall.group(1))
    for key, field in [
        (r"User time \(seconds\):\s*(\S+)", "user_seconds"),
        (r"System time \(seconds\):\s*(\S+)", "system_seconds"),
    ]:
        match = re.search(key, text)
        if match:
            out[field] = float(match.group(1))
    rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    if rss:
        out["max_rss_kb"] = int(rss.group(1))
    return out


def hms_to_seconds(value):
    parts = value.split(":")
    seconds = 0.0
    for part in parts:
        seconds = seconds * 60 + float(part)
    return seconds


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", help="JSON file to write")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="command, after --")
    args = parser.parse_args(argv)

    command = args.command
    if command and command[0] == "--":
        command = command[1:]
    if not command:
        parser.error("no command given (write it after --)")

    if not os.path.exists(TIME_BIN):
        sys.exit(f"error: {TIME_BIN} is not installed; it provides the peak RSS")

    stdout_path = args.output + ".stdout"
    stderr_path = args.output + ".stderr"
    time_path = args.output + ".time"

    # `time -v` writes its report to its own stderr, so the command's stderr is
    # redirected to a file and only the report reaches our stderr.
    # Wall time comes from this process's monotonic clock: `time -v` reports
    # hundredths, which reads as 0.00 for anything quick.
    started = time.monotonic()
    with open(stdout_path, "wb") as out, open(stderr_path, "wb") as err:
        completed = subprocess.run(
            [TIME_BIN, "-v", "-o", time_path] + command,
            stdout=out,
            stderr=err,
        )
    wall_seconds = time.monotonic() - started

    with open(time_path, "r", errors="replace") as handle:
        time_text = handle.read()
    try:
        os.unlink(time_path)
    except OSError:
        pass

    executable = shutil.which(command[0]) or command[0]
    record = {
        "argv": command,
        "cwd": os.getcwd(),
        "executable": executable,
        "executable_sha256": sha256_of(executable) if os.path.isfile(executable) else None,
        "exit_code": completed.returncode,
        "wall_seconds": round(wall_seconds, 3),
        "stdout_path": os.path.abspath(stdout_path),
        "stderr_path": os.path.abspath(stderr_path),
    }
    measured = parse_time_output(time_text)
    # Keep the values `time -v` reports, but not its wall time: ours is finer.
    measured.pop("wall_seconds", None)
    record.update(measured)
    for name, path in [("stdout_lines", stdout_path), ("stderr_lines", stderr_path)]:
        with open(path, "rb") as handle:
            record[name] = sum(1 for _ in handle)

    with open(args.output, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")

    missing = [k for k in ("max_rss_kb",) if k not in record]
    if missing:
        print(f"warning: could not read {', '.join(missing)} from {TIME_BIN} -v", file=sys.stderr)

    return completed.returncode


if __name__ == "__main__":
    sys.exit(main())
