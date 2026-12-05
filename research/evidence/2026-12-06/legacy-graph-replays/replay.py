"""Verify and replay the preserved stand-alone graph experiments."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


def main() -> int:
    archive = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", help="Run just one original scratch directory.")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=300, help="Seconds per program.")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or args.timeout < 1:
        parser.error("--jobs and --timeout must be positive")
    programs = []
    entries = (archive / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines()
    for entry in entries:
        expected, relative = entry.split("  ", 1)
        source = archive / relative
        if sha256(source.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch: {relative}")
        if source.suffix == ".py" and (args.group is None or source.parent.name == args.group):
            programs.append(source)
    print(f"Verified {len(entries)} captured files.")
    if args.verify_only:
        return 0
    if not programs:
        parser.error(f"no programs found for {args.group!r}")

    def replay(source: Path) -> tuple[Path, str, str]:
        executable = (
            archive / "replay_r275_controls.py"
            if source.relative_to(archive).as_posix() == "snapshot/risk-positive-clone-margin-scratch/check_r275_independent_controls.py"
            else source
        )
        try:
            result = subprocess.run(
                [sys.executable, "-B", executable.name],
                cwd=executable.parent,
                capture_output=True,
                text=True,
                timeout=args.timeout,
                check=False,
            )
        except subprocess.TimeoutExpired:
            return source, "TIMEOUT", f"exceeded {args.timeout} seconds"
        if result.returncode:
            return source, "FAIL", result.stderr.strip() or result.stdout.strip()
        return source, "PASS", result.stdout.strip()

    failures = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for source, verdict, output in pool.map(replay, programs):
            print(f"{verdict} {source.relative_to(archive / 'snapshot').as_posix()}", flush=True)
            if output:
                print(output, flush=True)
            failures += verdict != "PASS"
    print(f"{len(programs) - failures}/{len(programs)} programs exited successfully.")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
