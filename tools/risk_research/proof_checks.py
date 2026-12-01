"""Check finite asymptotic-risk claims with independent exact calculations."""

import argparse
import hashlib
import json
import sys
from dataclasses import asdict
from fractions import Fraction
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import cast

from .__main__ import integer_list
from .exact import Case, atomic_json, fraction_record, provenance, record_fraction, run_case, source_fingerprint
from .graph_risk import closed_form, gram_reference, rational, read_graph
from .saved_records import canonical_json

SCHEMA = "skeleton-risk-finite-check-v1"


def simplex_rows(
    cases: list[Case], expected: Fraction | None, cache: Path, timeout: float, metadata: dict[str, object]
) -> list[dict[str, object]]:
    """Compare scalar and Gram results for each requested simplex case."""
    rows = []
    for case in cases:
        scalar, gram = (
            run_case(
                Case(case.vertices, case.degree, case.skeleton, oracle),
                cache, metadata, timeout=timeout, role="validation",
            )
            for oracle in ("scalar", "gram")
        )
        coordinates = asdict(case)
        del coordinates["oracle"]
        row = {**coordinates, "scalar": scalar.get("value"), "gram": gram.get("value")}
        if expected is not None:
            row["expected"] = fraction_record(expected)
        failures = {
            oracle: result
            for oracle, result in (("scalar", scalar), ("gram", gram))
            if result["status"] != "exact"
        }
        if failures:
            row.update(status="unavailable", failures=failures)
        else:
            # run_case emits a validated fraction record for each exact result.
            observed = record_fraction(cast("dict[str, str]", scalar["value"]))
            gram_value = record_fraction(cast("dict[str, str]", gram["value"]))
            matches = observed == gram_value and (expected is None or observed == expected)
            row["status"] = "agrees" if matches else "mismatch"
        rows.append(row)
    return rows


def unique_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    """Reject duplicate keys in a JSON input."""
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("JSON input contains duplicate object keys")
    return result


def graph_rows(document: object) -> list[dict[str, object]]:
    """Compare the graph theorem against Bernstein Gram elimination."""
    graph = read_graph(document)
    formula, reference = closed_form(graph), gram_reference(graph)
    rows: list[dict[str, object]] = []
    for cell in dict.fromkeys((*formula, *reference)):
        claimed, computed = formula.get(cell), reference.get(cell)
        rows.append({
            "cell": cell,
            "closed_form": fraction_record(claimed) if claimed is not None else None,
            "gram": fraction_record(computed) if computed is not None else None,
            "status": "agrees" if claimed == computed else "mismatch",
        })
    return rows


def report_status(rows: list[dict[str, object]]) -> str:
    """Give exact counterexamples precedence over unavailable cases."""
    statuses = {row["status"] for row in rows}
    for status in ("mismatch", "unavailable"):
        if status in statuses:
            return status
    return "agrees"


def replay_report(raw: bytes, timeout: float, metadata: dict[str, object]) -> tuple[dict[str, object], int]:
    """Recompute saved mathematical results with a fresh cache."""
    saved = json.loads(raw, object_pairs_hook=unique_keys)
    if not isinstance(saved, dict) or saved.get("schema") != SCHEMA:
        raise ValueError("unsupported finite check report schema")
    canonical_json(saved)
    rows = saved.get("checks")
    if not isinstance(rows, list) or not rows or any(
        not isinstance(row, dict) or row.get("status") not in ("agrees", "mismatch") for row in rows
    ):
        raise ValueError("replay requires at least one check and complete exact results")
    if saved.get("status") != report_status(rows):
        raise ValueError("saved report status conflicts with its checks")
    kind = saved.get("kind")
    if kind == "simplex":
        cases = [Case(row["vertices"], row["degree"], row["skeleton"]) for row in rows]
        if len(set(cases)) != len(cases) or len({case.vertices for case in cases}) != 1:
            raise ValueError("expected distinct simplex cases at a single vertex count")
        expected = None
        if any("expected" in row for row in rows):
            if len(rows) != 1:
                raise ValueError("a saved expected value requires exactly one simplex case")
            expected = record_fraction(rows[0]["expected"])
        with TemporaryDirectory(prefix="risk-finite-replay-") as temporary:
            actual = simplex_rows(cases, expected, Path(temporary), timeout, metadata)
    elif kind == "graph":
        actual = graph_rows(saved.get("graph"))
    else:
        raise ValueError("unsupported finite check report kind")

    unavailable = [index for index, row in enumerate(actual) if row["status"] == "unavailable"]
    if unavailable:
        raise ValueError(f"could not recompute exact checks at row indices {unavailable}")
    differences = [
        {"index": index, "saved": previous, "recomputed": current}
        for index, (previous, current) in enumerate(zip_longest(rows, actual))
        if canonical_json(previous) != canonical_json(current)
    ]
    reproduced = not differences
    return {
        "schema": "skeleton-risk-finite-replay-v1",
        "kind": kind,
        "status": "reproduced" if reproduced else "changed",
        "record_sha256": hashlib.sha256(raw).hexdigest(),
        "saved_status": saved["status"],
        "recomputed_status": report_status(actual),
        "saved_check_count": len(rows),
        "recomputed_check_count": len(actual),
        "differences": differences,
        "saved_git_sha": saved.get("git_sha"),
        "saved_source_fingerprint": saved.get("source_fingerprint"),
        "same_source_fingerprint": saved.get("source_fingerprint") == metadata["source_fingerprint"],
        **metadata,
    }, int(not reproduced)


def main(argv: list[str] | None = None) -> int:
    """Emit a finite check report and return a status suitable for automation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="also save the JSON report atomically")
    commands = parser.add_subparsers(dest="kind", required=True)
    simplex = commands.add_parser("simplex", help="compare the scalar and Gram simplex oracles")
    simplex.add_argument("--vertices", type=int, required=True)
    simplex.add_argument("--degrees", type=integer_list, required=True)
    simplex.add_argument("--skeletons", type=integer_list, default=[0])
    simplex.add_argument("--expected", help="proposed exact coefficient for a single case")
    simplex.add_argument("--cache", type=Path, default=Path(".research/skeleton-risk/cache"))
    simplex.add_argument("--timeout", type=float, default=60, help="seconds per oracle and case")
    graph = commands.add_parser("graph", help="compare the graph closed form with Gram elimination")
    graph.add_argument("input", type=Path)
    replay = commands.add_parser("replay", help="recompute a saved finite check report without its cache")
    replay.add_argument("input", type=Path)
    replay.add_argument("--timeout", type=float, default=60, help="seconds per simplex oracle and case")
    arguments = parser.parse_args(argv)
    try:
        metadata = provenance()
        if arguments.kind != "simplex" and arguments.output and arguments.output.resolve() == arguments.input.resolve():
            raise ValueError("the output path must differ from the input")
        if arguments.kind == "replay":
            report, code = replay_report(arguments.input.read_bytes(), arguments.timeout, metadata)
        elif arguments.kind == "simplex":
            cases = [
                Case(arguments.vertices, degree, skeleton)
                for degree in arguments.degrees
                for skeleton in arguments.skeletons
            ]
            if arguments.expected is not None and len(cases) != 1:
                raise ValueError("--expected requires exactly one degree and one skeleton")
            expected = rational(arguments.expected) if arguments.expected is not None else None
            extra = {}
            rows = simplex_rows(cases, expected, arguments.cache, arguments.timeout, metadata)
        else:
            raw = arguments.input.read_bytes()
            document = json.loads(raw, object_pairs_hook=unique_keys)
            extra = {"graph": document, "graph_sha256": hashlib.sha256(raw).hexdigest()}
            rows = graph_rows(document)
        if source_fingerprint() != metadata["source_fingerprint"]:
            raise ValueError("source changed during the check; retry the run")
        if arguments.kind != "replay":
            status = report_status(rows)
            report = {"schema": SCHEMA, "kind": arguments.kind, "status": status, "checks": rows, **metadata, **extra}
            code = {"agrees": 0, "mismatch": 1, "unavailable": 2}[status]
        if arguments.output:
            atomic_json(arguments.output, report)
        print(json.dumps(report, indent=2, sort_keys=True))
        return code
    except (ValueError, OSError, ZeroDivisionError, ImportError, KeyError, TypeError) as error:
        print(f"proof check error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
