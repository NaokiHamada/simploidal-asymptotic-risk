"""Exercise the finite proof-check entry points and their failure reports."""

import json
from fractions import Fraction
from pathlib import Path

import pytest

from tools.risk_research import proof_checks
from tools.risk_research.exact import record_fraction
from tools.risk_research.graph_risk import closed_form, gram_reference, read_graph

EXAMPLE = Path(proof_checks.__file__).with_name("examples") / "mixed_multigraph.json"


@pytest.mark.parametrize("degree", range(1, 9))
def test_shared_vertex_innovation_on_a_loop(degree):
    graph = read_graph({"vertex_weights": [0], "edges": [{"endpoints": [0, 0], "degree": degree, "weight": 1}]})
    expected = {"vertex:0": Fraction(1, (degree // 2 + 1) * (2 * (degree // 2) + 1))}
    if degree > 1:
        expected["edge:0"] = Fraction(degree - 1)
    assert gram_reference(graph) == closed_form(graph) == expected


def test_graph_report_and_cross_term_mutation(tmp_path, capsys, monkeypatch):
    output = tmp_path / "report.json"
    arguments = ["--output", str(output), "graph", str(EXAMPLE)]
    assert proof_checks.main(arguments) == 0
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report == json.loads(capsys.readouterr().out)
    assert {row["cell"]: record_fraction(row["gram"]) for row in report["checks"]} == {
        "vertex:0": Fraction(43, 192), "vertex:1": Fraction(31, 192), "vertex:2": Fraction(1, 8),
        "edge:1": Fraction(1, 8), "edge:2": Fraction(1, 8), "edge:3": Fraction(1, 2),
    }

    def without_loop_cross_terms(graph):
        formula = closed_form(graph)
        for edge in graph.edges:
            left, right = edge.endpoints
            if left == right:
                degree = edge.degree
                cross = Fraction((-1) ** (degree - 1), degree * (degree + 1) * (degree + 2))
                formula[f"vertex:{left}"] -= 2 * edge.weight * cross
        return formula

    monkeypatch.setattr(proof_checks, "closed_form", without_loop_cross_terms)
    assert proof_checks.main(arguments) == 1
    report = json.loads(output.read_text(encoding="utf-8"))
    assert [row["cell"] for row in report["checks"] if row["status"] == "mismatch"] == ["vertex:1"]


def test_zero_evaluation_weight_keeps_active_graph_stage():
    graph = read_graph({"vertex_weights": [1, 0], "edges": [{"endpoints": [0, 1], "degree": 2, "weight": 0}]})
    assert gram_reference(graph) == closed_form(graph) == {"vertex:0": 1, "vertex:1": 0, "edge:0": 0}


@pytest.mark.parametrize("weights", [[1.0], [True], ["1/0"], ["1/2"], [-1, 2]])
def test_invalid_graph_measures_fail(weights, tmp_path, capsys):
    path = tmp_path / "graph.json"
    path.write_text(json.dumps({"vertex_weights": weights, "edges": []}), encoding="utf-8")
    assert proof_checks.main(["graph", str(path)]) == 2
    result = capsys.readouterr()
    assert not result.out and "proof check error" in result.err


def test_simplex_claim_and_unavailable_oracle(tmp_path, capsys, monkeypatch):
    arguments = ["simplex", "--vertices", "2", "--degrees", "1", "--cache", str(tmp_path)]
    assert proof_checks.main([*arguments, "--expected", "4/3"]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "agrees"
    assert proof_checks.main([*arguments, "--expected", "2/3"]) == 1
    report = json.loads(capsys.readouterr().out)
    row, = report["checks"]
    assert record_fraction(row["scalar"]) == record_fraction(row["gram"]) == Fraction(4, 3)
    assert record_fraction(row["expected"]) == Fraction(2, 3)

    monkeypatch.setattr(proof_checks, "run_case", lambda *args, **kwargs: {"status": "timeout"})
    assert proof_checks.main(arguments) == 2
    row, = json.loads(capsys.readouterr().out)["checks"]
    assert row["status"] == "unavailable"
    assert row["scalar"] is row["gram"] is None
    assert row["failures"]["gram"]["status"] == "timeout"


def test_replay_graph_reports_changed_and_missing_rows(tmp_path, capsys):
    path = tmp_path / "graph-check.json"
    assert proof_checks.main(["--output", str(path), "graph", str(EXAMPLE)]) == 0
    capsys.readouterr()
    raw = path.read_bytes()
    assert proof_checks.main(["replay", str(path)]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "reproduced"
    assert path.read_bytes() == raw

    report = json.loads(raw)
    report["checks"][0]["gram"]["numerator"] = "0"
    report["checks"].pop()
    path.write_text(json.dumps(report), encoding="utf-8")
    assert proof_checks.main(["replay", str(path)]) == 1
    replay = json.loads(capsys.readouterr().out)
    first, missing = replay["differences"]
    assert first["index"] == 0
    assert record_fraction(first["recomputed"]["gram"]) == Fraction(43, 192)
    assert missing["saved"] is None and missing["recomputed"]["cell"] == "edge:3"


def test_replay_simplex_recomputes_a_saved_counterexample(tmp_path, capsys, monkeypatch):
    path = tmp_path / "simplex-check.json"
    cache = tmp_path / "original-cache"
    arguments = ["simplex", "--vertices", "2", "--degrees", "1", "--expected", "2/3", "--cache", str(cache)]
    assert proof_checks.main(["--output", str(path), *arguments]) == 1
    capsys.readouterr()

    report = json.loads(path.read_bytes())
    report["source_fingerprint"] = "previous-checkout"
    path.write_text(json.dumps(report), encoding="utf-8")
    original_run_case = proof_checks.run_case
    replayed_oracles = []

    def run_fresh(case, cache_dir, metadata, **kwargs):
        assert cache_dir != cache and not list(cache_dir.rglob(f"*-{case.oracle}.json"))
        replayed_oracles.append(case.oracle)
        return original_run_case(case, cache_dir, metadata, **kwargs)

    monkeypatch.setattr(proof_checks, "run_case", run_fresh)
    assert proof_checks.main(["replay", str(path)]) == 0
    replay = json.loads(capsys.readouterr().out)
    assert replay["status"] == "reproduced" and replay["saved_status"] == "mismatch"
    assert not replay["same_source_fingerprint"]
    assert replayed_oracles == ["scalar", "gram"]


def test_replay_rejects_unavailable_or_malformed_reports(tmp_path, capsys):
    path = tmp_path / "check.json"
    for row in ({"status": "unavailable"}, {"status": "agrees", "degree": 1}):
        report = {"schema": proof_checks.SCHEMA, "kind": "simplex", "status": row["status"], "checks": [row]}
        path.write_text(json.dumps(report), encoding="utf-8")
        assert proof_checks.main(["replay", str(path)]) == 2
        assert "proof check error" in capsys.readouterr().err
