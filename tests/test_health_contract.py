import json
from pathlib import Path

ROOT = Path(__file__).parents[1]


def test_standard_health_contract_and_dependency():
    assert (ROOT / ".bb" / "dependencies.txt").read_text().strip() == "melting-points"
    coverage = json.loads((ROOT / "health" / "source-coverage.json").read_text())
    ontology = json.loads((ROOT / "health" / "ontology-policy.json").read_text())
    assert min(coverage["thresholds"].values()) >= 0.99
    assert ontology["min_score"] >= 80
