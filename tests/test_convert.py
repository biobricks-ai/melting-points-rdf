import importlib.util
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from rdflib import Graph, Literal, URIRef
from rdflib.namespace import SKOS

ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location("convert", ROOT / "stages" / "convert.py")
CONVERT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CONVERT)


def test_measurement_units_identifiers_exclusions_and_coverage(tmp_path):
    source = tmp_path / "source.parquet"
    pq.write_table(pa.Table.from_pylist([
        {"smiles": "CCCCCC", "melting_point_celsius": -95.15, "name": "Hexane", "mp_range": "-95.3 - -95.0"},
        {"smiles": "not smiles", "melting_point_celsius": 1.0, "name": "bad", "mp_range": "1"},
    ]), source)
    output, coverage = tmp_path / "out.nt", tmp_path / "coverage.json"
    report = CONVERT.convert(source, output, coverage)
    assert report["source_rows"] == 2
    assert report["eligible_rows"] == report["converted_records"] == 1
    assert report["invalid_smiles"] == 1
    assert report["record_count_coverage"] == 1
    assert report["n_hexane_source_rows"] == 1
    graph = Graph().parse(output, format="nt")
    compound = URIRef(CONVERT.HUB + "VLKZOEOYAKHREP-UHFFFAOYSA-N")
    assert (compound, SKOS.exactMatch, URIRef("https://identifiers.org/cas/110-54-3")) in graph
    assert (compound, SKOS.exactMatch, URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058")) in graph
    assert (None, CONVERT.HAS_UNIT, CONVERT.DEG_C) in graph
    assert (None, CONVERT.HAS_VALUE, Literal(-95.15, datatype=CONVERT.XSD.double)) in graph
    assert json.loads(coverage.read_text())["mapped_cell_coverage"] == 0.5


def test_real_source_is_complete(tmp_path):
    source = Path("/mnt/raid2/biobricks/melting-points/brick/melting_points.parquet")
    if not source.exists():
        return
    report = CONVERT.convert(source, tmp_path / "real.nt", tmp_path / "coverage.json")
    assert report["source_rows"] == 274_922
    assert report["record_count_coverage"] == 1
    assert report["identifier_row_coverage"] == 1
    assert report["mapped_cell_coverage"] >= 0.99
    assert report["n_hexane_source_rows"] >= 1
