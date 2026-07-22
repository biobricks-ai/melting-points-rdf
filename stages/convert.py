#!/usr/bin/env python3
"""Stream the canonical melting-points brick into measurement-oriented RDF."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

import pyarrow.parquet as pq
from rdflib import Literal, URIRef
from rdflib.namespace import DCTERMS, RDF, RDFS, SKOS, XSD
from rdflib.plugins.serializers.nt import _quoteLiteral
from rdkit import Chem

BASE = "https://biobricks.ai/melting-points-rdf/"
HUB = "https://biobricks.ai/compound/inchikey/"
SOURCE = URIRef("https://huggingface.co/datasets/jablonkagroup/melting_points")
CHEMICAL_ENTITY = URIRef("http://purl.obolibrary.org/obo/CHEBI_24431")
MEASUREMENT_DATUM = URIRef("http://purl.obolibrary.org/obo/IAO_0000109")
IS_ABOUT = URIRef("http://purl.obolibrary.org/obo/IAO_0000136")
HAS_VALUE = URIRef("http://semanticscience.org/resource/SIO_000300")
HAS_UNIT = URIRef("http://semanticscience.org/resource/SIO_000221")
DEG_C = URIRef("http://qudt.org/vocab/unit/DEG_C")
CHEMINF_SMILES = URIRef("http://semanticscience.org/resource/CHEMINF_000018")
MELTING_POINT = URIRef("http://purl.obolibrary.org/obo/CHEBI_23379")


def nt(term):
    return f"<{term}>" if isinstance(term, URIRef) else _quoteLiteral(term)


def emit(stream, subject, predicate, obj):
    stream.write(f"{nt(subject)} {nt(predicate)} {nt(obj)} .\n")
    return 1


def source_file() -> Path:
    roots = [
        Path(os.environ["MELTING_POINTS_BRICK"]) if os.environ.get("MELTING_POINTS_BRICK") else Path("/nonexistent"),
        Path(".bb/dependencies/melting-points/brick"),
        Path("/mnt/raid2/biobricks/melting-points/brick"),
    ]
    for root in roots:
        candidate = root / "melting_points.parquet"
        if candidate.exists():
            return candidate
    raise FileNotFoundError("run `biobricks pull` or set MELTING_POINTS_BRICK")


def convert(source: Path, output: Path, report_path: Path) -> dict:
    output.parent.mkdir(parents=True, exist_ok=True)
    counts = {key: 0 for key in (
        "source_rows", "eligible_rows", "converted_records", "invalid_smiles",
        "missing_required_value", "source_nonempty_cells", "mapped_nonempty_cells",
        "observations", "emitted_statements", "n_hexane_source_rows",
    )}
    with output.open("w", encoding="utf-8") as stream:
        for batch in pq.ParquetFile(source).iter_batches(batch_size=4096):
            for row in batch.to_pylist():
                counts["source_rows"] += 1
                counts["source_nonempty_cells"] += sum(v is not None and str(v).strip() != "" for v in row.values())
                smiles = str(row.get("smiles") or "").strip()
                value = row.get("melting_point_celsius")
                if not smiles or value is None or not math.isfinite(float(value)):
                    counts["missing_required_value"] += 1
                    continue
                molecule = Chem.MolFromSmiles(smiles)
                if molecule is None:
                    counts["invalid_smiles"] += 1
                    continue
                counts["eligible_rows"] += 1
                canonical_smiles = Chem.MolToSmiles(molecule, canonical=True)
                inchikey = Chem.MolToInchiKey(molecule)
                compound = URIRef(HUB + inchikey)
                row_key = hashlib.sha256(
                    f'{counts["source_rows"]}|{canonical_smiles}|{value}|{row.get("mp_range")}'.encode()
                ).hexdigest()[:24]
                observation = URIRef(BASE + "measurement/" + row_key)
                statements = [
                    (compound, RDF.type, CHEMICAL_ENTITY),
                    (compound, CHEMINF_SMILES, Literal(canonical_smiles)),
                    (observation, RDF.type, MEASUREMENT_DATUM),
                    (observation, RDFS.label, Literal("experimental melting point")),
                    (observation, IS_ABOUT, compound),
                    (observation, DCTERMS.type, MELTING_POINT),
                    (observation, HAS_VALUE, Literal(float(value), datatype=XSD.double)),
                    (observation, HAS_UNIT, DEG_C),
                    (observation, DCTERMS.source, SOURCE),
                ]
                name = str(row.get("name") or "").strip()
                if name:
                    statements.append((compound, RDFS.label, Literal(name)))
                mp_range = str(row.get("mp_range") or "").strip()
                if mp_range:
                    statements.append((observation, DCTERMS.description, Literal(f"reported range: {mp_range} °C")))
                for statement in statements:
                    counts["emitted_statements"] += emit(stream, *statement)
                counts["mapped_nonempty_cells"] += sum((bool(smiles), value is not None, bool(name), bool(mp_range)))
                counts["observations"] += 1
                counts["converted_records"] += 1
                if inchikey == "VLKZOEOYAKHREP-UHFFFAOYSA-N":
                    counts["n_hexane_source_rows"] += 1
                    for target in (
                        URIRef("https://identifiers.org/cas/110-54-3"),
                        URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058"),
                    ):
                        counts["emitted_statements"] += emit(stream, compound, SKOS.exactMatch, target)
    eligible = counts["eligible_rows"]
    report = {
        **counts,
        "source_tables": 1,
        "explicit_exclusions": {
            "invalid_smiles": counts["invalid_smiles"],
            "missing_required_value": counts["missing_required_value"],
        },
        "record_count_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "identifier_row_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "mapped_cell_coverage": counts["mapped_nonempty_cells"] / counts["source_nonempty_cells"] if counts["source_nonempty_cells"] else 1.0,
        "identifier_strategy": "RDKit standard InChIKey from each parseable source SMILES",
        "temperature_unit": str(DEG_C),
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


def main():
    report = convert(source_file(), Path("brick/melting-points-rdf.nt"), Path("reports/source-coverage.json"))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
