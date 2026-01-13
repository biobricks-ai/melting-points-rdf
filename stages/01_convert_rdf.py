#!/usr/bin/env python3
"""
Convert melting-points to RDF format.
Source: biobricks-ai/melting-points

Melting point dataset containing 274,922 compounds with
experimental melting point values in Celsius.
"""

from pathlib import Path
from hashlib import md5
from rdflib import Graph, Namespace, Literal, URIRef
from rdflib.namespace import RDF, RDFS, XSD
import pandas as pd
import subprocess

BB = Namespace("https://biobricks.ai/ontology/")
MP = Namespace("https://biobricks.ai/melting-points/")

def smiles_hash(smiles: str) -> str:
    return md5(smiles.encode()).hexdigest()[:16]

def safe_string(val):
    if pd.isna(val) or str(val).strip().lower() in ['nan', 'none', '', 'nat']:
        return None
    return str(val).strip()

def main():
    brick_path = Path("brick")
    brick_path.mkdir(exist_ok=True)

    print("=" * 60)
    print("Converting melting-points to RDF...")
    print("=" * 60)

    subprocess.run(["biobricks", "install", "melting-points"], check=True, capture_output=True)

    import biobricks as bb
    assets = bb.assets("melting-points")

    g = Graph()
    g.bind("bb", BB)
    g.bind("mp", MP)

    # Load data
    print("\n  Loading melting point data...")
    df = pd.read_parquet(assets.melting_points_parquet)
    print(f"  Found {len(df):,} compound records")

    compound_count = 0
    for idx, row in df.iterrows():
        if idx % 50000 == 0:
            print(f"    Processing {idx:,} / {len(df):,}")

        smiles = safe_string(row.get('smiles'))
        if not smiles:
            continue

        # Create compound URI
        compound_uri = MP[f"compound_{smiles_hash(smiles)}"]
        g.add((compound_uri, RDF.type, BB.ChemicalEntity))
        g.add((compound_uri, BB.smiles, Literal(smiles)))

        # Name
        name = safe_string(row.get('name'))
        if name:
            g.add((compound_uri, RDFS.label, Literal(name)))

        # Melting point
        mp_val = row.get('melting_point_celsius')
        if pd.notna(mp_val):
            g.add((compound_uri, BB.meltingPoint, Literal(float(mp_val), datatype=XSD.float)))
            g.add((compound_uri, BB.meltingPointUnit, Literal("°C")))

        # Melting point range (original string)
        mp_range = safe_string(row.get('mp_range'))
        if mp_range:
            g.add((compound_uri, BB.meltingPointRange, Literal(mp_range)))

        compound_count += 1

    print(f"\n  Compounds: {compound_count:,}")
    print(f"  Total triples: {len(g):,}")

    # Serialize
    output_ttl = brick_path / "melting-points.ttl"
    output_nt = brick_path / "melting-points.nt"

    print(f"\n  Writing {output_ttl}...")
    g.serialize(destination=str(output_ttl), format="turtle")

    print(f"  Writing {output_nt}...")
    g.serialize(destination=str(output_nt), format="nt")

    print("\n" + "=" * 60)
    print("Output files:")
    for f in sorted(brick_path.glob("*")):
        size_mb = f.stat().st_size / (1024 * 1024)
        print(f"  - {f.name}: {size_mb:.1f} MB")
    print(f"\nTotal triples: {len(g):,}")


if __name__ == "__main__":
    main()
