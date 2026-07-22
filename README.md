# melting-points-rdf

Measurement-oriented RDF transformation of the CC BY 4.0
[`melting-points`](https://github.com/biobricks-ai/melting-points) brick.

Each eligible source row becomes a distinct experimental melting-point measurement
linked to a compound by standard InChIKey. Values use the QUDT degree-Celsius unit;
the original reported range and source provenance are retained. Invalid structures
and missing required values are counted explicitly rather than silently discarded.

Run `uv run pytest` for transformation and health-contract tests, then `dvc repro`
to build the complete artifact and coverage report.
