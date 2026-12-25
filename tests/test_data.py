"""Shape and consistency checks for the shipped catalog, samples and benchmark.

These pin the headline numbers quoted in the README and the preprint, so a
data edit that changes them fails CI instead of silently drifting.
"""

import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
CATALOG = ROOT / "data" / "alleles" / "african_alleles.json"
SAMPLES = ROOT / "data" / "samples" / "1000g_african_samples.tsv"
BENCHMARK = ROOT / "results" / "afripharmagen_benchmark.jsonl"
VALIDATOR = ROOT / "analyses" / "allele_catalog" / "scripts" / "validate_catalog.py"

POPULATIONS = {"YRI", "LWK", "GWD", "MSL", "ESN", "ACB", "ASW"}
BENCHMARK_GENES = {
    "CYP2B6",
    "CYP2C19",
    "CYP2C9",
    "CYP2D6",
    "CYP3A4",
    "CYP3A5",
    "DPYD",
    "NAT2",
    "TPMT",
    "UGT1A1",
}


@pytest.fixture(scope="module")
def catalog() -> dict:
    return json.loads(CATALOG.read_text())


@pytest.fixture(scope="module")
def samples() -> list[dict]:
    header, *lines = SAMPLES.read_text().splitlines()
    cols = header.split("\t")
    return [dict(zip(cols, line.split("\t"), strict=True)) for line in lines]


@pytest.fixture(scope="module")
def benchmark() -> list[dict]:
    return [json.loads(line) for line in BENCHMARK.read_text().splitlines()]


def test_catalog_has_nine_alleles_across_six_genes(catalog):
    entries = catalog["entries"]
    assert len(entries) == 9
    assert {e["gene"] for e in entries} == {
        "CYP2B6",
        "CYP2C19",
        "CYP2C9",
        "CYP2D6",
        "CYP3A5",
        "NAT2",
    }


def test_catalog_passes_schema_validator():
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), "--catalog", str(CATALOG)],
        capture_output=True,
        text=True,
    )
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    # The validator exits 0 on warnings, so check its verdict line too.
    assert "PASSED — no issues found" in output, output


def test_samples_are_661_unique_across_seven_populations(samples):
    ids = [s["sample_id"] for s in samples]
    assert len(ids) == 661
    assert len(set(ids)) == 661
    assert {s["population"] for s in samples} == POPULATIONS


def test_benchmark_has_one_row_per_sample_and_gene(benchmark):
    assert len(benchmark) == 6610
    assert len({(r["sample_id"], r["gene"]) for r in benchmark}) == 6610
    assert len({r["sample_id"] for r in benchmark}) == 661
    assert set(Counter(r["gene"] for r in benchmark).values()) == {661}
    assert {r["gene"] for r in benchmark} == BENCHMARK_GENES


def test_benchmark_samples_match_sample_table(benchmark, samples):
    table = {s["sample_id"]: s["population"] for s in samples}
    assert {r["sample_id"] for r in benchmark} == set(table)
    assert all(table[r["sample_id"]] == r["population"] for r in benchmark)


def test_cyp2d6_carrier_counts_match_readme(benchmark):
    def carriers(allele: str) -> int:
        pattern = re.escape(allele) + r"(?!\d)"
        return sum(
            1
            for r in benchmark
            if r["gene"] == "CYP2D6"
            and r.get("diplotype")
            and re.search(pattern, r["diplotype"])
        )

    assert carriers("*17") == 243
    assert carriers("*29") == 134
