"""Unit tests for reference_resolvability.py (issue #228)."""

import csv
import gzip

import pytest

import filter_valid_reads as fvr
import reference_resolvability as rr

OFF5, OFF3 = 4, 4
BASE = "GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGC"  # 40 nt
ONE_NT = BASE[:30] + "A" + BASE[31:]  # differs at one anticodon-side base
FAR = "CCAGTTGACCTTAGGCATCGGATAACCGTTAGCTAGGTCA"  # unrelated


def write_fa(path, seqs):
    path.write_text(
        "".join(f">{n}\n{'A' * OFF5}{s}{'T' * OFF3}\n" for n, s in seqs.items())
    )
    return path


def run(temp_dir, seqs, **kw):
    fa = write_fa(temp_dir / "ref.fa", seqs)
    argv = [
        "--reference", str(fa), "--offset-5p", str(OFF5), "--offset-3p", str(OFF3),
        "--output", str(temp_dir / "t.tsv.gz"), "--pairs", str(temp_dir / "p.tsv.gz"),
    ] + [x for k, v in kw.items() for x in (f"--{k.replace('_', '-')}", str(v))]
    rr.main(rr.parse_args(argv))
    with gzip.open(temp_dir / "t.tsv.gz", "rt") as fh:
        table = {r["tRNA"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with gzip.open(temp_dir / "p.tsv.gz", "rt") as fh:
        pairs = list(csv.DictReader(fh, delimiter="\t"))
    return table, pairs


SEQS = {
    "tRNA-Ala-AGC-1-1": BASE,
    "tRNA-Val-AAC-1-1": ONE_NT,  # 1 nt from Ala, other anticodon -> other unit
    "tRNA-Gly-GCC-1-1": FAR,
}


def test_one_nucleotide_pair_caps_at_two(temp_dir):
    table, _ = run(temp_dir, SEQS)
    assert table["tRNA-Ala-AGC-1-1"]["nearest_other_unit"] == "tRNA-Val-AAC-1-1"
    assert int(table["tRNA-Ala-AGC-1-1"]["max_lead"]) == 2
    assert table["tRNA-Ala-AGC-1-1"]["resolvable"] == "0"


def test_distant_reference_is_resolvable(temp_dir):
    table, _ = run(temp_dir, SEQS)
    assert int(table["tRNA-Gly-GCC-1-1"]["max_lead"]) > 10
    assert table["tRNA-Gly-GCC-1-1"]["resolvable"] == "1"
    assert table["tRNA-Gly-GCC-1-1"]["n_confusable"] == "0"


def test_ambiguity_group_joins_confusable_references(temp_dir):
    table, _ = run(temp_dir, SEQS)
    a, v, g = (table[n] for n in ("tRNA-Ala-AGC-1-1", "tRNA-Val-AAC-1-1", "tRNA-Gly-GCC-1-1"))
    assert a["ambiguity_group"] == v["ambiguity_group"] != g["ambiguity_group"]
    assert a["ambiguity_group_size"] == "2" and g["ambiguity_group_size"] == "1"


def test_min_lead_controls_resolvable(temp_dir):
    table, _ = run(temp_dir, SEQS, min_lead=2)
    assert table["tRNA-Ala-AGC-1-1"]["resolvable"] == "1"
    assert table["tRNA-Ala-AGC-1-1"]["n_confusable"] == "0"


def test_pairs_table_lists_close_pairs_only(temp_dir):
    _, pairs = run(temp_dir, SEQS)
    close = {(p["tRNA"], p["other"]) for p in pairs}
    assert ("tRNA-Ala-AGC-1-1", "tRNA-Val-AAC-1-1") in close
    assert ("tRNA-Val-AAC-1-1", "tRNA-Ala-AGC-1-1") in close
    assert not any("Gly" in a or "Gly" in b for a, b in close)
    assert all(int(p["max_lead"]) < 10 for p in pairs)


def test_same_unit_pair_is_not_a_confusion(temp_dir):
    # same anticodon and T loop (difference is outside the loop): one unit
    near = BASE[:5] + "T" + BASE[6:]
    table, pairs = run(
        temp_dir, {"tRNA-Ala-AGC-1-1": BASE, "tRNA-Ala-AGC-2-1": near, "tRNA-Gly-GCC-1-1": FAR}
    )
    assert table["tRNA-Ala-AGC-1-1"]["unit_id"] == table["tRNA-Ala-AGC-2-1"]["unit_id"]
    assert table["tRNA-Ala-AGC-1-1"]["n_confusable"] == "0"
    assert any(p["same_unit"] == "1" for p in pairs)


def test_filter_summary_gets_resolvability_columns(temp_dir):
    """filter_valid_reads --resolvability joins max_lead/resolvable per tRNA."""
    import pysam

    fa = write_fa(temp_dir / "ref.fa", SEQS)
    run(temp_dir, SEQS)
    header = {"HD": {"VN": "1.0", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": OFF5 + 40 + OFF3} for n in SEQS]}
    bam = temp_dir / "in.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        r = pysam.AlignedSegment()
        r.query_name, r.query_sequence, r.flag = "r1", "A" * 40, 0
        r.reference_id, r.reference_start, r.cigartuples = 0, OFF5, [(0, 40)]
        r.mapping_quality = 60
        r.set_tag("AS", 40)
        out.write(r)
    args = fvr.parse_args([
        "-i", str(bam), "-o", str(temp_dir / "o.bam"),
        "--rejected", str(temp_dir / "rej.tsv.gz"), "--summary", str(temp_dir / "s.tsv.gz"),
        "--reference", str(fa), "--offset-5p", str(OFF5), "--offset-3p", str(OFF3),
        "--resolvability", str(temp_dir / "t.tsv.gz"),
    ])
    fvr.main(args)
    with gzip.open(temp_dir / "s.tsv.gz", "rt") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["max_lead"] == "2" and row["resolvable"] == "0"
    assert row["ambiguity_group"].startswith("g")
