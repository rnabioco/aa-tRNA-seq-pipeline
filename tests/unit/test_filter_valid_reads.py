"""Unit tests for filter_valid_reads.py (issue #228)."""

import gzip

import pysam
import pytest

import filter_valid_reads as fvr

OFF5, OFF3 = 4, 4
BODY = "GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGC"  # 40 nt
OTHER_BODY = BODY[:5] + "T" + BODY[6:]  # differs outside the T loop
LOOP_VARIANT = BODY[:-23] + "CCCCCCC" + BODY[-16:]  # differs inside the T loop
REFS = {
    "tRNA-Ala-GGC-1-1": BODY,
    "tRNA-Ala-GGC-2-1": OTHER_BODY,  # same anticodon + T loop: same unit
    "tRNA-Ala-TGC-1-1": BODY,  # other anticodon
    "tRNA-Ala-GGC-3-1": LOOP_VARIANT,  # other T loop
}
REF_LEN = OFF5 + len(BODY) + OFF3  # 48


@pytest.fixture
def fasta(temp_dir):
    path = temp_dir / "ref.fa"
    path.write_text(
        "".join(f">{n}\n{'A' * OFF5}{s}{'T' * OFF3}\n" for n, s in REFS.items())
    )
    return path


def make_bam(path, reads):
    """reads: (name, ref, start, aligned_len, tags) tuples, sorted by start."""
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": REF_LEN} for n in REFS],
    }
    names = list(REFS)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, ref, start, n, tags in reads:
            r = pysam.AlignedSegment()
            r.query_name = name
            r.query_sequence = "A" * n
            r.flag = 0
            r.reference_id = names.index(ref)
            r.reference_start = start
            r.cigartuples = [(0, n)]
            r.mapping_quality = 60
            for k, v in tags.items():
                r.set_tag(k, v)
            out.write(r)
    return path


def run(temp_dir, fasta, reads, **kw):
    bam = make_bam(temp_dir / "in.bam", reads)
    args = fvr.parse_args(
        [
            "-i", str(bam),
            "-o", str(temp_dir / "out.bam"),
            "--rejected", str(temp_dir / "rej.tsv.gz"),
            "--summary", str(temp_dir / "sum.tsv.gz"),
            "--reference", str(fasta),
            "--offset-5p", str(OFF5),
            "--offset-3p", str(OFF3),
        ]
        + [x for k, v in kw.items() for x in (f"--{k.replace('_', '-')}", str(v))]
    )
    fvr.main(args)
    with pysam.AlignmentFile(str(temp_dir / "out.bam")) as b:
        kept = [r.query_name for r in b]
    with gzip.open(temp_dir / "rej.tsv.gz", "rt") as fh:
        rej = {
            line.split("\t")[0]: line.split("\t")[3]
            for line in list(fh)[1:]
        }
    with gzip.open(temp_dir / "sum.tsv.gz", "rt") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    summary = [dict(zip(rows[0], r)) for r in rows[1:]]
    return kept, rej, summary


A = "tRNA-Ala-GGC-1-1"
FULL = (OFF5, len(BODY))  # start of tRNA, aligned length


def read(name, start=FULL[0], n=FULL[1], ref=A, **tags):
    return (name, ref, start, n, tags)


def test_full_length_unique_read_kept(temp_dir, fasta):
    kept, rej, _ = run(temp_dir, fasta, [read("ok", AS=80, XS=60, cl=250)])
    assert kept == ["ok"] and rej == {}


def test_no_xs_is_valid(temp_dir, fasta):
    kept, _, _ = run(temp_dir, fasta, [read("ok", AS=80)])
    assert kept == ["ok"]


def test_adapter_only_tie_rejected(temp_dir, fasta):
    xa = "tRNA-Ala-TGC-1-1,+41,8M,0;tRNA-Ala-GGC-3-1,+41,8M,0;"
    reads = [read("adapter", start=OFF5 + len(BODY), n=OFF3, AS=20, XA=xa)]
    kept, rej, _ = run(temp_dir, fasta, reads)
    assert kept == []
    assert "trunc_5p" in rej["adapter"] and "cross_unit" in rej["adapter"]


def test_truncated_5p_rejected(temp_dir, fasta):
    kept, rej, _ = run(temp_dir, fasta, [read("t5", start=OFF5 + 7, n=33, AS=70)])
    assert kept == [] and rej["t5"] == "trunc_5p"


def test_5p_within_tolerance_kept(temp_dir, fasta):
    kept, _, _ = run(temp_dir, fasta, [read("t5", start=OFF5 + 6, n=34, AS=70)])
    assert kept == ["t5"]


def test_truncated_3p_rejected(temp_dir, fasta):
    kept, rej, _ = run(temp_dir, fasta, [read("t3", n=36, AS=70)])
    assert kept == [] and rej["t3"] == "trunc_3p"


def test_low_lead_rejected(temp_dir, fasta):
    kept, rej, _ = run(temp_dir, fasta, [read("close", AS=80, XS=78)])
    assert kept == [] and rej["close"] == "low_lead"


def test_lead_at_threshold_kept(temp_dir, fasta):
    kept, _, _ = run(temp_dir, fasta, [read("edge", AS=80, XS=77)])
    assert kept == ["edge"]


def test_in_unit_tie_kept(temp_dir, fasta):
    xa = "tRNA-Ala-GGC-2-1,+5,40M,0;"
    kept, _, _ = run(temp_dir, fasta, [read("tie", AS=80, XA=xa)])
    assert kept == ["tie"]


@pytest.mark.parametrize("other", ["tRNA-Ala-TGC-1-1", "tRNA-Ala-GGC-3-1"])
def test_out_of_unit_tie_rejected(temp_dir, fasta, other):
    # other anticodon, or same anticodon with a different T loop
    xa = f"{other},+5,40M,0;"
    kept, rej, _ = run(temp_dir, fasta, [read("tie", AS=80, XA=xa)])
    assert kept == [] and rej["tie"] == "cross_unit"


def test_summary_reports_kept_fraction_by_charge_state(temp_dir, fasta):
    reads = [
        read("c1", AS=80, cl=250),
        read("c2", AS=80, cl=210),
        read("u1", AS=80, cl=10),
        read("u2", start=OFF5 + 20, n=20, AS=40, cl=10),  # truncated
        read("n1", AS=80),  # no cl tag
    ]
    _, _, summary = run(temp_dir, fasta, reads)
    by = {r["charge"]: r for r in summary}
    assert by["charged"]["n_kept"] == "2" and by["charged"]["kept_frac"] == "1.0000"
    assert by["uncharged"]["n_total"] == "2" and by["uncharged"]["kept_frac"] == "0.5000"
    assert by["uncharged"]["trunc_5p"] == "1"
    assert by["unscored"]["n_total"] == "1"


def test_unit_ignores_ref_adapters():
    assert fvr.unit_key("tRNA-Ala-GGC-1-1", BODY) == ("GGC", BODY[-23:-16])
