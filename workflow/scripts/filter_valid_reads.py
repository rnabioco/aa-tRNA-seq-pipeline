#!/usr/bin/env python
"""Keep only reads that can honestly be counted for one tRNA.

A read is dropped (never silently: every rejection is tabulated) when it
carries too little tRNA, or when it fits another tRNA about as well:

  trunc_5p    starts more than --max-missing-5p nt into the tRNA
  trunc_3p    ends more than --max-missing-3p nt before the tRNA 3' end
  low_lead    AS - XS < --min-lead (a different reference scores nearly as well)
  cross_unit  `XA` lists a reference with another anticodon or T loop

Adapter-only reads fail trunc_5p and, scoring identically on every
reference, cross_unit. Ties inside a unit (same anticodon, same T loop) are
valid: those references agree on the T-loop context, and
get_trna_charging_cpm.py still splits the count across them.

The reference is adapter + 1 N + tRNA + adapter, so the tRNA spans
[offset_5p, reflen - offset_3p). The T loop is the 7 nt at -23..-17 from the
tRNA 3' end (CCA included).

The kept fraction per reference and charge state is written to --summary.
It is NOT used to reweight anything: uncharged reads are truncated about twice
as often as charged ones, so the filter keeps fewer of them, and that bias is
reported next to the counts rather than corrected.
"""

import argparse
import csv
import gzip
from collections import Counter, defaultdict

import pysam

REASONS = ("trunc_5p", "trunc_3p", "low_lead", "cross_unit")
TLOOP = slice(-23, -16)


def unit_key(name, trna_seq):
    parts = name.split("-")
    anticodon = parts[2] if len(parts) > 2 else name
    return anticodon, trna_seq[TLOOP]


def build_units(fasta, offset_5p, offset_3p):
    with pysam.FastaFile(fasta) as fa:
        return {
            r: unit_key(r, fa.fetch(r).upper()[offset_5p : fa.get_reference_length(r) - offset_3p])
            for r in fa.references
        }


def tag(read, name):
    return read.get_tag(name) if read.has_tag(name) else None


def tie_refs(read):
    xa = tag(read, "XA")
    if not xa:
        return []
    return [e.split(",", 1)[0] for e in str(xa).split(";") if e]


def reject_reasons(read, ref_len, units, args):
    if read.is_unmapped:
        return ["unmapped"]
    tstart, tend = args.offset_5p, ref_len - args.offset_3p
    reasons = []
    if read.reference_start - tstart > args.max_missing_5p:
        reasons.append("trunc_5p")
    if tend - read.reference_end > args.max_missing_3p:
        reasons.append("trunc_3p")
    a_s, x_s = tag(read, "AS"), tag(read, "XS")
    if a_s is not None and x_s is not None and a_s - x_s < args.min_lead:
        reasons.append("low_lead")
    own = units.get(read.reference_name)
    if any(units.get(r) != own for r in tie_refs(read)):
        reasons.append("cross_unit")
    return reasons


def charge_state(read, args):
    cl = tag(read, args.tag)
    if cl is None:
        return "unscored"
    return "charged" if cl >= args.ml_threshold else "uncharged"


def main(args):
    units = build_units(args.reference, args.offset_5p, args.offset_3p)
    counts = defaultdict(Counter)  # (ref, charge) -> Counter of kept/reasons
    with (
        pysam.AlignmentFile(args.input, "rb") as bam,
        pysam.AlignmentFile(args.output, "wb", template=bam) as out,
        gzip.open(args.rejected, "wt") as rej,
    ):
        rej_w = csv.writer(rej, delimiter="\t", lineterminator="\n")
        rej_w.writerow(
            ["read_id", "tRNA", "charge", "reason", "AS", "XS", "ref_start", "ref_end"]
        )
        for read in bam:
            if read.is_secondary or read.is_supplementary:
                continue
            ref = read.reference_name or "*"
            ref_len = bam.get_reference_length(ref) if not read.is_unmapped else 0
            reasons = reject_reasons(read, ref_len, units, args)
            charge = charge_state(read, args)
            c = counts[(ref, charge)]
            c["n_total"] += 1
            if not reasons:
                c["n_kept"] += 1
                out.write(read)
                continue
            for r in reasons:
                c[r] += 1
            rej_w.writerow(
                [
                    read.query_name,
                    ref,
                    charge,
                    ";".join(reasons),
                    tag(read, "AS"),
                    tag(read, "XS"),
                    read.reference_start,
                    read.reference_end,
                ]
            )

    # Optional: the reference's own best-case separability (see
    # reference_resolvability.py), so a low kept fraction can be read against
    # whether any read of that reference could ever pass the lead rule.
    extra_cols, extra = [], {}
    if args.resolvability:
        with gzip.open(args.resolvability, "rt") as fh:
            extra = {r["tRNA"]: r for r in csv.DictReader(fh, delimiter="\t")}
        extra_cols = ["max_lead", "resolvable", "ambiguity_group"]

    with gzip.open(args.summary, "wt") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["tRNA", "charge", "n_total", "n_kept", "kept_frac", *REASONS, *extra_cols]
        )
        for (ref, charge), c in sorted(counts.items()):
            w.writerow(
                [
                    ref,
                    charge,
                    c["n_total"],
                    c["n_kept"],
                    f"{c['n_kept'] / c['n_total']:.4f}",
                    *(c[r] for r in REASONS),
                    *(extra.get(ref, {}).get(k, "") for k in extra_cols),
                ]
            )


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("-i", "--input", required=True, help="coordinate-sorted BAM")
    ap.add_argument("-o", "--output", required=True, help="valid reads BAM")
    ap.add_argument("--rejected", required=True, help="rejected reads, .tsv.gz")
    ap.add_argument("--summary", required=True, help="per tRNA x charge, .tsv.gz")
    ap.add_argument("--reference", required=True, help="adapter-flanked reference FASTA")
    ap.add_argument("--offset-5p", type=int, required=True, help="5' adapter + N length")
    ap.add_argument("--offset-3p", type=int, required=True, help="3' adapter length")
    ap.add_argument("--max-missing-5p", type=int, default=6)
    ap.add_argument("--max-missing-3p", type=int, default=3)
    ap.add_argument("--min-lead", type=int, default=3)
    ap.add_argument(
        "--resolvability",
        help="reference_resolvability.py table; adds max_lead/resolvable/ambiguity_group to --summary",
    )
    ap.add_argument("--tag", default="cl", help="charging tag (uint8)")
    ap.add_argument("--ml-threshold", type=int, default=200)
    return ap.parse_args(argv)


if __name__ == "__main__":
    main(parse_args())
