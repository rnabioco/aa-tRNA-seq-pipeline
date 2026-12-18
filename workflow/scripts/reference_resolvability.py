#!/usr/bin/env python
"""How well can reads from each reference be told from every other one?

For a perfect read of reference A, the largest lead its alignment can have over
reference B is `score(A, A) - score(A, B)`, where scoring is eschalign's
(`opts.eschalign`, bwa's 1,-1,-2,-1 by default). A single mismatch costs 2, so
two references one nucleotide apart can never be separated by more than 2.
`filter_valid_reads.py` requires a lead of at least `valid_reads.min_lead`
over every reference outside the read's unit (same anticodon and T loop), so a
reference whose nearest other-unit reference leaves a smaller best-case lead
cannot contribute a valid read to any library: that is a property of the
reference panel, not of a sample, and this table states it up front.

Real reads carry errors, so this is a best case; a reference passing here can
still lose reads at its discriminating bases.

Nothing is merged or filtered here. `ambiguity_group` is the connected
component of references joined by an other-unit pair below `--min-lead`; it is
informational, for joining against per-tRNA tables downstream.

Outputs
  --output  one row per reference:
              tRNA, anticodon, t_loop, unit_id, unit_size,
              nearest_other_unit, max_lead, resolvable, n_confusable,
              ambiguity_group, ambiguity_group_size
  --pairs   directional pairs (tRNA reads scored against `other`) with
              max_lead < --pairs-max-lead: tRNA, other, max_lead, same_unit
"""

import argparse
import csv
import gzip

import parasail
import pysam
from filter_valid_reads import build_units


def parse_scoring(text):
    match, mismatch, gap_open, gap_extend = (int(x) for x in text.split(","))
    return match, mismatch, -gap_open, -gap_extend


def best_case_leads(refs, scoring):
    """{(a, b): score(a, a) - score(a, b)} for every ordered pair a != b."""
    match, mismatch, gap_open, gap_extend = scoring
    matrix = parasail.matrix_create("ACGT", match, mismatch)
    out = {}
    for a, seq_a in refs.items():
        self_score = match * len(seq_a)
        for b, seq_b in refs.items():
            if a != b:
                cross = parasail.sw_striped_16(seq_a, seq_b, gap_open, gap_extend, matrix)
                out[(a, b)] = self_score - cross.score
    return out


def components(names, edges):
    parent = {n: n for n in names}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        parent[find(a)] = find(b)
    roots = {}
    group = {}
    for n in names:  # FASTA order, so group ids are stable
        group[n] = roots.setdefault(find(n), f"g{len(roots) + 1:03d}")
    return group


def main(args):
    with pysam.FastaFile(args.reference) as fa:
        refs = {r: fa.fetch(r).upper() for r in fa.references}
    units = build_units(args.reference, args.offset_5p, args.offset_3p)
    unit_id, unit_size = {}, {}
    for r in refs:
        unit_id.setdefault(units[r], f"u{len(unit_id) + 1:03d}")
        unit_size[units[r]] = unit_size.get(units[r], 0) + 1

    leads = best_case_leads(refs, parse_scoring(args.scoring))
    confusable = [
        (a, b) for (a, b), v in leads.items() if units[a] != units[b] and v < args.min_lead
    ]
    group = components(list(refs), confusable)
    group_size = {g: list(group.values()).count(g) for g in set(group.values())}
    n_confusable = {r: 0 for r in refs}
    for a, _ in confusable:
        n_confusable[a] += 1

    with gzip.open(args.output, "wt") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "tRNA", "anticodon", "t_loop", "unit_id", "unit_size",
                "nearest_other_unit", "max_lead", "resolvable", "n_confusable",
                "ambiguity_group", "ambiguity_group_size",
            ]
        )
        for r in refs:
            other = [(v, b) for (a, b), v in leads.items() if a == r and units[b] != units[r]]
            lead, nearest = min(other) if other else ("", "")
            w.writerow(
                [
                    r, units[r][0], units[r][1], unit_id[units[r]], unit_size[units[r]],
                    nearest, lead, "" if lead == "" else int(lead >= args.min_lead),
                    n_confusable[r], group[r], group_size[group[r]],
                ]
            )

    with gzip.open(args.pairs, "wt") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tRNA", "other", "max_lead", "same_unit"])
        for (a, b), v in sorted(leads.items(), key=lambda kv: kv[1]):
            if v < args.pairs_max_lead:
                w.writerow([a, b, v, int(units[a] == units[b])])


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reference", required=True, help="adapter-flanked reference FASTA")
    ap.add_argument("--offset-5p", type=int, required=True)
    ap.add_argument("--offset-3p", type=int, required=True)
    ap.add_argument("--scoring", default="1,-1,-2,-1", help="MATCH,MISMATCH,GAP_OPEN,GAP_EXTEND")
    ap.add_argument("--min-lead", type=int, default=3)
    ap.add_argument("--pairs-max-lead", type=int, default=10)
    ap.add_argument("--output", required=True)
    ap.add_argument("--pairs", required=True)
    return ap.parse_args(argv)


if __name__ == "__main__":
    main(parse_args())
