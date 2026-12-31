"""Turns a single-sample gVCF into a VCF with one genotype for each position a caller needs.

A position is written as 0/0 only when every base of its reference allele lies in a reference block
that passes all the thresholds below. A position that fails, or that no record covers, is written
as ./. and is never taken to be reference.

Thresholds: FILTER is PASS, GQ >= 20 and DP >= 10. They are the lower bounds gnomAD applies to
genotypes (v3.1: https://gnomad.broadinstitute.org/news/2020-10-gnomad-v3-1-new-content-methods-annotations-and-data-availability).
GQ 20 is a 1 in 100 chance, on the Phred scale, that the genotype is wrong. With 10 reads, the
chance that all of them come from the same allele of a heterozygote is about 0.2%. In a reference
block the depth is MIN_DP, the lowest of the block, so one shallow base fails the whole block.
gnomAD also requires an allele balance between 0.2 and 0.8 in heterozygotes; that is not applied
here.

The same thresholds apply to variant records. A variant record that passes is copied as it is
(without <NON_REF>), for the caller's own preprocessor to normalise. A position overlapped by a
variant record that starts elsewhere is written as ./.
"""
from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

MIN_GQ = 20
MIN_DP = 10

# Columns expected from `bcftools query -f`
QUERY_FORMAT = "%CHROM\t%POS\t%INFO/END\t%REF\t%ALT\t%FILTER[\t%GT\t%GQ\t%DP\t%MIN_DP]\n"


@dataclass(frozen=True)
class Record:
    chrom: str
    pos: int
    end: int
    ref: str
    alts: tuple[str, ...]   # without <NON_REF>
    filter: str
    gt: str
    gq: int | None
    depth: int | None

    @property
    def is_block(self) -> bool:
        return not self.alts


@dataclass(frozen=True)
class Position:
    chrom: str
    pos: int
    rsid: str
    ref: str
    alt: str
    gene: str


@dataclass(frozen=True)
class Call:
    position: Position
    ref: str
    alt: str
    gt: str
    reason: str   # "" for a genotype that was kept, otherwise why it is ./.
    pos: int


def _number(text: str) -> int | None:
    return int(text) if text.isdigit() else None


def parse(line: str) -> Record:
    chrom, pos, end, ref, alt, filt, gt, gq, dp, min_dp = line.rstrip("\n").split("\t")
    alts = tuple(a for a in alt.split(",") if a not in ("<NON_REF>", "."))
    start = int(pos)
    lowest = _number(min_dp)
    return Record(chrom, start, _number(end) or start + len(ref) - 1, ref, alts, filt, gt, _number(gq),
                  lowest if lowest is not None and not alts else _number(dp))


def failure(record: Record) -> str:
    """Which thresholds the record misses, or "" when it passes them all."""
    missed = []
    if record.filter != "PASS":
        missed.append("filter")
    if record.gq is None or record.gq < MIN_GQ:
        missed.append("GQ")
    if record.depth is None or record.depth < MIN_DP:
        missed.append("DP")
    if "." in record.gt or any(int(a) > len(record.alts) for a in record.gt.replace("|", "/").split("/") if a != "."):
        missed.append("GT")
    return "+".join(missed)


def call(position: Position, records: Iterable[Record]) -> Call:
    last = position.pos + len(position.ref) - 1
    over = [r for r in records if r.chrom == position.chrom and r.pos <= last and r.end >= position.pos]

    def missing(reason: str) -> Call:
        return Call(position, position.ref, position.alt, "./.", reason, position.pos)

    variants = [r for r in over if not r.is_block]
    if variants:
        if len(variants) > 1 or variants[0].pos != position.pos:
            return missing("overlapping variant")
        variant = variants[0]
        reason = failure(variant)
        if reason:
            return missing(reason)
        return Call(position, variant.ref, ",".join(variant.alts), variant.gt, "", variant.pos)
    covered = {base for r in over for base in range(max(r.pos, position.pos), min(r.end, last) + 1)}
    if len(covered) < len(position.ref):
        return missing("no record")
    reasons = sorted({failure(r) for r in over} - {""})
    if reasons:
        return missing(",".join(reasons))
    return Call(position, position.ref, position.alt, "0/0", "", position.pos)


def convert(positions: Iterable[Position], records: Iterable[Record]) -> list[Call]:
    by_chrom: dict[str, list[Record]] = {}
    for record in records:
        by_chrom.setdefault(record.chrom, []).append(record)
    return [call(p, by_chrom.get(p.chrom, ())) for p in positions]


def vcf_text(sample: str, calls: Iterable[Call], contigs: Iterable[str]) -> str:
    header = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    header += [f"##contig=<ID={c}>" for c in contigs]
    header.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample]))
    order = {c: i for i, c in enumerate(contigs)}
    rows = dict.fromkeys(
        (order[c.position.chrom], c.pos, c.ref, c.alt, c.position.rsid, c.gt) for c in calls)
    body = [f"{list(order)[i]}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}"
            for i, pos, ref, alt, rsid, gt in sorted(rows)]
    return "\n".join(header + body) + "\n"
