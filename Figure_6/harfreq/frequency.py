"""Minimum estimated human reference-base frequency across five ancestry groups."""

from collections import defaultdict
from fractions import Fraction


GROUPS = ("afr", "amr", "eas", "nfe", "sas")


def ref_frequency(numbers, alleles):
    """Sum per-ALT AC/AN, allowing split alleles to have different denominators."""
    if not numbers or min(numbers) <= 0:
        return "."
    estimates = []
    for group in GROUPS:
        nonref = Fraction(0)
        for info in alleles.values():
            ac, an = int(info["AC_" + group]), int(info["AN_" + group])
            if not 0 <= ac <= an:
                raise ValueError(f"Invalid {group} allele counts: {ac}/{an}")
            if an == 0:
                return "."
            nonref += Fraction(ac, an)
        if nonref > 1:
            return "."
        estimates.append(1 - nonref)
    return f"{float(min(estimates)):.11f}".rstrip("0").rstrip(".")


def annotate(cache, calls, workers):
    """Use all PASS SNV alleles, including those different from both reference assemblies."""
    # 只有从公共数据库重新获取数据时才加载联网与解压依赖。
    from .allele_numbers import allele_numbers
    from .sites import variants

    if not calls:
        return {}
    hits = defaultdict(dict)
    for line in variants(cache, calls, workers):
        chrom, raw_pos, _, ref, alt, _, quality, info = line.split("\t")
        pos = int(raw_pos)
        if quality != "PASS" or len(ref) != 1 or alt not in {"A", "C", "G", "T"}:
            continue
        if ref != calls[chrom][pos][0] or alt in hits[chrom, pos] or alt == ref:
            raise ValueError(f"Unexpected reference or duplicate ALT at {chrom}:{pos}")
        hits[chrom, pos][alt] = dict(
            token.split("=", 1) for token in info.split(";") if "=" in token
        )
    numbers = allele_numbers(cache, calls, GROUPS, workers)
    return {
        (chrom, pos): ref_frequency(numbers.get((chrom, pos)), hits[chrom, pos])
        for chrom, sites in calls.items()
        for pos in sites
    }
