"""Stable row identifiers and projection of externally reviewed evidence."""
import csv
import gzip
from typing import NamedTuple
from selection import COLUMNS, require


class Row(NamedTuple):
    i: int
    src: int
    hc: str
    hp: int
    strand: str
    chrom: str
    pos: int
    rsid: str
    ea: str
    nea: str

    def key(self):
        # Swapping EA/NEA must not merge distinct loci, rsIDs or builds.
        return (self.chrom, self.pos, self.rsid, *sorted((self.ea, self.nea)),
                self.hc, self.hp, self.strand)


def rows(path):
    with path.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        require(tuple(next(reader)) == COLUMNS, "Check the mapped row table")
        for n, values in enumerate(reader, 1):
            i, src, hc, hp, strand, chrom, pos, rsid, ea, nea = values
            require(int(i) == n, "Mapped rows have been reordered")
            yield Row(n, int(src), hc, int(hp), strand, chrom, int(pos), rsid, ea, nea)


def table(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as fh:
        yield from csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
