"""Intersect disjoint hg38 BED4 intervals with UCSC hg38-to-panTro6 chains."""

import gzip
import itertools
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass, field
from urllib.parse import quote

import pysam

DNA = set("ACGT")
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


@dataclass(frozen=True)
class Block:
    start: int
    end: int
    query: str
    size: int
    strand: str
    qstart: int  # In the chain's strand-relative coordinate system
    chain: int

    def forward_query(self, left, right):
        # 将 chain 内部的方向坐标还原为 panTro6 正链坐标。
        start = self.qstart + left - self.start
        end = self.qstart + right - self.start
        if self.strand == "-":
            return self.size - end, self.size - start
        return start, end


@dataclass
class Region:
    start: int
    end: int
    name: str
    blocks: list[Block] = field(default_factory=list)

    def overlaps(self):
        for block in self.blocks:
            yield block, max(block.start, self.start), min(block.end, self.end)


def read_bed(path, human):
    regions = defaultdict(list)
    seen = set()
    with path.open() as bed:
        for line in bed:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            chrom, start, end, label = line.split()
            start, end = int(start), int(end)
            if not 0 <= start < end <= human.get_reference_length(chrom):
                raise ValueError(f"Invalid BED interval: {line.strip()}")
            if label in seen:
                raise ValueError(f"Repeated BED name: {label}")
            regions[chrom].append(Region(start, end, label))
            seen.add(label)
    if not seen:
        raise ValueError("Empty BED file")
    for chrom, group in regions.items():
        group.sort(key=lambda r: r.start)
        if any(a.end > b.start for a, b in itertools.pairwise(group)):
            raise ValueError(f"Merge overlapping intervals on {chrom} before calling")
    return regions


def intersect(path, regions, human, chimp):
    """Keep ungapped blocks, skipping chains that cannot touch any interval."""
    ends = {c: [r.end for r in group] for c, group in regions.items()}
    active = False
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as chain:
        for line in chain:
            if line.startswith(b"chain "):
                if active:
                    raise ValueError("Unterminated chain")
                _, _, chrom, size, strand, x, end, q, qsize, qstrand, y, qend, cid = (
                    line.decode().split()
                )
                x, end, y, qend, qsize, cid = map(int, (x, end, y, qend, qsize, cid))
                group = regions.get(chrom, [])
                i = bisect_right(ends.get(chrom, []), x)
                active = i < len(group) and group[i].start < end
                if active and (
                    strand != "+"
                    or qstrand not in ("+", "-")
                    or human.get_reference_length(chrom) != int(size)
                    or not 0 <= x < end <= int(size)
                    or not 0 <= y < qend <= qsize
                ):
                    raise ValueError(f"Chain {cid}: invalid header or hg38 size mismatch")
            elif active and line.strip():
                fields = line.split()
                width = int(fields[0])
                if width <= 0:
                    raise ValueError(f"Invalid block in chain {cid}")
                while i < len(group) and group[i].end <= x:
                    i += 1
                j = i
                while j < len(group) and group[j].start < x + width:
                    if chimp.get_reference_length(q) != qsize:
                        raise ValueError(f"panTro6 size mismatch for {q}")
                    group[j].blocks.append(Block(x, x + width, q, qsize, qstrand, y, cid))
                    j += 1
                x += width
                y += width
                if len(fields) == 1:
                    if x != end or y != qend:
                        raise ValueError(f"Incorrect terminal coordinates in chain {cid}")
                    active = False
                else:
                    dt, dq = map(int, fields[1:])
                    if dt < 0 or dq < 0 or not dt + dq:
                        raise ValueError(f"Invalid gap in chain {cid}")
                    x += dt
                    y += dq
    if active:
        raise ValueError("Truncated chain file")


def substitutions(chrom, region, human, chimp):
    aliases = ",".join(quote(s, safe="") for s in region.name.replace(",", ";").split(";"))
    for block, left, right in region.overlaps():
        start, end = block.forward_query(left, right)
        ref = human.fetch(chrom, left, right).upper()
        query = chimp.fetch(block.query, start, end).upper()
        # 比较前，将负链片段反向互补到 hg38 正链方向。
        if block.strand == "-":
            query = query.translate(COMPLEMENT)[::-1]
        for i, (h, p) in enumerate(zip(ref, query, strict=True)):
            if h == p or h not in DNA or p not in DNA:
                continue
            x = left + i
            ptpos = start + i + 1 if block.strand == "+" else end - i
            distance = min(x - block.start, block.end - 1 - x)
            info = (
                f"HAR={aliases};PTCHR={block.query};PTPOS={ptpos};"
                f"PTSTR={block.strand};CHAIN={block.chain};DIST={distance}"
            )
            yield x + 1, (h, p, info)


def call(bed, hg38, panTro6, chain):
    """Return ordered hg38 contig sizes and one biallelic record per differing position."""
    with pysam.FastaFile(str(hg38)) as human, pysam.FastaFile(str(panTro6)) as chimp:
        regions = read_bed(bed, human)
        intersect(chain, regions, human, chimp)
        sizes = {}
        calls = {}
        for chrom in human.references:
            if chrom not in regions:
                continue
            sites = {}
            for region in regions[chrom]:
                blocks = region.blocks
                if len({b.chain for b in blocks}) > 1 or any(
                    a.end > b.start for a, b in itertools.pairwise(blocks)
                ):
                    raise ValueError(f"Non-unique alignment for {region.name}")
                aligned = sum(right - left for _, left, right in region.overlaps())
                # 按 hg38 区间的比对覆盖率筛选，恰好达到 99% 也保留。
                if 100 * aligned >= 99 * (region.end - region.start):
                    sites.update(substitutions(chrom, region, human, chimp))
            if sites:
                sizes[chrom] = human.get_reference_length(chrom)
                calls[chrom] = sites
        return sizes, calls
