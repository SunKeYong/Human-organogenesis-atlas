"""Reference checks and normalization. Internal sequence positions are 0-based."""
from functools import lru_cache
from selection import require, BASES

HALF = 1057
WIDTH = 2 * HALF


class Reference:
    """Read 2bit or indexed FASTA in small blocks without changing the input files."""

    def __init__(self, path, index=None):
        if path.suffix == ".2bit":
            from Bio import SeqIO
            self.stream = path.open("rb")
            records = SeqIO.parse(self.stream, "twobit")
            sequences = {f"chr{i}": records[f"chr{i}"].seq for i in range(1, 23)}
            self.length = {k: len(v) for k, v in sequences.items()}
            self.get = lambda c, start, end: str(sequences[c][start:end])
        else:
            import pysam
            index = index or path.with_name(path.name + ".fai")
            require(index.is_file(), f"Provide FASTA index {index}")
            self.stream = pysam.FastaFile(str(path), filepath_index=str(index))
            self.length = dict(zip(self.stream.references, self.stream.lengths))
            self.get = self.stream.fetch

    @lru_cache(maxsize=256)
    def block(self, chrom, block):
        start = block * 65536
        return self.get(chrom, start, min(start + 65536, self.length[chrom])).upper()

    def seq(self, chrom, lo, hi):
        if not 0 <= lo <= hi <= self.length[chrom]:
            raise ValueError(f"Bounds error at {chrom}:{lo}-{hi}")
        if lo == hi:
            return ""
        a, b = lo // 65536, (hi - 1) // 65536
        if a == b:
            return self.block(chrom, a)[lo % 65536:hi - 65536*a]
        return self.get(chrom, lo, hi).upper()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.block.cache_clear()
        self.stream.close()


def normalize(genome, chrom, start, ref, alt):
    """Return a minimal left-aligned, anchored genomic edit, or None on REF mismatch."""
    if genome.seq(chrom, start, start + len(ref)) != ref or ref == alt:
        return None
    require(ref and alt, "This CAUSALdb release uses nonempty source alleles")
    while ref[-1] == alt[-1] and max(len(ref), len(alt)) > 1:
        if min(len(ref), len(alt)) == 1:
            if start == 0:
                break
            prev = genome.seq(chrom, start - 1, start)
            ref, alt, start = prev + ref, prev + alt, start - 1
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        start, ref, alt = start + 1, ref[1:], alt[1:]
    return start, ref, alt


def scorer_edit(start, ref, alt):
    """Remove shared bases. An insertion is before the returned 1-based base."""
    while ref and alt and ref[0] == alt[0]:
        start, ref, alt = start + 1, ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return start + 1, ref or "-", alt or "-"


def anchor(src, dst, edge, right, k=17):
    """Find the nearest 17-mer that occurs just once in each window."""
    positions = range(edge, len(src) - k + 1) if right else range(edge-k, -1, -1)
    for i in positions:
        tag = src[i:i+k]
        if "N" in tag or src.find(tag) != i or src.find(tag, i+1) >= 0:
            continue
        j = dst.find(tag)
        if j < 0 or dst.find(tag, j+1) >= 0:
            continue
        if right and j >= edge:
            return i, j
        if not right and j+k <= edge:
            return i+k, j+k
    return None


def matching_pairs(row, hg19, hg38, source, target):
    """Compare the two tested haplotypes across assemblies, allowing a REF switch."""
    alleles = (row.ea, row.nea)
    span = max(map(len, alleles))
    c, d = row.hc, row.chrom
    p, q = row.hp - 1, row.pos - 1
    left_max = min(p, q)
    right_max = min(hg19.length[c] - p - span, hg38.length[d] - q - span)
    if min(left_max, right_max) >= 64:
        if hg19.seq(c, p-64, p+span+64) == hg38.seq(d, q-64, q+span+64):
            return {(i, i) for i in source & target}

    for width in (96, 384, 1536):
        left, right = min(width, left_max), min(width, right_max)
        if min(left, right) < 17:
            continue
        src = hg19.seq(c, p-left, p+span+right)
        dst = hg38.seq(d, q-left, q+span+right)
        lo = anchor(src, dst, left, False)
        hi = anchor(src, dst, left+span, True)
        if lo is None or hi is None:
            continue

        def haplotypes(seq, side, idx):
            suffix = seq[left+len(alleles[idx]):hi[side]]
            return tuple(seq[lo[side]:left] + allele + suffix for allele in alleles)

        return {(i, j) for i in source for j in target
                if haplotypes(src, 0, i) == haplotypes(dst, 1, j)}
    return set()


def indel_candidates(row, hg19, hg38):
    require(row.strand == "+" and len(row.ea) != len(row.nea), "Unexpected complex allele")
    pairs = ((row.ea, row.nea), (row.nea, row.ea))
    source = {i for i, (ref, alt) in enumerate(pairs)
              if normalize(hg19, row.hc, row.hp-1, ref, alt)}
    target = {i: normalize(hg38, row.chrom, row.pos-1, ref, alt)
              for i, (ref, alt) in enumerate(pairs)}
    target = {i: key for i, key in target.items() if key is not None}
    return target, matching_pairs(row, hg19, hg38, source, set(target))


def windows(seq, x, y):
    """Sequence starts 1,057 bases before the edit and includes deletion padding."""
    prefix, suffix = seq[:HALF], seq[HALF+len(x):]
    return tuple((prefix + allele + suffix)[:WIDTH] for allele in (x, y))


def strict_edit(genome, event):
    """Check both 2,114-bp sequences and replace empty alleles with right padding."""
    chrom, pos, x, y = event
    x, y = ("" if a == "-" else a for a in (x, y))
    k = pos - 1
    seq = genome.seq(chrom, k-HALF, k+HALF+max(0, len(x)-len(y)))
    before = windows(seq, x, y)
    require(all(len(s) == WIDTH for s in before) and before[0] != before[1],
            f"Invalid scoring windows at {chrom}:{pos}")
    if set("".join(before)) - BASES:
        return None, "nonACGT_in_2114bp"
    if seq[HALF:HALF+len(x)] != x:
        require(len(x) == len(y) == 1 and seq[HALF] not in (x, y), "Unexpected REF mismatch")
        return None, "ALT_ALT"
    if not x or not y:
        pad = seq[HALF+len(x)]
        x, y = x + pad, y + pad
        require(before == windows(seq, x, y), f"Right padding altered {chrom}:{pos}")
    require(x and y and not (set(x+y) - BASES) and seq[HALF:HALF+len(x)] == x,
            f"Invalid model REF at {chrom}:{pos}")
    return (chrom, pos, x, y), None
