"""Targeted retrieval of split SNV records from the gnomAD Genomes tabix files."""

import gzip
import struct
import zlib
from bisect import bisect_right
from functools import partial

from .remote import BASE, batch, cache_bytes, cached_json, download


def index_offsets(cache, chrom, url):
    """Read the TBI linear index. Every entry starts a 16,384-base window."""
    path = cache / "index" / (chrom + ".tbi")
    if not path.exists():
        cache_bytes(path, download(url + ".tbi"))
    data = gzip.decompress(path.read_bytes())
    nref, _, _, _, _, _, _, length = struct.unpack_from("<8i", data, 4)
    if (
        data[:4] != b"TBI\x01"
        or nref != 1
        or data[36 : 36 + length].rstrip(b"\0").decode() != chrom
    ):
        raise ValueError(f"Unexpected tabix index: {path}")
    offset = 36 + length
    (nbin,) = struct.unpack_from("<i", data, offset)
    offset += 4
    for _ in range(nbin):
        _, chunks = struct.unpack_from("<Ii", data, offset)
        offset += 8 + 16 * chunks
    (count,) = struct.unpack_from("<i", data, offset)
    return [vo >> 16 for vo in struct.unpack_from(f"<{count}Q", data, offset + 4)]


def decode(data, start, chrom):
    """Decode complete BGZF blocks, discarding the two potentially partial lines."""
    cursor = data.find(b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0")
    if cursor < 0:
        cursor = data.find(b"BC\x02\0") - 12
    if cursor < 0:
        raise ValueError(f"No BGZF block at {chrom} byte {start}")
    blocks = []
    offsets = []
    uncompressed = 0
    while cursor + 18 <= len(data):
        size = struct.unpack_from("<H", data, cursor + 16)[0] + 1
        if cursor + size > len(data):
            break
        raw = zlib.decompress(data[cursor : cursor + size], 31)
        offsets.append((uncompressed, start + cursor))
        blocks.append(raw)
        uncompressed += len(raw)
        cursor += size
    payload = b"".join(blocks)
    rows = []
    left = payload.find(b"\n") + 1
    last = payload.rfind(b"\n")
    while left < last:
        right = payload.index(b"\n", left)
        if payload[left] != ord("#"):
            c, pos = payload[left : left + 80].split(b"\t", 2)[:2]
            if c.decode() != chrom or (rows and int(pos) < rows[-1][0]):
                raise ValueError(f"Unsorted or unexpected VCF records for {chrom}")
            index = bisect_right(offsets, (left, float("inf"))) - 1
            rows.append((int(pos), offsets[index][1], left, right))
        left = right + 1
    return rows, payload


def read_interval(chrom, positions, url, linear):
    """Interpolate within the linear index, then require records on BOTH flanks.

    A successful empty query is meaningful. A failed or incomplete read must never
    be interpreted as absence of a population allele.
    """
    first, last = positions[0], positions[-1]
    i, j = (first - 1) // 16384, (last - 1) // 16384 + 1
    if i >= len(linear):
        raise ValueError(f"No tabix window for {chrom}:{first}")
    while i and not linear[i]:
        i -= 1
    while j < len(linear) and linear[j] <= linear[i]:
        j += 1
    if j == len(linear):
        raise ValueError(f"No right flanking index window for {chrom}:{last}")
    x0, x1 = i * 16384 + 1, j * 16384 + 1
    lo, hi = linear[i], linear[j]
    wanted = set(positions)
    history = []
    for attempt in range(11):
        middle = (first + last) // 2
        guess = lo + int((hi - lo) * (middle - x0) / max(1, x1 - x0))
        half = int(max(116000, (last - first) * 150 + 62000) * (1.38**attempt))
        start = max(0, guess - half)
        buf = download(url, start, start + 2 * half - 1)
        rows, payload = decode(buf, start, chrom)
        if not rows:
            continue
        low, high = rows[0][0], rows[-1][0]
        history.append([start, len(buf), low, high])
        if low < first and high > last:
            records = [payload[a:b].decode() for pos, _, a, b in rows if pos in wanted]
            return {"chrom": chrom, "sites": positions, "spans": history, "records": records}
        if low >= first and high > last:
            x1, hi = rows[0][:2]
            if x1 <= x0 or hi <= lo:
                lo = max(0, hi - half * 2)
                x0 = first - 1
        elif high <= last and low < first:
            x0, lo = rows[-1][:2]
            if x1 <= x0 or hi <= lo:
                hi = lo + half * 2
                x1 = last + 1
        else:
            x0, lo = rows[0][:2]
            x1, hi = rows[-1][:2]
    raise ValueError(f"Incomplete gnomAD interval at {chrom}:{first}-{last}")


def windows(chrom, sites):
    positions = []
    for pos in sites:
        if positions and (pos - positions[-1] > 500 or pos - positions[0] > 1800):
            yield chrom, positions
            positions = []
        positions.append(pos)
    if positions:
        yield chrom, positions


def variants(cache, calls, workers):
    def load_index(chrom):
        url = BASE + f"vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
        return chrom, (url, index_offsets(cache, chrom, url))

    indices = dict(batch("VCF indices", load_index, calls, workers))

    def query(job):
        chrom, ps = job
        path = cache / "ranges" / f"{chrom}_{ps[0]}_{ps[-1]}.json.gz"
        data = cached_json(path, partial(read_interval, chrom, ps, *indices[chrom]))
        left, right = data["spans"][-1][2:]
        if data["chrom"] != chrom or data["sites"] != ps or left >= ps[0] or right <= ps[-1]:
            raise ValueError(f"Incompatible cached interval {path}. Use a fresh cache.")
        return data["records"]

    jobs = (job for c, sites in calls.items() for job in windows(c, sites))
    for records in batch("gnomAD sites", query, jobs, workers):
        yield from records
