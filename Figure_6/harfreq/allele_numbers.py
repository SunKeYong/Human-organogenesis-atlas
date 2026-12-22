"""Read only the required partitions of gnomAD v4.1 Genomes all-sites AN.

This compact reader is specific to the published Hail 0.2.122 table. The release
TSV has only total AN. Group-level callability requires the stratified Hail table.
"""

import gzip
import json
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import partial
from struct import unpack_from

try:
    from compression.zstd import decompress
except ImportError:
    from zstandard import decompress

from .remote import HT, batch, cache_bytes, cached_json, download

RANK = {f"chr{i}": i for i in range(1, 23)}
RANK.update(chrX=23, chrY=24)
ROW_TYPE = "+EBaseStruct{locus:EBaseStruct{contig:+EBinary,position:+EInt32},AN:+EArray[EInt64]}"
# Skip 34 unsigned LEB128 integers for rows outside the target set.
VALUES = re.compile(rb"(?:[\x80-\xff]*[\x00-\x7f]){34}")


def check(ok):
    if not ok:
        raise ValueError("Unexpected gnomAD v4.1 Hail metadata, index or record")


def blocks(data):
    offset = 0
    result = []
    while offset + 8 <= len(data):
        size, expected = unpack_from("<II", data, offset)
        if offset + 4 + size > len(data):
            break
        check(size >= 4 and expected <= 65536)
        if expected:
            raw = decompress(data[offset + 8 : offset + 4 + size])
            check(len(raw) == expected)
            result.append(raw)
        offset += 4 + size
    return b"".join(result)


class Reader:
    """Hail blocked stream with unsigned LEB128 integers and length-prefixed strings."""

    def __init__(self, data):
        self.data = data
        self.i = 0

    def number(self):
        value = 0
        for shift in range(0, 64, 7):
            b = self.data[self.i]
            self.i += 1
            value |= (b & 127) << shift
            if b < 128:
                return value
        raise ValueError("Invalid LEB128 value")

    def string(self):
        length = self.number()
        self.i += length
        return self.data[self.i - length : self.i].decode()

    def bitmap(self):
        check(self.data[self.i : self.i + 5] == bytes(5))
        self.i += 5


def metadata(cache, component):
    path = cache / "ht" / (component + "metadata.json.gz")
    if not path.exists():
        source = HT + (component + "/" if component else "") + "metadata.json.gz"
        data = download(source)
        if not data.startswith(b"\x1f\x8b"):
            data = gzip.compress(data)
        json.loads(gzip.decompress(data))
        cache_bytes(path, data)
    with gzip.open(path) as f:
        return json.load(f)


def group_indices(cache, groups):
    path = cache / "ht" / "globalsexample"
    if not path.exists():
        (part,) = metadata(cache, "globals")["_partFiles"]
        cache_bytes(path, download(HT + "globals/parts/" + part))
    reader = Reader(blocks(path.read_bytes()))
    check(reader.number() == 1 and reader.number() == 34)
    reader.bitmap()
    fields = []
    for _ in range(34):
        record = {}
        for _ in range(reader.number()):
            check(reader.number() == 0)
            key = reader.string()
            record[key] = reader.string()
        fields.append(record)
    check(reader.number() == 34)
    samples = [reader.number() for _ in fields]
    check(reader.number() == 0 and samples[0] == 76215 and fields[0] == {"group": "adj"})
    return [fields.index({"gen_anc": g, "group": "adj"}) for g in groups]


def leaf_index(cache, j, part, count):
    """Root entries point to the first locus and virtual offset of each 4096-row leaf."""
    path = cache / "an" / f"idx.{j}.bin"
    if not path.exists():
        tail = download(HT + "index/" + part + ".idx/index", -4096)
        start = tail.rfind(b"\x28\xb5\x2f\xfd") - 8
        check(start >= 0 and unpack_from("<I", tail, start)[0] + 4 == len(tail) - start)
        cache_bytes(path, tail[start:])
    reader = Reader(blocks(path.read_bytes()))
    check(reader.number() == 1)
    n = reader.number()
    check(n == (count + 4095) // 4096)
    entries = []
    for i in range(n):
        reader.number()  # index file offset
        check(reader.number() == 4096 * i and reader.number() == 0)
        chrom = reader.string()
        entries.append((RANK[chrom], reader.number(), reader.number()))
    check(reader.i == len(reader.data) and entries == sorted(entries))
    return entries


def read_partition(cache, j, part, count, keys):
    index = leaf_index(cache, j, part, count)
    leaves = defaultdict(list)
    for chrom, pos in keys:
        k = bisect_right(index, (chrom, pos, float("inf"))) - 1
        if k >= 0:
            leaves[k].append((chrom, pos))
    records = {}
    wanted = set(keys)
    for k, targets in leaves.items():
        first_chrom, first_pos, offset = index[k]
        lower = offset >> 16
        upper = (index[k + 1][2] >> 16) + 65548 if k + 1 < len(index) else lower + 640000
        reader = Reader(blocks(download(HT + "rows/parts/" + part, lower, upper)))
        reader.i = offset & 65535
        previous = None
        for n in range(min(4096, count - 4096 * k)):
            check(reader.number() == 1 and reader.number() == 0)
            chrom = reader.string()
            pos = reader.number()
            key = (RANK[chrom], pos)
            check(
                (n > 0 or key == (first_chrom, first_pos)) and (previous is None or key > previous)
            )
            previous = key
            check(reader.number() == 34)
            reader.bitmap()
            if key in wanted:
                records[f"{chrom}:{pos}"] = [reader.number() for _ in range(34)]
            else:
                match = VALUES.match(reader.data, reader.i)
                check(match is not None)
                reader.i = match.end()
            if key >= targets[-1]:
                break
    return {"keys": keys, "records": records}


def allele_numbers(cache, calls, groups, workers):
    indices = group_indices(cache, groups)
    rows = metadata(cache, "rows")
    check(rows["_codecSpec"]["_eType"] == ROW_TYPE)
    parts = rows["_partFiles"]
    counts = metadata(cache, "")["components"]["partition_counts"]["counts"]
    ends = []
    for bound in rows["_jRangeBounds"]:
        locus = bound["end"]["locus"]
        ends.append((RANK.get(locus["contig"], 99), locus["position"]))
    check(ends == sorted(ends) and len(ends) == len(counts) == len(parts))
    partitions = defaultdict(list)
    for chrom, sites in calls.items():
        for pos in sites:
            key = (RANK[chrom], pos)
            partitions[bisect_left(ends, key)].append(key)

    def query(job):
        j, keys = job
        path = cache / "an" / f"AN.{j}.json.gz"
        d = cached_json(path, partial(read_partition, cache, j, parts[j], counts[j], keys))
        if d["keys"] != [list(k) for k in keys]:
            raise ValueError(f"Incompatible cached partition {path}. Use a fresh cache.")
        return d["records"]

    result = {}
    for records in batch("All-sites AN", query, partitions.items(), workers):
        for label, values in records.items():
            chrom, x = label.split(":")
            check(values[0] == sum(values[2:12]) == sum(values[12:14]))
            check(all(values[i + 2] == sum(values[14 + 2 * i : 16 + i * 2]) for i in range(10)))
            result[chrom, int(x)] = [values[i] for i in indices]
    return result
