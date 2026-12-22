"""Filter CAUSALdb and lift 1-based loci, preserving the original strand and row IDs."""
import csv
import gzip
import hashlib
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

FIELDS = ("chr", "bp", "rsid", "ea", "nea")
STEM = "causaldb_PIP005"
SOURCE = STEM + ".hg19.txt"
MAPPED = STEM + ".hg38.txt"
LIFT = "mapped_rows.tsv"
COLUMNS = ("row", "hg19_row", "chr19", "bp19", "strand", "chrom", "pos", "rsid", "ea", "nea")
COMP = str.maketrans("ACGT", "TGCA")
BASES = set("ACGT")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with Path(path).open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def emit(fh, *values):
    fh.write("\t".join(map(str, values)) + "\n")


def select(source, out):
    """Keep strictly positive PIP above 0.05. No study-level or peak filter."""
    seen = set()
    n = eligible = negative = 0
    fingerprint = hashlib.sha256()
    reader = gzip.open if source.suffix == ".gz" else open
    with reader(source, "rb") as fh:
        line = next(fh)
        fingerprint.update(line)
        header = line.decode("utf-8-sig").rstrip("\r\n").split("\t")
        idx = [header.index(f) for f in FIELDS]
        pip_index = header.index("susie")
        # Only split all columns for retained rows. The uncompressed table is ~7 GB.
        right = len(header) - pip_index - 1
        for n, line in enumerate(fh, 1):
            fingerprint.update(line)
            tail = line.rstrip(b"\r\n").rsplit(b"\t", right + 1)
            if len(tail) < 2:
                raise ValueError(f"Malformed CAUSALdb row {n}")
            value = tail[1] if pip_index else tail[0]
            if value in (b"", b"NA", b"NaN", b"nan", b"."):
                continue
            pip = float(value)
            if not math.isfinite(pip):
                continue
            # The archived release contains negative values (e.g. -1.0).
            if pip < 0:
                negative += 1
            if pip <= 0.05:
                continue
            fields = line.decode().rstrip("\r\n").split("\t")
            require(len(fields) == len(header), f"Incomplete row {n}")
            chrom, bp, rsid, ea, nea = (fields[i] for i in idx)
            require(int(bp) > 0 and rsid and ea and nea and ea != nea, f"Invalid allele row {n}")
            seen.add((int(chrom), int(bp), rsid, ea, nea))
            eligible += 1
    require(seen, "No records passed the PIP threshold")
    with (out / SOURCE).open("w", newline="") as fh:
        emit(fh, *FIELDS)
        for row in sorted(seen):
            emit(fh, *row)
    return dict(database_rows=n, negative_susie=negative, pip_rows=eligible, hg19_unique=len(seen),
                database_sha256=fingerprint.hexdigest(), hg19_sha256=digest(out / SOURCE))


def lift_positions(out, executable, chain):
    """Lift one base per record. The two alleles are still EA and NEA."""
    with TemporaryDirectory(dir=out) as temp:
        work = Path(temp)
        work.chmod(0o755)
        bed, lifted, lost = (work / f for f in ("input.bed", "lifted.bed", "lost.bed"))
        with (out / SOURCE).open() as fh, bed.open("w") as dst:
            rows = csv.reader(fh, delimiter="\t")
            require(tuple(next(rows)) == FIELDS, "Invalid five-column hg19 table")
            for i, (chrom, bp, *_rest) in enumerate(rows, 1):
                emit(dst, "chr" + chrom, int(bp) - 1, bp, i, 0, "+")
        subprocess.run([str(executable), "-bedPlus=6", "-tab", str(bed), str(chain),
                        str(lifted), str(lost)], check=True)
        return join_lift(out, lifted, lost)


def join_lift(out, lifted, lost):
    with lost.open() as fh:
        missing = {int(s.split("\t")[3]) for s in fh if not s.startswith("#")}
    kept = held = total = 0
    with ((out / SOURCE).open() as src, lifted.open() as hits,
          (out / MAPPED).open("w") as dest, (out / LIFT).open("w") as full,
          (out / (STEM + ".hg19.unmapped.txt")).open("w") as miss,
          (out / (STEM + ".hg38.reverse_review.tsv")).open("w") as rev):
        emit(dest, *FIELDS)
        emit(miss, *FIELDS)
        emit(full, *COLUMNS)
        emit(rev, "chr_hg38", "mapped_bp_hg38", "rsid", "ea_hg19", "nea_hg19", "input_row")
        rows = csv.reader(src, delimiter="\t")
        next(rows)
        for total, original in enumerate(rows, 1):
            hc, hp, rs, ea, nea = original
            if total in missing:
                emit(miss, *original)
                continue
            chrom, start, bp, row, _, strand = next(hits).rstrip().split("\t")
            require(int(row) == total and int(start) + 1 == int(bp) and strand in ("+", "-"),
                    f"Non-unique, reordered or invalid lift at row {total}")
            if strand == "-":
                if ea not in BASES or nea not in BASES:
                    emit(rev, chrom.removeprefix("chr"), bp, rs, ea, nea, total)
                    held += 1
                    continue
                ea, nea = ea.translate(COMP), nea.translate(COMP)
            kept += 1
            emit(dest, chrom.removeprefix("chr"), bp, rs, ea, nea)
            emit(full, kept, total, "chr" + hc, hp, strand, chrom, bp, rs, ea, nea)
        require(next(hits, None) is None and total == kept + held + len(missing),
                "Inconsistent liftOver row counts")
    return dict(unmapped=len(missing), lifted=kept + held, reverse_indels=held, mapped=kept,
                hg38_sha256=digest(out / MAPPED), map_sha256=digest(out / LIFT))
