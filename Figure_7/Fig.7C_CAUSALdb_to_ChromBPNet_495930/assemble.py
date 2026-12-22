"""Resolve unique comparisons from source rows, references and frozen external evidence."""
from collections import Counter, defaultdict
import json
import gzip
from alleles import Reference, indel_candidates, scorer_edit, strict_edit
from records import rows, table
from selection import BASES, COMP, LIFT, STEM, digest, emit, require

AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
RAW = STEM + ".hg38.chrombpnet.tsv"
STRICT = STEM + ".hg38.no_dash.tsv"
SNV_BASES = {"GRCh38_registry", "GRCh37_registry_and_identical_hg38_context"}
INDEL_BASES = {"unique_GRCh38_registry_event", "GRCh37_resolves_two_GRCh38_events",
               "GRCh37_registry_and_matched_hg38_haplotypes", "both_insertion_and_deletion_possible"}


def read_evidence(folder, mapped):
    manifest = json.loads((folder / "manifest.json").read_text())
    require(digest(mapped) == manifest["map_sha256"], "Map mismatch. Do not reuse row-indexed evidence.")
    for filename, sha in manifest["sha256"].items():
        require(digest(folder / filename) == sha, f"Evidence checksum mismatch for {filename}")
    prior = {int(h["group"]): (int(h["rank"]), h["basis"], h["r19"], h["r38"])
             for h in table(folder / "legacy.tsv.gz")}
    registry = {int(h["group"]): (h["r19"], h["r38"], h["ncbi"])
                for h in table(folder / "registry.tsv.gz")}
    studies = defaultdict(set)
    for h in table(folder / "studies.tsv.gz"):
        require(int(h["n"]) > 0 and h["proof"], "Invalid original study record")
        studies[int(h["group"])].add((h["build"], h["event"]))
    return prior, registry, studies, manifest["historical_unsuffixed_ids"]


def snv(row, archived, hg19, hg38, model):
    # A previously rejected pair stays on hold even when one base matches the FASTA.
    if archived and archived[1] not in SNV_BASES:
        return [], archived[1]
    ref = model.seq(row.chrom, row.pos-1, row.pos)
    options = (row.ea, row.nea)
    if ref not in BASES:
        return [], "ambiguous_hg38_base"
    require(ref == hg38.seq(row.chrom, row.pos-1, row.pos), f"Different hg38 references at {row.i}")
    if not archived:
        prev = hg19.seq(row.hc, row.hp-1, row.hp)
        if row.strand == "-":
            prev = prev.translate(COMP)
        if row.hc != row.chrom or prev not in options or ref not in options:
            return [], "reference_or_locus_conflict"
    if ref not in options:
        return [(row.pos, *sorted(options))], "ALT_ALT"
    return [(row.pos, ref, row.nea if row.ea == ref else row.ea)], "reference_checked"


def from_study(row, pairs, observations):
    """Use confirmed published changes only, in their reported assembly."""
    lengths = (len(row.ea), len(row.nea))
    found = set()
    for build, event in observations:
        require(build in {"19", "38"} and event in {"ins", "del"}, "Bad study annotation")
        index = 0 if build == "19" else 1
        ref = lengths.index(min(lengths) if event == "ins" else max(lengths))
        choices = {pair[1] for pair in pairs if pair[index] == ref}
        require(len(choices) == 1, f"Study direction incompatible with group {row.i}")
        found.update(choices)
    return sorted(found)


def indel(row, archived, support, observations, hg19, hg38):
    if archived:
        _, basis, r19, r38 = archived
        if basis not in INDEL_BASES:
            return [], basis
        ncbi = "."
    else:
        require(support is not None, f"Missing registry evidence at {row.i}")
        r19, r38, ncbi = support
    target, pairs = indel_candidates(row, hg19, hg38)
    if not pairs:
        require(not observations, f"No matched haplotypes at {row.i}")
        return [], "build_haplotypes_unresolved"
    valid = {(i, j) for i, j in pairs
             if (not r19.isdigit() or str(i) in r19) and (not r38.isdigit() or str(j) in r38)}
    conflict = {"no_match", "other_chr"}
    if not valid or r19 in conflict or r38 in conflict:
        require(not observations, f"Study and registry conflict at {row.i}")
        return [], "registry_or_build_conflict"
    if observations:
        choices = from_study(row, valid, observations)
        reason = "study_specific"
    else:
        # The historical policy for newly reviewed cases treated a two-way
        # GRCh37 placement as ambiguous even if one option fit the GRCh38 panel.
        if archived:
            ambiguous = basis == "both_insertion_and_deletion_possible"
        else:
            ambiguous = r19 == "01" or (r38 == "01" and len(pairs) > 1)
        choices = sorted({j for _, j in valid})
        if ambiguous or len(choices) != 1:
            return [], "direction_unresolved"
        if r38 == "absent" and (ncbi in conflict or
                                (ncbi.isdigit() and str(choices[0]) not in ncbi)):
            return [], "NCBI_or_build_conflict"
        reason = "registry_checked"
    edits = [scorer_edit(*target[j]) for j in choices]
    require(all((x == "-") != (y == "-") for _, x, y in edits), f"Complex edit at {row.i}")
    return edits, reason


def identifier(row, prior, reason, edit, multiple, historical_names):
    if prior:
        sid = f"rank_ID_{prior[0]}"
        direction = "insertion" if edit[1] == "-" else "deletion"
        if multiple and historical_names.get(sid) != direction:
            sid += "__" + direction
        return sid
    sid = f"T1209_{row.i:06d}"
    if reason == "study_specific":
        sid += "_ins" if edit[1] == "-" else "_del"
    return sid


def collect(mapped, evidence, hg19, hg38, model):
    prior, registry, studies, historical_names = read_evidence(evidence, mapped)
    group_index, assignments, owners = {}, {}, {}
    stats = Counter()
    for row in rows(mapped):
        stats["input_rows"] += 1
        key = row.key()
        if key in group_index:
            continue
        group_index[key] = row.i
        old = prior.pop(row.i, None)
        support = registry.pop(row.i, None)
        obs = studies.pop(row.i, set())
        if row.chrom not in AUTOSOMES:
            edits, reason = [], "not_primary_chromosome"
        elif len(row.ea) == len(row.nea) == 1:
            require(not obs and not support, "Indel evidence assigned to SNV")
            edits, reason = snv(row, old, hg19, hg38, model)
        else:
            edits, reason = indel(row, old, support, obs, hg19, hg38)
        if not edits:
            stats["unresolved_groups"] += 1
        stats["extra_directions"] += max(0, len(edits) - 1)
        events = []
        for edit in edits:
            event = (row.chrom, *edit)
            events.append(event)
            sid = identifier(row, old, reason, edit, len(edits) > 1, historical_names)
            # Prefer an established ID, then the lower prior rank or first input row.
            priority = (0, old[0]) if old else (1, row.i)
            if event in owners:
                stats["merged_events"] += 1
            if event not in owners or priority < owners[event][0]:
                owners[event] = (priority, sid)
        assignments[row.i] = (reason, events)
    require(not prior and not registry and not studies, "Some evidence was not used")
    stats["groups"] = len(group_index)
    stats["swapped_collapsed"] = stats["input_rows"] - stats["groups"]
    ids = {k: owner[1] for k, owner in owners.items()}
    require(len(set(ids.values())) == len(ids), "Variant IDs are not unique")
    return stats, group_index, assignments, ids


def export(out, model, ids, stats):
    accepted = set()
    with ((out / RAW).open("w") as all_rows, (out / STRICT).open("w") as good,
          (out / "strict_excluded.tsv").open("w") as excluded):
        emit(excluded, "chrom", "pos", "allele1", "allele2", "variant_id", "reason")
        for edit in sorted(ids, key=lambda e: (int(e[0][3:]), *e[1:])):
            sid = ids[edit]
            emit(all_rows, *edit, sid)
            strict, reason = strict_edit(model, edit)
            if reason:
                stats[reason] += 1
                emit(excluded, *edit, sid, reason)
                continue
            emit(good, *strict, sid)
            accepted.add(sid)
            kind = "insertion" if edit[2] == "-" else "deletion" if edit[3] == "-" else "snv"
            stats[kind] += 1
    stats.update(standard=len(ids), strict=len(accepted))
    stats["standard_sha256"] = digest(out / RAW)
    stats["strict_sha256"] = digest(out / STRICT)
    return accepted


def write_map(out, mapped, groups, assignments, ids, accepted, stats):
    with gzip.open(out / "source_to_model.tsv.gz", "wt") as fh:
        emit(fh, "row", "group", "scope", "basis", "standard_ids", "strict_ids")
        for row in rows(mapped):
            group = groups[row.key()]
            reason, events = assignments[group]
            names = [ids[e] for e in events]
            scope = "study_specific" if reason == "study_specific" else "variant"
            if not names:
                stats["unresolved_rows"] += 1
                scope = "review"
            emit(fh, row.i, group, scope, reason, "|".join(names),
                 "|".join(x for x in names if x in accepted))


def assemble(out, evidence, ref19, ref38, fasta, fai=None):
    mapped = out / LIFT
    with (Reference(ref19) as hg19, Reference(ref38) as hg38, Reference(fasta, fai) as model):
        stats, groups, assignments, ids = collect(mapped, evidence, hg19, hg38, model)
        accepted = export(out, model, ids, stats)
        write_map(out, mapped, groups, assignments, ids, accepted, stats)
    return dict(stats)
