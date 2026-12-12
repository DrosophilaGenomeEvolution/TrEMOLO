#!/usr/bin/env python3
"""Build deterministic data and a self-contained Quarto source for TrEMOLO."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Optional
from te_candidate_provenance import read_provenance, EVIDENCE_COLUMNS
from report_frequency_depth import attach_frequency_depth


REPORT_SCHEMA_VERSION = "1.9.0"
TE_INFO_COLUMNS = (
    "chrom",
    "start",
    "end",
    "te_call",
    "strand",
    "tsd",
    "identity",
    "coverage",
    "te_size",
    "new_position",
    "frequency",
    "frequency_with_clipped",
    "sv_size",
    "tremolo_id",
    "event_type",
)
MISSING_VALUES = {"", ".", "NONE", "NONE-FREQA", "NONE-FREQB", "INSIDER"}
PLACEHOLDER_STYLE = "<!-- TREMOLO_REPORT_STYLE -->"
PLACEHOLDER_DATA = "<!-- TREMOLO_REPORT_DATA -->"
PLACEHOLDER_SCRIPT = "<!-- TREMOLO_REPORT_SCRIPT -->"
PLACEHOLDER_TITLE = "%%TREMOLO_REPORT_TITLE%%"
PLACEHOLDER_AUTHOR = "%%TREMOLO_REPORT_AUTHOR%%"

RESIDENT_COPY_COLUMNS = (
    "copy_id", "target", "chrom", "start", "end", "strand", "primary_te",
    "te_candidates", "consensus_coverage", "identity", "aligned_bp",
    "fragment_count", "candidate_count", "status", "structure",
)
RESIDENT_MATCH_COLUMNS = (
    "match_id", "copy_id", "target", "chrom", "start", "end", "strand",
    "te_name", "consensus_length", "consensus_covered_bp",
    "consensus_coverage", "identity", "bitscore", "best_evalue",
    "fragment_count", "tier", "assignment",
)
AMBIGUOUS_CALL_COLUMNS = (
    "candidate_group_id", "source", "chrom", "start", "end", "event_id",
    "tremolo_id", "event_type", "reported_te", "candidate_te", "assignment",
    "candidate_rank", "candidate_count", "evidence_count", "evidence_fraction",
    "evidence_channels", "ambiguity_type",
)


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def optional_number(value: str) -> Optional[float]:
    if value in MISSING_VALUES:
        return None
    try:
        number = float(value.replace(",", "."))
    except ValueError:
        return None
    if number != number or number in {float("inf"), float("-inf")}:
        return None
    return number


def display_number(value: Optional[float]) -> Optional[float | int]:
    if value is None:
        return None
    return int(value) if value.is_integer() else value


def classify_source(tremolo_id: str) -> str:
    if "_INSIDER" in tremolo_id:
        return "INSIDER"
    if "_OUTSIDER" in tremolo_id:
        return "OUTSIDER"
    return "UNKNOWN"


def normalize_event_type(event_type: str) -> str:
    # OUTSIDER appends _DEL to flag overlap with an INSIDER deletion.
    upper = event_type.strip().upper()
    if upper.endswith("_DEL"):
        upper = upper[:-4]
    upper = upper.strip("<>")
    if upper in {"DEL", "DELETION", "REPEAT_CONTRACTION", "TANDEM_CONTRACTION"}:
        return "deletion"
    if upper in {"INS", "INSERTION", "REPEAT_EXPANSION", "TANDEM_EXPANSION", "HARD", "SOFT"}:
        return "insertion"
    return "other"


def read_te_infos(path: Path) -> list[dict]:
    calls = []
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as error:
            raise ValueError(f"empty TE_INFOS file: {path}") from error
        normalized_header = tuple(value.lstrip("#") for value in header)
        if len(header) != len(TE_INFO_COLUMNS):
            raise ValueError(
                f"{path}: expected {len(TE_INFO_COLUMNS)} columns, got {len(header)}"
            )
        if normalized_header[:4] != ("chrom", "start", "end", "TE|ID"):
            raise ValueError(f"{path}: unexpected TE_INFOS header")

        for line_number, fields in enumerate(reader, 2):
            if not fields or not any(fields):
                continue
            if len(fields) != len(TE_INFO_COLUMNS):
                raise ValueError(
                    f"{path}:{line_number}: expected {len(TE_INFO_COLUMNS)} "
                    f"columns, got {len(fields)}"
                )
            row = dict(zip(TE_INFO_COLUMNS, fields))
            try:
                start = int(row["start"])
                end = int(row["end"])
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: non-integer coordinates") from error
            if start < 0 or end < start:
                raise ValueError(f"{path}:{line_number}: invalid interval {start}-{end}")

            family, separator, event_id = row["te_call"].rpartition("|")
            if not separator or not family or not event_id:
                raise ValueError(f"{path}:{line_number}: malformed TE|ID value")

            frequency_raw = optional_number(row["frequency"])
            frequency_clipped = optional_number(row["frequency_with_clipped"])
            selected_frequency = (
                frequency_clipped if frequency_clipped is not None else frequency_raw
            )
            new_position = optional_number(row["new_position"])
            call = {
                "row": len(calls) + 1,
                "chrom": row["chrom"],
                "start": start,
                "end": end,
                "anchor": int(new_position) if new_position is not None else start,
                "family": family,
                "event_id": event_id,
                "strand": row["strand"] if row["strand"] in {"+", "-"} else ".",
                "tsd": None if row["tsd"] in MISSING_VALUES else row["tsd"],
                "identity": display_number(optional_number(row["identity"])),
                "coverage": display_number(optional_number(row["coverage"])),
                "te_size": display_number(optional_number(row["te_size"])),
                "new_position": display_number(new_position),
                "frequency": display_number(frequency_raw),
                "frequency_with_clipped": display_number(frequency_clipped),
                "display_frequency": display_number(selected_frequency),
                "sv_size": display_number(optional_number(row["sv_size"])),
                "tremolo_id": row["tremolo_id"],
                "event_type": row["event_type"],
                "event_class": normalize_event_type(row["event_type"]),
                "source": classify_source(row["tremolo_id"]),
            }
            calls.append(call)
    return calls


def read_fasta_index(path: Path) -> list[dict]:
    chromosomes = []
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: malformed FASTA index")
            try:
                length = int(fields[1])
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: non-integer sequence length") from error
            chromosomes.append({"chrom": fields[0], "length": length})
    return chromosomes


def read_manifest(path: Path) -> dict:
    if not path.is_file() or path.stat().st_size == 0:
        return {}
    with path.open() as handle:
        value = json.load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"{path}: input manifest must contain a JSON object")
    return value


def read_mapping_stats(path: Optional[Path]) -> dict[str, str | int | float]:
    if path is None or not path.is_file() or path.stat().st_size == 0:
        return {}
    stats = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            key = fields[0].rstrip(":")
            raw_value = fields[1]
            number = optional_number(raw_value)
            stats[key] = display_number(number) if number is not None else raw_value
    return stats


def read_vcf_counts(path: Optional[Path]) -> dict[str, int]:
    if path is None or not path.is_file() or path.stat().st_size == 0:
        return {}
    counts: Counter[str] = Counter()
    pattern = re.compile(r"(?:^|;)SVTYPE=([^;]+)")
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"{path}:{line_number}: malformed VCF record")
            match = pattern.search(fields[7])
            variant_type = match.group(1) if match else fields[4].strip("<>")
            counts[variant_type] += 1
    return dict(sorted(counts.items()))


def read_tsv_rows(paths: list[Path], expected_header: tuple[str, ...], extended_header=None) -> list[dict]:
    rows = []
    for path in paths:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) not in (expected_header, extended_header):
                raise ValueError(f"{path}: unexpected resident-TE table header")
            for line_number, row in enumerate(reader, 2):
                if None in row:
                    raise ValueError(f"{path}:{line_number}: malformed resident-TE row")
                rows.append(row)
    return rows


def resident_int(path_label: str, field: str, value: str) -> int:
    try:
        return int(value)
    except ValueError as error:
        raise ValueError(f"{path_label}: non-integer {field}: {value!r}") from error


def resident_float(path_label: str, field: str, value: str) -> float:
    try:
        number = float(value)
    except ValueError as error:
        raise ValueError(f"{path_label}: non-numeric {field}: {value!r}") from error
    if number != number or number in {float("inf"), float("-inf")}:
        raise ValueError(f"{path_label}: non-finite {field}: {value!r}")
    return number


def read_resident_summary_table(
    paths: list[Path], expected_header: tuple[str, ...], category: str
) -> tuple[int, dict[str, int]]:
    rows = read_tsv_rows(paths, expected_header)
    if category == "fragment":
        counts = Counter(
            row["filter_status"]
            if row["filter_status"] == "accepted"
            else f"rejected:{row['filter_reason']}"
            for row in rows
        )
    else:
        counts = Counter(row["relation"] for row in rows)
    return len(rows), dict(sorted(counts.items()))


def build_resident_te_data(
    copy_paths: Optional[list[Path]] = None,
    match_paths: Optional[list[Path]] = None,
    fragment_paths: Optional[list[Path]] = None,
    relation_paths: Optional[list[Path]] = None,
    thresholds: Optional[dict[str, float | int]] = None,
) -> dict:
    copy_paths = copy_paths or []
    match_paths = match_paths or []
    fragment_paths = fragment_paths or []
    relation_paths = relation_paths or []
    configured_thresholds = dict(thresholds or {})
    if not copy_paths:
        return {
            "available": False,
            "thresholds": configured_thresholds,
            "summary": {},
            "copies": [],
        }

    raw_copies = read_tsv_rows(copy_paths, RESIDENT_COPY_COLUMNS)
    ambiguous_keys = {
        (row["target"], row["copy_id"])
        for row in raw_copies
        if resident_int(row["copy_id"], "candidate_count", row["candidate_count"]) > 1
    }
    alternatives: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in read_tsv_rows(match_paths, RESIDENT_MATCH_COLUMNS):
        key = (row["target"], row["copy_id"])
        if key not in ambiguous_keys:
            continue
        alternatives[key].append(
            {
                "te": row["te_name"],
                "assignment": row["assignment"],
                "coverage": resident_float(row["match_id"], "consensus_coverage", row["consensus_coverage"]),
                "identity": resident_float(row["match_id"], "identity", row["identity"]),
                "aligned_bp": resident_int(row["match_id"], "consensus_covered_bp", row["consensus_covered_bp"]),
                "fragments": resident_int(row["match_id"], "fragment_count", row["fragment_count"]),
                "tier": row["tier"],
            }
        )

    copies = []
    for row in raw_copies:
        label = row["copy_id"]
        start = resident_int(label, "start", row["start"])
        end = resident_int(label, "end", row["end"])
        if start < 0 or end <= start:
            raise ValueError(f"{label}: invalid resident-TE interval {start}-{end}")
        candidate_count = resident_int(label, "candidate_count", row["candidate_count"])
        candidate_names = row["te_candidates"].split(";") if row["te_candidates"] else []
        if (
            candidate_count < 1
            or not candidate_names
            or len(candidate_names) > candidate_count
            or len(candidate_names) != len(set(candidate_names))
        ):
            raise ValueError(
                f"{label}: candidate_count={candidate_count} but "
                f"{len(candidate_names)} candidate labels are present"
            )
        if row["primary_te"] not in candidate_names:
            raise ValueError(f"{label}: primary TE is absent from candidate labels")
        key = (row["target"], row["copy_id"])
        candidate_rows = sorted(
            alternatives.get(key, []),
            key=lambda item: (item["assignment"] != "primary", -item["coverage"], item["te"]),
        )
        if candidate_count > 1 and len(candidate_rows) != candidate_count:
            raise ValueError(
                f"{label}: expected {candidate_count} resident-TE candidates, "
                f"got {len(candidate_rows)}"
            )
        if candidate_count > 1 and (
            {candidate["te"] for candidate in candidate_rows} != set(candidate_names)
            or sum(candidate["assignment"] == "primary" for candidate in candidate_rows) != 1
            or not any(
                candidate["assignment"] == "primary"
                and candidate["te"] == row["primary_te"]
                for candidate in candidate_rows
            )
        ):
            raise ValueError(f"{label}: inconsistent primary/alternative assignments")
        copies.append(
            {
                "copy_id": row["copy_id"],
                "target": row["target"],
                "chrom": row["chrom"],
                "start": start,
                "end": end,
                "strand": row["strand"],
                "primary_te": row["primary_te"],
                "te_candidates": candidate_names,
                "coverage": resident_float(label, "consensus_coverage", row["consensus_coverage"]),
                "identity": resident_float(label, "identity", row["identity"]),
                "aligned_bp": resident_int(label, "aligned_bp", row["aligned_bp"]),
                "fragments": resident_int(label, "fragment_count", row["fragment_count"]),
                "candidate_count": candidate_count,
                "status": row["status"],
                "structure": row["structure"],
                "candidates": candidate_rows,
            }
        )

    fragment_header = (
        "fragment_id", "target", "chrom", "start", "end", "strand", "te_name",
        "consensus_start", "consensus_end", "consensus_length", "aligned_bp",
        "identity", "mismatches", "gap_opens", "evalue", "bitscore",
        "filter_status", "filter_reason", "redundant_with", "match_id",
    )
    relation_header = (
        "relation_id", "target", "source_copy_id", "target_copy_id", "relation",
        "overlap_bp", "confidence",
    )
    fragment_count, fragment_status = read_resident_summary_table(
        fragment_paths, fragment_header, "fragment"
    )
    relation_count, relation_types = read_resident_summary_table(
        relation_paths, relation_header, "relation"
    )
    relation_rows = read_tsv_rows(relation_paths, relation_header)
    copy_keys = {(row["target"], row["copy_id"]) for row in copies}
    for row in relation_rows:
        for endpoint in ("source_copy_id", "target_copy_id"):
            if (row["target"], row[endpoint]) not in copy_keys:
                raise ValueError(f"Relation {row['relation_id']}: unknown copy {row[endpoint]}")
    tiers = Counter(row["status"] for row in copies)
    targets = Counter(row["target"] for row in copies)
    return {
        "available": True,
        "thresholds": configured_thresholds,
        "summary": {
            "copies": len(copies),
            "families": len({row["primary_te"] for row in copies}),
            "ambiguous_copies": sum(row["candidate_count"] > 1 for row in copies),
            "multi_te_copies": sum(len(row["te_candidates"]) > 1 for row in copies),
            "targets": dict(sorted(targets.items())),
            "tiers": dict(sorted(tiers.items())),
            "fragments": fragment_count,
            "fragment_status": fragment_status,
            "relations": relation_count,
            "relation_types": relation_types,
        },
        "copies": copies,
        "relations": relation_rows,
    }


def read_ambiguous_call_candidates(path: Optional[Path], evidence_path: Optional[Path] = None) -> dict:
    if path is None:
        return {"available": False, "summary": {}, "candidates": []}
    raw_rows = read_tsv_rows([path], AMBIGUOUS_CALL_COLUMNS, AMBIGUOUS_CALL_COLUMNS + (
        "query_count", "sequence_count", "read_count", "vcf_query_count", "provenance_status", "relation_types"))
    candidates = []
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        label = row["candidate_group_id"]
        start = resident_int(label, "start", row["start"])
        end = resident_int(label, "end", row["end"])
        rank = resident_int(label, "candidate_rank", row["candidate_rank"])
        count = resident_int(label, "candidate_count", row["candidate_count"])
        evidence_count = resident_int(label, "evidence_count", row["evidence_count"])
        evidence_fraction = resident_float(
            label, "evidence_fraction", row["evidence_fraction"]
        )
        if start < 0 or end < start or rank < 1 or count < 2 or evidence_count < 1:
            raise ValueError(f"{label}: invalid ambiguous-call candidate values")
        if row["assignment"] not in {"reported_primary", "alternative"}:
            raise ValueError(f"{label}: invalid candidate assignment")
        value = {
            "candidate_group_id": label,
            "source": row["source"],
            "chrom": row["chrom"],
            "start": start,
            "end": end,
            "event_id": row["event_id"],
            "tremolo_id": row["tremolo_id"],
            "event_type": row["event_type"],
            "reported_te": row["reported_te"],
            "candidate_te": row["candidate_te"],
            "assignment": row["assignment"],
            "candidate_rank": rank,
            "candidate_count": count,
            "evidence_count": evidence_count,
            "evidence_fraction": evidence_fraction,
            "evidence_channels": row["evidence_channels"].split(";") if row["evidence_channels"] else [],
            "ambiguity_type": row["ambiguity_type"],
        }
        for field in ("query_count", "sequence_count", "read_count", "vcf_query_count"):
            value[field] = resident_int(label, field, row[field]) if field in row else None
        value["provenance_status"] = row.get("provenance_status", "unavailable")
        value["relation_types"] = row.get("relation_types", ".")
        candidates.append(value)
        grouped[label].append(value)

    for label, rows in grouped.items():
        expected = rows[0]["candidate_count"]
        invariant_fields = (
            "source", "chrom", "start", "end", "event_id", "tremolo_id",
            "event_type", "reported_te", "candidate_count", "ambiguity_type",
        )
        if len(rows) != expected or any(
            row[field] != rows[0][field]
            for row in rows[1:]
            for field in invariant_fields
        ):
            raise ValueError(f"{label}: inconsistent ambiguous-call candidate group")
        if (
            len({row["candidate_te"] for row in rows}) != expected
            or sorted(row["candidate_rank"] for row in rows) != list(range(1, expected + 1))
            or sum(row["assignment"] == "reported_primary" for row in rows) != 1
            or not any(
                row["assignment"] == "reported_primary"
                and row["candidate_te"] == row["reported_te"]
                for row in rows
            )
        ):
            raise ValueError(f"{label}: invalid ambiguous-call assignments")

    sources = Counter(rows[0]["source"] for rows in grouped.values())
    return {
        "available": True,
        "sha256": file_sha256(path),
        "summary": {
            "ambiguous_calls": len(grouped),
            "candidate_rows": len(candidates),
            "sources": dict(sorted(sources.items())),
            "maximum_candidates": max((len(rows) for rows in grouped.values()), default=0),
        },
        "candidates": candidates,
        "evidence": read_tsv_rows([evidence_path], EVIDENCE_COLUMNS[:-2], EVIDENCE_COLUMNS) if evidence_path else [],
    }


def mean(values: Iterable[Optional[float | int]]) -> Optional[float]:
    present = [float(value) for value in values if value is not None]
    return round(sum(present) / len(present), 6) if present else None


def summarize_families(calls: list[dict]) -> list[dict]:
    grouped: dict[str, list[dict]] = defaultdict(list)
    for call in calls:
        grouped[call["family"]].append(call)
    rows = []
    for family, family_calls in grouped.items():
        source_counts = Counter(call["source"] for call in family_calls)
        rows.append(
            {
                "family": family,
                "calls": len(family_calls),
                "insider": source_counts.get("INSIDER", 0),
                "outsider": source_counts.get("OUTSIDER", 0),
                "tsd_confirmed": sum(call["tsd"] is not None for call in family_calls),
                "mean_frequency": mean(call["display_frequency"] for call in family_calls),
            }
        )
    return sorted(rows, key=lambda row: (-row["calls"], row["family"]))


def proximity_groups(calls: list[dict], window: int) -> list[dict]:
    """Create display-only complete-span groups, never biological locus calls."""
    grouped: dict[str, list[dict]] = defaultdict(list)
    for call in calls:
        grouped[call["chrom"]].append(call)

    raw_groups = []
    for chrom in sorted(grouped):
        ordered = sorted(grouped[chrom], key=lambda call: (call["anchor"], call["row"]))
        current: list[dict] = []
        first_anchor: Optional[int] = None
        for call in ordered:
            anchor = call["anchor"]
            if current and first_anchor is not None and anchor - first_anchor > window:
                if len(current) > 1:
                    raw_groups.append((chrom, current))
                current = []
                first_anchor = None
            if not current:
                first_anchor = anchor
            current.append(call)
        if len(current) > 1:
            raw_groups.append((chrom, current))

    rows = []
    for index, (chrom, group_calls) in enumerate(raw_groups, 1):
        anchors = [call["anchor"] for call in group_calls]
        families = sorted({call["family"] for call in group_calls})
        sources = sorted({call["source"] for call in group_calls})
        rows.append(
            {
                "candidate_group": f"P{index:04d}",
                "chrom": chrom,
                "start": min(anchors),
                "end": max(anchors),
                "span": max(anchors) - min(anchors),
                "calls": len(group_calls),
                "families": families,
                "sources": sources,
                "event_ids": [call["event_id"] for call in group_calls],
            }
        )
    return rows


def read_benchmarks(paths: Optional[list[Path]]) -> dict:
    """Read measured job wall times, never interpreting their sum as elapsed run time."""
    steps = []
    for path in paths or []:
        with path.open() as source:
            rows = list(csv.DictReader(source, delimiter="\t"))
        if not rows or "s" not in rows[0]:
            raise ValueError(f"{path}: missing Snakemake benchmark seconds")
        for number, row in enumerate(rows, 1):
            seconds = float(row["s"])
            if not math.isfinite(seconds) or seconds < 0:
                raise ValueError(f"{path}: invalid benchmark duration")
            name = path.stem
            if name.startswith("outsider_") or name in ("minimap2_index", "minimap2_mapping", "samtools", "sniffles"):
                branch = "OUTSIDER"
            elif name.startswith("insider_"):
                branch = "INSIDER"
            elif name.startswith("te_genome_"):
                branch = "TE_GENOME"
            elif "unmapped" in name:
                branch = "UNMAPPED_TE"
            else:
                branch = "Shared"
            steps.append({"step": name, "branch": branch, "measurement": number,
                          "seconds": seconds, "benchmark": path.name})
    steps.sort(key=lambda item: (-item["seconds"], item["step"], item["measurement"]))
    return {"available": bool(steps), "steps": steps,
            "sum_job_seconds": math.fsum(step["seconds"] for step in steps)}


def read_integration_audit(path: Optional[Path]) -> dict:
    if path is None:
        return {"available": False}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"event_id", "status", "reason"}.issubset(reader.fieldnames or []):
            raise ValueError(f"invalid integration audit header: {path}")
        rows = list(reader)
    statuses = Counter(row["status"] for row in rows)
    if set(statuses) - {"integrated", "rejected", "excluded"}:
        raise ValueError(f"unknown status in integration audit: {path}")
    return {
        "available": True,
        "expected_insertions": statuses["integrated"] + statuses["rejected"],
        "integrated": statuses["integrated"],
        "rejected": statuses["rejected"],
        "excluded": statuses["excluded"],
        "complete": statuses["rejected"] == 0,
        "rejections": [{"event_id": row["event_id"], "reason": row["reason"]}
                       for row in rows if row["status"] == "rejected"],
    }


def build_report_data(
    te_infos: Path,
    genome_index: Path,
    manifest_path: Path,
    mapping_stats_path: Optional[Path],
    sv_vcf_path: Optional[Path],
    enabled_sources: list[str],
    title: str,
    author: str,
    work_directory: str,
    locus_window: int,
    resident_copy_paths: Optional[list[Path]] = None,
    resident_match_paths: Optional[list[Path]] = None,
    resident_fragment_paths: Optional[list[Path]] = None,
    resident_relation_paths: Optional[list[Path]] = None,
    resident_thresholds: Optional[dict[str, float | int]] = None,
    call_candidates_path: Optional[Path] = None,
    benchmark_paths: Optional[list[Path]] = None,
    integration_audit_path: Optional[Path] = None,
    candidate_evidence_path: Optional[Path] = None,
    sequence_provenance_paths: Optional[list[Path]] = None,
    outsider_frequency_path: Optional[Path] = None,
    outsider_frequency_precise_path: Optional[Path] = None,
    insider_frequency_path: Optional[Path] = None,
    te_headers_path: Optional[Path] = None,
) -> dict:
    calls = read_te_infos(te_infos)
    attach_frequency_depth(calls, outsider_frequency_path, outsider_frequency_precise_path,
                           insider_frequency_path, te_headers_path)
    # Read the small TSV sidecars, never BAMs. Counts describe extracted queries,
    # not unique reads, independent alignments or support for a particular TE hit.
    outsider_events = {call["event_id"] for call in calls if call["source"] == "OUTSIDER"}
    alignment_counts = defaultdict(Counter)
    for path in sequence_provenance_paths or []:
        for origin in read_provenance(path, outsider_events).values():
            alignment_counts[origin["event_id"]][origin["genomic_alignment_status"]] += 1
    for call in calls:
        call["genomic_alignment_counts"] = dict(sorted(alignment_counts[call["event_id"]].items()))
    chromosomes = read_fasta_index(genome_index)
    chromosome_lengths = {row["chrom"]: row["length"] for row in chromosomes}
    calls_per_chromosome = Counter(call["chrom"] for call in calls)
    chromosome_summary = [
        {
            "chrom": row["chrom"],
            "length": row["length"],
            "calls": calls_per_chromosome.get(row["chrom"], 0),
        }
        for row in chromosomes
    ]
    for chrom in sorted(set(calls_per_chromosome) - set(chromosome_lengths)):
        chromosome_summary.append(
            {"chrom": chrom, "length": None, "calls": calls_per_chromosome[chrom]}
        )

    sources = Counter(call["source"] for call in calls)
    event_types = Counter(call["event_type"] for call in calls)
    event_classes = Counter(call["event_class"] for call in calls)
    strands = Counter(call["strand"] for call in calls)
    tsd_confirmed = sum(call["tsd"] is not None for call in calls)
    frequencies = [call["display_frequency"] for call in calls]
    frequencies_present = [value for value in frequencies if value is not None]

    return {
        "schema_version": REPORT_SCHEMA_VERSION,
        "report": {
            "title": title,
            "author": author,
            "work_directory": work_directory,
            "enabled_sources": enabled_sources,
            "locus_window_bp": locus_window,
            "te_infos_sha256": file_sha256(te_infos),
        },
        "summary": {
            "calls": len(calls),
            "families": len({call["family"] for call in calls}),
            "chromosomes_with_calls": len(calls_per_chromosome),
            "tsd_confirmed": tsd_confirmed,
            "tsd_missing": len(calls) - tsd_confirmed,
            "frequency_available": len(frequencies_present),
            "mean_frequency": mean(frequencies_present),
            "sources": dict(sorted(sources.items())),
            "event_types": dict(sorted(event_types.items())),
            "event_classes": dict(sorted(event_classes.items())),
            "strands": dict(sorted(strands.items())),
        },
        "family_summary": summarize_families(calls),
        "chromosome_summary": chromosome_summary,
        "proximity_groups": proximity_groups(calls, locus_window),
        "mapping_stats": read_mapping_stats(mapping_stats_path),
        "sv_counts": read_vcf_counts(sv_vcf_path),
        "sv_counts_available": sv_vcf_path is not None and sv_vcf_path.is_file(),
        "input_manifest": read_manifest(manifest_path),
        "resident_te": build_resident_te_data(
            copy_paths=resident_copy_paths,
            match_paths=resident_match_paths,
            fragment_paths=resident_fragment_paths,
            relation_paths=resident_relation_paths,
            thresholds=resident_thresholds,
        ),
        "ambiguous_calls": read_ambiguous_call_candidates(call_candidates_path, candidate_evidence_path),
        "calls": calls,
        "timings": read_benchmarks(benchmark_paths),
        "integration": read_integration_audit(integration_audit_path),
    }


def atomic_write_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", dir=str(path.parent), text=True
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w") as handle:
            handle.write(content)
        os.replace(str(temporary), str(path))
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def render_source(template: str, style: str, script: str, data: dict) -> str:
    for placeholder in (
        PLACEHOLDER_STYLE,
        PLACEHOLDER_DATA,
        PLACEHOLDER_SCRIPT,
        PLACEHOLDER_TITLE,
        PLACEHOLDER_AUTHOR,
    ):
        if template.count(placeholder) != 1:
            raise ValueError(f"report template must contain exactly one {placeholder}")
    compact_json = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    compact_json = compact_json.replace("<", "\\u003c")
    return (
        template.replace(
            PLACEHOLDER_TITLE,
            json.dumps(data["report"]["title"], ensure_ascii=False),
        )
        .replace(
            PLACEHOLDER_AUTHOR,
            json.dumps(data["report"]["author"], ensure_ascii=False),
        )
        .replace(PLACEHOLDER_STYLE, f"<style>\n{style}\n</style>")
        .replace(
            PLACEHOLDER_DATA,
            '<script id="tremolo-report-data" type="application/json">'
            + compact_json
            + "</script>",
        )
        .replace(PLACEHOLDER_SCRIPT, f"<script>\n{script}\n</script>")
    )


def optional_path(value: str) -> Optional[Path]:
    if not value or value == "/dev/null":
        return None
    return Path(value)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--te-infos", type=Path, required=True)
    parser.add_argument("--genome-index", type=Path, required=True)
    parser.add_argument("--input-manifest", type=Path, required=True)
    parser.add_argument("--mapping-stats", default="")
    parser.add_argument("--sv-vcf", default="")
    parser.add_argument("--integration-audit", default="")
    parser.add_argument("--outsider-frequency", default="")
    parser.add_argument("--outsider-frequency-precise", default="")
    parser.add_argument("--insider-frequency", default="")
    parser.add_argument("--te-headers", default="")
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--style", type=Path, required=True)
    parser.add_argument("--script", type=Path, required=True)
    parser.add_argument("--output-qmd", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--help-page", type=Path, help="Standalone report help HTML source")
    parser.add_argument("--output-help", type=Path, help="Destination; defaults to report-help.html beside QMD")
    parser.add_argument("--enabled-source", action="append", default=[])
    parser.add_argument("--title", default="TrEMOLO analysis report")
    parser.add_argument("--author", default="")
    parser.add_argument("--work-directory", default="")
    parser.add_argument("--locus-window", type=int, default=100)
    parser.add_argument("--resident-copies", type=Path, nargs="*", default=[])
    parser.add_argument("--resident-matches", type=Path, nargs="*", default=[])
    parser.add_argument("--resident-fragments", type=Path, nargs="*", default=[])
    parser.add_argument("--resident-relations", type=Path, nargs="*", default=[])
    parser.add_argument("--resident-min-pident", type=float, default=65.0)
    parser.add_argument("--resident-min-aligned-bp", type=int, default=80)
    parser.add_argument("--resident-full-length-coverage", type=float, default=80.0)
    parser.add_argument("--resident-high-confidence-pident", type=float, default=80.0)
    parser.add_argument("--resident-partial-coverage", type=float, default=20.0)
    parser.add_argument("--te-call-candidates", type=Path)
    parser.add_argument("--te-candidate-evidence", type=Path)
    parser.add_argument("--sequence-provenance", type=Path, nargs="*", default=[])
    parser.add_argument("--benchmarks", type=Path, nargs="*", default=[])
    args = parser.parse_args()
    if args.locus_window < 0:
        parser.error("--locus-window must be non-negative")
    return args


def main() -> None:
    args = parse_args()
    data = build_report_data(
        te_infos=args.te_infos,
        genome_index=args.genome_index,
        manifest_path=args.input_manifest,
        mapping_stats_path=optional_path(args.mapping_stats),
        sv_vcf_path=optional_path(args.sv_vcf),
        enabled_sources=args.enabled_source,
        title=args.title,
        author=args.author,
        work_directory=args.work_directory,
        locus_window=args.locus_window,
        resident_copy_paths=args.resident_copies,
        resident_match_paths=args.resident_matches,
        resident_fragment_paths=args.resident_fragments,
        resident_relation_paths=args.resident_relations,
        resident_thresholds={
            "min_pident": args.resident_min_pident,
            "min_aligned_bp": args.resident_min_aligned_bp,
            "full_length_coverage": args.resident_full_length_coverage,
            "high_confidence_pident": args.resident_high_confidence_pident,
            "partial_coverage": args.resident_partial_coverage,
        },
        call_candidates_path=args.te_call_candidates,
        candidate_evidence_path=args.te_candidate_evidence,
        sequence_provenance_paths=args.sequence_provenance,
        benchmark_paths=args.benchmarks,
        integration_audit_path=optional_path(args.integration_audit),
        outsider_frequency_path=optional_path(args.outsider_frequency),
        outsider_frequency_precise_path=optional_path(args.outsider_frequency_precise),
        insider_frequency_path=optional_path(args.insider_frequency),
        te_headers_path=optional_path(args.te_headers),
    )
    json_text = json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    source = render_source(
        args.template.read_text(),
        args.style.read_text(),
        args.script.read_text(),
        data,
    )
    atomic_write_text(args.output_json, json_text)
    atomic_write_text(args.output_qmd, source)
    help_page = args.help_page or Path(__file__).resolve().parents[3] / "report/quarto/report-help.html"
    atomic_write_text(args.output_help or args.output_qmd.with_name("report-help.html"), help_page.read_text())
    print(
        "Prepared Quarto report data: {} calls, {} families, {} proximity groups, "
        "{} resident copies, {} ambiguous variable calls.".format(
            data["summary"]["calls"],
            data["summary"]["families"],
            len(data["proximity_groups"]),
            data["resident_te"]["summary"].get("copies", 0),
            data["ambiguous_calls"]["summary"].get("ambiguous_calls", 0),
        )
    )


if __name__ == "__main__":
    main()
