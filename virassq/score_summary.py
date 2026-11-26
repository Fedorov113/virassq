"""Summarize how many representatives pass useful boundary-score thresholds."""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path

import duckdb
import pandas as pd

from virassq.sql import quote_sql_string

SCORE_COLUMNS = {
    "local": "local_b_score",
    "directional": "directional_b_score",
    "overlap": "overlap_b_score",
    "one_sided_end": "one_sided_end_score",
    "one_sided_start": "one_sided_start_score",
}


def load_representative_maxima(
    profiles: Path,
    *,
    max_spanning_target_count: int | None,
    threads: int,
) -> pd.DataFrame:
    """Apply an optional exploratory spanning filter, then return maxima.

    This function only prepares a descriptive threshold table. Its spanning
    filter is not used by ``select-boundary-score-peaks`` and does not control
    which peaks are registered in ``boundary_score_peaks.parquet``.
    """

    position_filter = (
        ""
        if max_spanning_target_count is None
        else f"WHERE spanning_target_count <= {max_spanning_target_count}"
    )
    con = duckdb.connect()
    con.execute(f"PRAGMA threads={threads}")
    try:
        return con.execute(
            f"""
            SELECT
              query_id AS representative_contig_id,
              max(local_b_score) AS local,
              max(directional_b_score) AS directional,
              max(overlap_b_score) AS overlap,
              max(one_sided_end_score) AS one_sided_end,
              max(one_sided_start_score) AS one_sided_start
            FROM read_parquet({quote_sql_string(profiles)})
            {position_filter}
            GROUP BY query_id
            """
        ).df()
    finally:
        con.close()


def count_representatives_at_thresholds(
    maxima: pd.DataFrame,
    minimum_scores: tuple[int, ...],
) -> pd.DataFrame:
    """Count representatives whose constrained maximum reaches each threshold."""

    rows = []
    for minimum_score in minimum_scores:
        row = {"minimum_score": minimum_score}
        for geometry in SCORE_COLUMNS:
            row[geometry] = int(maxima[geometry].ge(minimum_score).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def boundary_scoring_counts(
    summary: Path,
    *,
    threads: int,
) -> tuple[int, int]:
    """Return total representatives and those with non-self alignments."""

    con = duckdb.connect()
    con.execute(f"PRAGMA threads={threads}")
    try:
        total, with_alignments = con.execute(
            f"""
            SELECT
              count(*),
              count(*) FILTER (WHERE has_nonself_alignments)
            FROM read_parquet({quote_sql_string(summary)})
            """
        ).fetchone()
        return int(total), int(with_alignments)
    finally:
        con.close()


def summarize_boundary_scores(
    scoring_directory: Path,
    *,
    max_spanning_target_count: int | None = None,
    minimum_scores: tuple[int, ...] = (1, 2, 3, 5, 10),
    threads: int = 8,
    force: bool = False,
) -> dict[str, object]:
    """Write a descriptive score-threshold table for one scoring run.

    ``max_spanning_target_count`` asks a conditional question such as
    "how many representatives reach score >= 2 at a position with no spanning
    target?" It is useful for dataset inspection but is independent of the
    later score-only peak registration.
    """

    profiles = scoring_directory / "boundary_profiles.parquet"
    summary = scoring_directory / "boundary_summary.parquet"
    for path in (profiles, summary):
        if not path.is_file():
            raise FileNotFoundError(f"missing boundary-scoring input: {path}")
    if max_spanning_target_count is not None and max_spanning_target_count < 0:
        raise ValueError("max_spanning_target_count must be >= 0")
    if threads < 1:
        raise ValueError("threads must be >= 1")
    minimum_scores = tuple(sorted(set(minimum_scores)))
    if not minimum_scores or minimum_scores[0] < 1:
        raise ValueError("minimum_scores must contain positive integers")

    # Different spanning limits answer different questions and must not
    # overwrite one another.
    spanning_label = (
        "spanning_any"
        if max_spanning_target_count is None
        else f"spanning_le_{max_spanning_target_count}"
    )
    output_directory = scoring_directory / "score_summary" / spanning_label
    table_path = output_directory / "score_threshold_counts.tsv"
    manifest_path = output_directory / "score_summary.manifest.json"
    existing = [str(path) for path in (table_path, manifest_path) if path.exists()]
    if existing and not force:
        raise FileExistsError(
            "score summary outputs already exist:\n" + "\n".join(existing)
        )

    maxima = load_representative_maxima(
        profiles,
        max_spanning_target_count=max_spanning_target_count,
        threads=threads,
    )
    table = count_representatives_at_thresholds(maxima, minimum_scores)
    total, with_alignments = boundary_scoring_counts(summary, threads=threads)

    output_directory.mkdir(parents=True, exist_ok=True)
    table.to_csv(table_path, sep="\t", index=False)
    result: dict[str, object] = {
        "schema": "segonaut.boundary_score_summary.v1",
        "created_at": datetime.now(UTC).isoformat(),
        "scoring_directory": str(scoring_directory),
        "max_spanning_target_count": max_spanning_target_count,
        "minimum_scores": list(minimum_scores),
        "total_representatives": total,
        "representatives_with_alignments": with_alignments,
        "table": str(table_path),
        "counts": table.to_dict(orient="records"),
    }
    manifest_path.write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    result["manifest"] = str(manifest_path)
    return result


def format_boundary_score_summary(result: dict[str, object]) -> str:
    """Format threshold counts as a compact terminal table."""

    spanning_limit = result["max_spanning_target_count"]
    position_filter = (
        "Position filter before maxima: none"
        if spanning_limit is None
        else f"Position filter before maxima: spanning_target_count <= {spanning_limit}"
    )
    lines = [
        (
            f"Representatives: {result['total_representatives']:,} total, "
            f"{result['representatives_with_alignments']:,} with alignments"
        ),
        position_filter,
        "",
        (
            f"{'Minimum score':<16}{'local':>9}{'directional':>14}"
            f"{'overlap':>10}{'end excess':>13}{'start excess':>15}"
        ),
    ]
    for row in result["counts"]:
        lines.append(
            f">= {row['minimum_score']:<12}"
            f"{row['local']:>9,}"
            f"{row['directional']:>14,}"
            f"{row['overlap']:>10,}"
            f"{row['one_sided_end']:>13,}"
            f"{row['one_sided_start']:>15,}"
        )
    return "\n".join(lines)
