r"""Follow selected peak targets to other MMseqs2 representatives.

Names used in this module::

    Q = representative whose score peak is being described
    T = raw target contig counted at that peak
    R = another representative aligned to the same T

The normalized all-versus-all table contains both alignment directions needed
for a two-step lookup::

                    target contig T
                    /             \
          Q alignment               R alignment
                  /                 \
    reviewed representative Q       alternative representative R

The module preserves every local alignment block. It does not choose a best
target pair and does not classify R as linear, circular or composite.
"""

from __future__ import annotations

from pathlib import Path

import duckdb

from virassq.sql import parquet_columns, quote_sql_string

PEAK_TARGET_COLUMNS = {
    "peak_id",
    "query_id",
    "query_length",
    "peak_position",
    "radius_nt",
    "score_geometry",
    "target_id",
    "contributes_local_end",
    "contributes_local_start",
    "contributes_directional_end",
    "contributes_directional_start",
    "contributes_overlap_end",
    "contributes_overlap_start",
    "contributes_internal_end",
    "contributes_internal_start",
    "enters_peak_end_count",
    "enters_peak_start_count",
}
ALIGNMENT_COLUMNS = {
    "query_id",
    "target_id",
    "identity_pct",
    "aligned_length",
    "query_length",
    "query_from",
    "query_to",
    "target_from",
    "target_to",
    "relative_orientation",
    "bitscore",
}
CLUSTER_MEMBER_COLUMNS = {"representative_contig_id", "is_representative"}


def create_peak_target_alignment_views(
    connection: duckdb.DuckDBPyConnection,
    peak_targets_path: Path,
    alignments_path: Path,
    cluster_members_path: Path,
) -> None:
    """Create named views for the mechanical Q-to-T-to-R traversal.

    ``peak_targets.parquet`` stores target membership after aggregating several
    MMseqs2 rows. To preserve orientation, the exact Q-to-T rows are recovered
    here and tested with the same coordinate predicates used by peak scoring.
    """

    peak_targets = quote_sql_string(peak_targets_path)
    alignments = quote_sql_string(alignments_path)
    cluster_members = quote_sql_string(cluster_members_path)

    connection.execute(
        f"""
        CREATE TEMP VIEW selected_peak_targets AS
        SELECT *
        FROM read_parquet({peak_targets}) pt
        WHERE enters_peak_end_count OR enters_peak_start_count
        """
    )

    # Recover the exact Q-to-T alignment rows behind the aggregated target flags.
    # Each row is marked independently; different local blocks remain visible.
    connection.execute(
        f"""
        CREATE TEMP VIEW source_peak_target_alignments AS
        WITH measured AS (
          SELECT
            pt.peak_id,
            pt.query_id AS source_query_id,
            pt.query_length AS source_query_length,
            pt.peak_position,
            pt.radius_nt,
            pt.score_geometry,
            pt.target_id,
            a.query_from AS source_query_from,
            a.query_to AS source_query_to,
            a.target_from AS source_target_from,
            a.target_to AS source_target_to,
            a.relative_orientation AS source_to_target_orientation,
            a.identity_pct AS source_identity_pct,
            a.aligned_length AS source_aligned_length,
            a.bitscore AS source_bitscore,
            CASE pt.score_geometry
              WHEN 'local' THEN a.query_to BETWEEN pt.peak_position - pt.radius_nt
                                               AND pt.peak_position + pt.radius_nt
              WHEN 'directional' THEN a.query_to
                BETWEEN pt.peak_position - pt.radius_nt AND pt.peak_position
              WHEN 'overlap' THEN a.query_to
                BETWEEN pt.peak_position AND pt.peak_position + pt.radius_nt
              WHEN 'one_sided_end' THEN
                a.query_to BETWEEN pt.peak_position - pt.radius_nt
                               AND pt.peak_position + pt.radius_nt
                AND a.query_to < pt.query_length - pt.radius_nt
              WHEN 'one_sided_start' THEN
                a.query_to BETWEEN pt.peak_position - pt.radius_nt
                               AND pt.peak_position + pt.radius_nt
                AND a.query_to < pt.query_length - pt.radius_nt
            END AS source_alignment_enters_end,
            CASE pt.score_geometry
              WHEN 'local' THEN a.query_from BETWEEN pt.peak_position - pt.radius_nt
                                                 AND pt.peak_position + pt.radius_nt
              WHEN 'directional' THEN a.query_from
                BETWEEN pt.peak_position AND pt.peak_position + pt.radius_nt
              WHEN 'overlap' THEN a.query_from
                BETWEEN pt.peak_position - pt.radius_nt AND pt.peak_position
              WHEN 'one_sided_end' THEN
                a.query_from BETWEEN pt.peak_position - pt.radius_nt
                                 AND pt.peak_position + pt.radius_nt
                AND a.query_from > 1 + pt.radius_nt
              WHEN 'one_sided_start' THEN
                a.query_from BETWEEN pt.peak_position - pt.radius_nt
                                 AND pt.peak_position + pt.radius_nt
                AND a.query_from > 1 + pt.radius_nt
            END AS source_alignment_enters_start
          FROM selected_peak_targets pt
          JOIN read_parquet({alignments}) a
            ON a.query_id = pt.query_id AND a.target_id = pt.target_id
        )
        SELECT DISTINCT *
        FROM measured
        WHERE source_alignment_enters_end OR source_alignment_enters_start
        """
    )

    connection.execute(
        f"""
        CREATE TEMP VIEW representative_ids AS
        SELECT DISTINCT representative_contig_id
        FROM read_parquet({cluster_members})
        WHERE is_representative
        """
    )


def write_peak_alternative_representative_links(
    connection: duckdb.DuckDBPyConnection,
    alignments_path: Path,
    output_path: Path,
) -> None:
    """Write every exact Q-to-T-to-R combination of local alignment rows.

    Orientation is projected through the common target T::

        T relative to Q   T relative to R   Q relative to R
              +1                +1                +1
              +1                -1                -1
              -1                +1                -1
              -1                -1                +1

    These are assembled-sequence orientations, not biological RNA strands.
    """

    alignments = quote_sql_string(alignments_path)
    output = quote_sql_string(output_path)
    connection.execute(
        f"""
        COPY (
          SELECT DISTINCT
            s.*,
            a.query_id AS alternative_query_id,
            a.query_length AS alternative_query_length,
            a.query_from AS alternative_query_from,
            a.query_to AS alternative_query_to,
            a.target_from AS alternative_target_from,
            a.target_to AS alternative_target_to,
            a.relative_orientation AS alternative_to_target_orientation,
            a.identity_pct AS alternative_identity_pct,
            a.aligned_length AS alternative_aligned_length,
            a.bitscore AS alternative_bitscore,
            (
              s.source_to_target_orientation * a.relative_orientation
            )::SMALLINT AS projected_source_to_alternative_orientation
          FROM source_peak_target_alignments s
          JOIN read_parquet({alignments}) a USING (target_id)
          JOIN representative_ids r
            ON a.query_id = r.representative_contig_id
          WHERE a.query_id != s.source_query_id
          ORDER BY
            s.source_query_id,
            s.peak_id,
            a.query_id,
            s.target_id,
            a.query_from,
            s.source_query_from
        ) TO {output} (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )


def count_peak_targets_without_source_alignment(
    connection: duckdb.DuckDBPyConnection,
) -> int:
    """Count selected peak targets not recovered from an exact Q-to-T row."""

    return int(
        connection.execute(
            """
            SELECT count(*)
            FROM selected_peak_targets pt
            ANTI JOIN (
              SELECT DISTINCT peak_id, target_id
              FROM source_peak_target_alignments
            ) a USING (peak_id, target_id)
            """
        ).fetchone()[0]
    )


def write_peak_alternative_representative_summary(
    connection: duckdb.DuckDBPyConnection,
    links_path: Path,
    output_path: Path,
) -> None:
    """Write one descriptive row per peak and alternative representative.

    Counts use physical target contigs. Coordinate minima and maxima describe
    the span occupied by their local alignments on R; they are not union
    coverage and do not imply that the interval between them is homologous.
    """

    links = quote_sql_string(links_path)
    output = quote_sql_string(output_path)
    connection.execute(
        f"""
        COPY (
          WITH per_target AS (
            SELECT
              peak_id,
              any_value(source_query_id) AS source_query_id,
              any_value(source_query_length)::BIGINT AS source_query_length,
              any_value(peak_position)::BIGINT AS peak_position,
              any_value(radius_nt)::BIGINT AS radius_nt,
              any_value(score_geometry) AS score_geometry,
              alternative_query_id,
              any_value(alternative_query_length)::BIGINT
                AS alternative_query_length,
              target_id,
              bool_or(source_alignment_enters_end) AS target_enters_end,
              bool_or(source_alignment_enters_start) AS target_enters_start,
              bool_or(projected_source_to_alternative_orientation = 1)
                AS has_forward_projection,
              bool_or(projected_source_to_alternative_orientation = -1)
                AS has_reverse_projection,
              min(alternative_query_from)::BIGINT AS alternative_min_query_from,
              max(alternative_query_to)::BIGINT AS alternative_max_query_to,
              count(*)::BIGINT AS alignment_pair_count
            FROM read_parquet({links})
            GROUP BY peak_id, alternative_query_id, target_id
          )
          SELECT
            peak_id,
            any_value(source_query_id) AS source_query_id,
            any_value(source_query_length)::BIGINT AS source_query_length,
            any_value(peak_position)::BIGINT AS peak_position,
            any_value(radius_nt)::BIGINT AS radius_nt,
            any_value(score_geometry) AS score_geometry,
            alternative_query_id,
            any_value(alternative_query_length)::BIGINT
              AS alternative_query_length,
            count(*)::BIGINT AS peak_target_count_on_alternative,
            count_if(target_enters_end)::BIGINT AS end_target_count,
            count_if(target_enters_start)::BIGINT AS start_target_count,
            count_if(target_enters_end AND target_enters_start)::BIGINT
              AS both_endpoint_target_count,
            count_if(has_forward_projection)::BIGINT
              AS forward_projected_target_count,
            count_if(has_reverse_projection)::BIGINT
              AS reverse_projected_target_count,
            min(alternative_min_query_from)::BIGINT AS alternative_min_query_from,
            max(alternative_max_query_to)::BIGINT AS alternative_max_query_to,
            (
              max(alternative_max_query_to) - min(alternative_min_query_from) + 1
            )::BIGINT AS alternative_alignment_span_nt,
            sum(alignment_pair_count)::BIGINT AS alignment_pair_count
          FROM per_target
          GROUP BY peak_id, alternative_query_id
          ORDER BY source_query_id, peak_position, alternative_query_id
        ) TO {output} (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )


def find_peak_alternative_representatives(
    peak_targets_path: Path,
    alignments_path: Path,
    cluster_members_path: Path,
    output_directory: Path,
    *,
    threads: int = 8,
    force: bool = False,
) -> dict[str, object]:
    """Write exact Q-to-T-to-R links and their per-peak summary."""

    for description, path in (
        ("peak target table", peak_targets_path),
        ("normalized alignment table", alignments_path),
        ("cluster member table", cluster_members_path),
    ):
        if not path.is_file():
            raise FileNotFoundError(f"{description} does not exist: {path}")
    if threads < 1:
        raise ValueError("threads must be >= 1")

    links_path = output_directory / "peak_alternative_representative_links.parquet"
    summary_path = output_directory / "peak_alternative_representatives.parquet"
    existing = [path for path in (links_path, summary_path) if path.exists()]
    if existing and not force:
        raise FileExistsError("outputs already exist: " + ", ".join(map(str, existing)))

    output_directory.mkdir(parents=True, exist_ok=True)
    partial_links = links_path.with_suffix(".partial.parquet")
    partial_summary = summary_path.with_suffix(".partial.parquet")
    partial_links.unlink(missing_ok=True)
    partial_summary.unlink(missing_ok=True)

    try:
        with duckdb.connect() as connection:
            connection.execute(f"PRAGMA threads={threads}")
            for description, path, required in (
                ("peak target table", peak_targets_path, PEAK_TARGET_COLUMNS),
                ("normalized alignment table", alignments_path, ALIGNMENT_COLUMNS),
                ("cluster member table", cluster_members_path, CLUSTER_MEMBER_COLUMNS),
            ):
                missing = sorted(required - parquet_columns(connection, path))
                if missing:
                    raise ValueError(f"{description} is missing columns: {missing}")

            create_peak_target_alignment_views(
                connection,
                peak_targets_path,
                alignments_path,
                cluster_members_path,
            )
            missing_source_alignment_count = count_peak_targets_without_source_alignment(
                connection
            )
            if missing_source_alignment_count:
                raise ValueError(
                    f"{missing_source_alignment_count} selected peak targets have no "
                    "matching source alignment row"
                )
            write_peak_alternative_representative_links(
                connection,
                alignments_path,
                partial_links,
            )
            write_peak_alternative_representative_summary(
                connection,
                partial_links,
                partial_summary,
            )
            link_count = int(
                connection.execute(
                    f"SELECT count(*) FROM read_parquet({quote_sql_string(partial_links)})"
                ).fetchone()[0]
            )
            peak_count, pair_count = connection.execute(
                f"""
                SELECT
                  count(DISTINCT peak_id)::BIGINT,
                  count(*)::BIGINT
                FROM read_parquet({quote_sql_string(partial_summary)})
                """
            ).fetchone()

        partial_links.replace(links_path)
        partial_summary.replace(summary_path)
    except Exception:
        partial_links.unlink(missing_ok=True)
        partial_summary.unlink(missing_ok=True)
        raise

    return {
        "links_output": str(links_path),
        "summary_output": str(summary_path),
        "alignment_pair_link_count": link_count,
        "peak_targets_without_source_alignment": missing_source_alignment_count,
        "peak_count_with_alternative_representative": int(peak_count),
        "peak_alternative_representative_pair_count": int(pair_count),
    }
