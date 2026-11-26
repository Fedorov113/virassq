r"""Measure how peak target contigs are arranged on an alternative representative.

Input rows describe exact Q-to-T-to-R local alignment combinations. Coordinates
on R are first oriented to match Q, then overlapping intervals are merged::

    local intervals on oriented R
        [======] [===]       [========]
           [=======]
             |                 |
             v                 v
    merged blocks
        [===========]       [========]

The result stores union coverage, block counts and endpoint order. It does not
classify the layout as linear, circular or composite and applies no distance
threshold.
"""

from __future__ import annotations

from pathlib import Path

import duckdb

from virassq.sql import parquet_columns, quote_sql_string

LINK_COLUMNS = {
    "peak_id",
    "source_query_id",
    "source_query_length",
    "peak_position",
    "radius_nt",
    "score_geometry",
    "target_id",
    "source_alignment_enters_end",
    "source_alignment_enters_start",
    "alternative_query_id",
    "alternative_query_length",
    "alternative_query_from",
    "alternative_query_to",
    "projected_source_to_alternative_orientation",
}


def create_oriented_alternative_interval_views(
    connection: duckdb.DuckDBPyConnection,
    links_path: Path,
) -> None:
    """Create unique R intervals oriented in the same direction as Q.

    For a reverse projection, coordinate ``x`` on an R of length ``L`` becomes
    ``L - x + 1``. Interval endpoints must therefore swap::

        physical R:  from -------- to
        oriented R:  L-to+1 ------ L-from+1
    """

    links = quote_sql_string(links_path)
    connection.execute(
        f"""
        CREATE TEMP VIEW unique_alternative_intervals AS
        SELECT DISTINCT
          peak_id,
          source_query_id,
          source_query_length,
          peak_position,
          radius_nt,
          score_geometry,
          alternative_query_id,
          alternative_query_length,
          target_id,
          source_alignment_enters_end AS target_enters_end,
          source_alignment_enters_start AS target_enters_start,
          projected_source_to_alternative_orientation AS projected_orientation,
          CASE projected_source_to_alternative_orientation
            WHEN 1 THEN alternative_query_from
            ELSE alternative_query_length - alternative_query_to + 1
          END::BIGINT AS oriented_from,
          CASE projected_source_to_alternative_orientation
            WHEN 1 THEN alternative_query_to
            ELSE alternative_query_length - alternative_query_from + 1
          END::BIGINT AS oriented_to
        FROM read_parquet({links})
        """
    )

    # One interval participates in the complete union and in whichever
    # endpoint counts its source Q-to-T alignment entered.
    connection.execute(
        """
        CREATE TEMP VIEW endpoint_intervals AS
        SELECT DISTINCT
          peak_id, alternative_query_id, 'all' AS interval_group,
          oriented_from, oriented_to
        FROM unique_alternative_intervals
        UNION ALL
        SELECT DISTINCT
          peak_id, alternative_query_id, 'end' AS interval_group,
          oriented_from, oriented_to
        FROM unique_alternative_intervals
        WHERE target_enters_end
        UNION ALL
        SELECT DISTINCT
          peak_id, alternative_query_id, 'start' AS interval_group,
          oriented_from, oriented_to
        FROM unique_alternative_intervals
        WHERE target_enters_start
        """
    )


def create_merged_interval_block_views(
    connection: duckdb.DuckDBPyConnection,
) -> None:
    """Merge overlapping or directly adjacent intervals within each group.

    A new block starts only when its left coordinate lies beyond every earlier
    interval in the same ``peak_id × R × interval_group`` partition::

        previous maximum end + 1 < current start  -> new block
    """

    connection.execute(
        """
        CREATE TEMP VIEW intervals_with_previous_maximum AS
        SELECT
          *,
          max(oriented_to) OVER (
            PARTITION BY peak_id, alternative_query_id, interval_group
            ORDER BY oriented_from, oriented_to
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
          ) AS previous_maximum_to
        FROM endpoint_intervals
        """
    )
    connection.execute(
        """
        CREATE TEMP VIEW numbered_interval_blocks AS
        SELECT
          *,
          sum(
            CASE
              WHEN previous_maximum_to IS NULL
                OR oriented_from > previous_maximum_to + 1
              THEN 1 ELSE 0
            END
          ) OVER (
            PARTITION BY peak_id, alternative_query_id, interval_group
            ORDER BY oriented_from, oriented_to
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
          ) AS interval_block_index
        FROM intervals_with_previous_maximum
        """
    )
    connection.execute(
        """
        CREATE TEMP VIEW merged_interval_blocks AS
        SELECT
          peak_id,
          alternative_query_id,
          interval_group,
          interval_block_index,
          min(oriented_from)::BIGINT AS block_from,
          max(oriented_to)::BIGINT AS block_to,
          (block_to - block_from + 1)::BIGINT AS block_length_nt
        FROM numbered_interval_blocks
        GROUP BY ALL
        """
    )


def write_peak_alternative_layouts(
    connection: duckdb.DuckDBPyConnection,
    output_path: Path,
) -> None:
    """Write one measured layout per peak and alternative representative."""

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
              bool_or(target_enters_end) AS target_enters_end,
              bool_or(target_enters_start) AS target_enters_start,
              bool_or(projected_orientation = 1) AS has_forward_projection,
              bool_or(projected_orientation = -1) AS has_reverse_projection
            FROM unique_alternative_intervals
            GROUP BY peak_id, alternative_query_id, target_id
          ),
          target_summary AS (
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
                AS reverse_projected_target_count
            FROM per_target
            GROUP BY peak_id, alternative_query_id
          ),
          block_summary AS (
            SELECT
              peak_id,
              alternative_query_id,
              count(*) FILTER (WHERE interval_group = 'all')::BIGINT
                AS alternative_interval_block_count,
              sum(block_length_nt) FILTER (WHERE interval_group = 'all')::BIGINT
                AS alternative_union_coverage_nt,
              min(block_from) FILTER (WHERE interval_group = 'all')::BIGINT
                AS alternative_min_oriented_from,
              max(block_to) FILTER (WHERE interval_group = 'all')::BIGINT
                AS alternative_max_oriented_to,
              count(*) FILTER (WHERE interval_group = 'end')::BIGINT
                AS end_interval_block_count,
              sum(block_length_nt) FILTER (WHERE interval_group = 'end')::BIGINT
                AS end_union_coverage_nt,
              min(block_from) FILTER (WHERE interval_group = 'end')::BIGINT
                AS end_min_oriented_from,
              max(block_to) FILTER (WHERE interval_group = 'end')::BIGINT
                AS end_max_oriented_to,
              count(*) FILTER (WHERE interval_group = 'start')::BIGINT
                AS start_interval_block_count,
              sum(block_length_nt) FILTER (WHERE interval_group = 'start')::BIGINT
                AS start_union_coverage_nt,
              min(block_from) FILTER (WHERE interval_group = 'start')::BIGINT
                AS start_min_oriented_from,
              max(block_to) FILTER (WHERE interval_group = 'start')::BIGINT
                AS start_max_oriented_to
            FROM merged_interval_blocks
            GROUP BY peak_id, alternative_query_id
          ),
          measured AS (
            SELECT
              t.*,
              b.* EXCLUDE (peak_id, alternative_query_id),
              b.alternative_union_coverage_nt::DOUBLE
                / t.alternative_query_length
                AS alternative_union_coverage_fraction,
              CASE
                WHEN t.forward_projected_target_count > 0
                  AND t.reverse_projected_target_count > 0 THEN 'mixed'
                WHEN t.forward_projected_target_count > 0 THEN 'forward_only'
                ELSE 'reverse_only'
              END AS projected_orientation_relation,
              CASE
                WHEN t.forward_projected_target_count > 0
                  AND t.reverse_projected_target_count > 0 THEN 'mixed_orientation'
                WHEN t.end_target_count = 0 THEN 'start_only'
                WHEN t.start_target_count = 0 THEN 'end_only'
                WHEN b.end_max_oriented_to < b.start_min_oriented_from
                  THEN 'end_before_start'
                WHEN b.start_max_oriented_to < b.end_min_oriented_from
                  THEN 'start_before_end'
                ELSE 'overlapping_ranges'
              END AS oriented_endpoint_order,
              CASE
                WHEN t.forward_projected_target_count > 0
                  AND t.reverse_projected_target_count > 0 THEN NULL
                WHEN t.end_target_count = 0 OR t.start_target_count = 0 THEN NULL
                ELSE b.start_min_oriented_from - b.end_max_oriented_to - 1
              END::BIGINT AS linear_end_to_start_gap_nt,
              CASE
                WHEN t.forward_projected_target_count > 0
                  AND t.reverse_projected_target_count > 0 THEN NULL
                WHEN t.end_target_count = 0 OR t.start_target_count = 0 THEN NULL
                ELSE t.alternative_query_length - b.end_max_oriented_to
                     + b.start_min_oriented_from - 1
              END::BIGINT AS sequence_end_end_to_start_gap_nt
            FROM target_summary t
            JOIN block_summary b USING (peak_id, alternative_query_id)
          )
          SELECT *
          FROM measured
          ORDER BY source_query_id, peak_position, alternative_query_id
        ) TO {output} (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )


def measure_peak_alternative_layouts(
    links_path: Path,
    output_path: Path,
    *,
    threads: int = 8,
    force: bool = False,
) -> dict[str, object]:
    """Measure local-block layouts without assigning a structural class."""

    if not links_path.is_file():
        raise FileNotFoundError(
            f"peak alternative link table does not exist: {links_path}"
        )
    if output_path.exists() and not force:
        raise FileExistsError(f"output already exists: {output_path}")
    if threads < 1:
        raise ValueError("threads must be >= 1")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    partial_path = output_path.with_suffix(".partial.parquet")
    partial_path.unlink(missing_ok=True)
    try:
        with duckdb.connect() as connection:
            connection.execute(f"PRAGMA threads={threads}")
            missing = sorted(LINK_COLUMNS - parquet_columns(connection, links_path))
            if missing:
                raise ValueError(
                    f"peak alternative link table is missing columns: {missing}"
                )
            create_oriented_alternative_interval_views(connection, links_path)
            create_merged_interval_block_views(connection)
            write_peak_alternative_layouts(connection, partial_path)
            (
                layout_count,
                peak_count,
                forward_count,
                reverse_count,
                mixed_count,
            ) = connection.execute(
                f"""
                SELECT
                  count(*)::BIGINT,
                  count(DISTINCT peak_id)::BIGINT,
                  coalesce(count_if(
                    projected_orientation_relation = 'forward_only'
                  ), 0)::BIGINT,
                  coalesce(count_if(
                    projected_orientation_relation = 'reverse_only'
                  ), 0)::BIGINT,
                  coalesce(count_if(
                    projected_orientation_relation = 'mixed'
                  ), 0)::BIGINT
                FROM read_parquet({quote_sql_string(partial_path)})
                """
            ).fetchone()
        partial_path.replace(output_path)
    except Exception:
        partial_path.unlink(missing_ok=True)
        raise

    return {
        "output": str(output_path),
        "peak_alternative_layout_count": int(layout_count),
        "peak_count_with_alternative_layout": int(peak_count),
        "forward_only_layout_count": int(forward_count),
        "reverse_only_layout_count": int(reverse_count),
        "mixed_orientation_layout_count": int(mixed_count),
    }
