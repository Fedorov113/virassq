r"""Compare DIAMOND subject coordinates between end and start target contigs.

For one selected peak, only different physical target contigs assigned to one
side are compared::

    representative Q:  end targets ||||| b ||||| start targets
                              \                 /
                               \               /
                                viral subject P
                              aa 1700-2200   aa 1-900

A target entering both endpoint counts is retained as
``both_endpoint_target_count`` but excluded from the comparison. Otherwise one
short target could be compared with itself and manufacture an overlapping
subject-coordinate result.

The output describes whether subject coordinates increase, decrease or
overlap from the end group to the start group. It does not normalize the
strand of Q and therefore does not call a decreasing order a rearrangement or
assign keep/review/quarantine.
"""

from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd

from virassq.sql import parquet_columns, quote_sql_string

INPUT_COLUMNS = [
    "peak_id",
    "query_id",
    "query_length",
    "peak_position",
    "radius_nt",
    "score_geometry",
    "target_id",
    "enters_peak_end_count",
    "enters_peak_start_count",
    "best_viral_sseqid",
    "best_viral_subject_start",
    "best_viral_subject_end",
    "best_viral_bitscore",
    "best_viral_species",
]
REQUIRED_COLUMNS = set(INPUT_COLUMNS)

GROUP_COLUMNS = ["peak_id", "viral_subject_id", "endpoint_group"]
MEASUREMENT_COLUMNS = [
    "target_count",
    "median_subject_from_aa",
    "median_subject_to_aa",
    "median_subject_midpoint_aa",
    "minimum_subject_from_aa",
    "maximum_subject_to_aa",
    "median_bitscore",
    "dominant_viral_species",
]
OUTPUT_COLUMNS = [
    "peak_id",
    "query_id",
    "query_length",
    "peak_position",
    "radius_nt",
    "score_geometry",
    "viral_subject_id",
    "exclusive_end_target_count",
    "median_subject_from_aa_end",
    "median_subject_to_aa_end",
    "median_subject_midpoint_aa_end",
    "minimum_subject_from_aa_end",
    "maximum_subject_to_aa_end",
    "median_bitscore_end",
    "dominant_viral_species_end",
    "exclusive_start_target_count",
    "median_subject_from_aa_start",
    "median_subject_to_aa_start",
    "median_subject_midpoint_aa_start",
    "minimum_subject_from_aa_start",
    "maximum_subject_to_aa_start",
    "median_bitscore_start",
    "dominant_viral_species_start",
    "both_endpoint_target_count",
    "subject_midpoint_shift_aa",
    "enough_exclusive_target_contigs",
    "subject_coordinate_order",
]


def read_viral_subject_targets(annotations_path: Path) -> pd.DataFrame:
    """Read only endpoint targets with an exact viral-subject coordinate.

    DuckDB performs this mechanical Parquet scan before pandas is used. For
    PRJNA605178 this reduces 1,362,648 input rows to 4,346 rows.
    """

    path = quote_sql_string(annotations_path)
    with duckdb.connect() as connection:
        missing = sorted(REQUIRED_COLUMNS - parquet_columns(connection, annotations_path))
        if missing:
            raise ValueError(
                f"peak target annotation table is missing columns: {missing}"
            )

        columns = ",\n          ".join(INPUT_COLUMNS)
        return connection.execute(
            f"""
            SELECT
              {columns}
            FROM read_parquet({path})
            WHERE best_viral_sseqid IS NOT NULL
              AND best_viral_subject_start IS NOT NULL
              AND best_viral_subject_end IS NOT NULL
              AND (enters_peak_end_count OR enters_peak_start_count)
            """
        ).fetch_df()


def prepare_viral_subject_targets(annotations: pd.DataFrame) -> pd.DataFrame:
    """Keep annotated endpoint targets and normalize viral-protein coordinates."""

    end = annotations["enters_peak_end_count"]
    start = annotations["enters_peak_start_count"]
    targets = annotations.copy()

    targets["endpoint_group"] = pd.Series(pd.NA, index=targets.index, dtype="string")
    targets.loc[end & ~start, "endpoint_group"] = "end_only"
    targets.loc[start & ~end, "endpoint_group"] = "start_only"
    targets.loc[end & start, "endpoint_group"] = "both_end_start"

    targets = targets.rename(columns={"best_viral_sseqid": "viral_subject_id"})
    targets["subject_from_aa"] = targets[
        ["best_viral_subject_start", "best_viral_subject_end"]
    ].min(axis=1)
    targets["subject_to_aa"] = targets[
        ["best_viral_subject_start", "best_viral_subject_end"]
    ].max(axis=1)
    targets["subject_midpoint_aa"] = (
        targets["subject_from_aa"] + targets["subject_to_aa"]
    ) / 2
    return targets


def most_common_non_null(values: pd.Series) -> object:
    """Return the most frequent annotation, or ``NA`` when none is present."""

    modes = values.dropna().mode()
    return modes.iloc[0] if not modes.empty else pd.NA


def summarize_viral_subject_targets(targets: pd.DataFrame) -> pd.DataFrame:
    """Aggregate physical target contigs by peak, exact accession and side."""

    return (
        targets.groupby(GROUP_COLUMNS, observed=True, sort=True)
        .agg(
            query_id=("query_id", "first"),
            query_length=("query_length", "first"),
            peak_position=("peak_position", "first"),
            radius_nt=("radius_nt", "first"),
            score_geometry=("score_geometry", "first"),
            target_count=("target_id", "nunique"),
            median_subject_from_aa=("subject_from_aa", "median"),
            median_subject_to_aa=("subject_to_aa", "median"),
            median_subject_midpoint_aa=("subject_midpoint_aa", "median"),
            minimum_subject_from_aa=("subject_from_aa", "min"),
            maximum_subject_to_aa=("subject_to_aa", "max"),
            median_bitscore=("best_viral_bitscore", "median"),
            dominant_viral_species=("best_viral_species", most_common_non_null),
        )
        .reset_index()
    )


def compare_end_start_subject_coordinates(
    grouped: pd.DataFrame,
    *,
    min_targets_per_side: int,
    min_midpoint_shift_aa: float,
) -> pd.DataFrame:
    """Join exact accessions from exclusive end and start target groups.

    The measured shift is literal and remains separate from the minimum target
    count check::

        shift = median midpoint(start targets) - median midpoint(end targets)
    """

    end = grouped.loc[grouped["endpoint_group"].eq("end_only")].drop(
        columns="endpoint_group"
    )
    end = end.rename(
        columns={
            "target_count": "exclusive_end_target_count",
            "median_subject_from_aa": "median_subject_from_aa_end",
            "median_subject_to_aa": "median_subject_to_aa_end",
            "median_subject_midpoint_aa": "median_subject_midpoint_aa_end",
            "minimum_subject_from_aa": "minimum_subject_from_aa_end",
            "maximum_subject_to_aa": "maximum_subject_to_aa_end",
            "median_bitscore": "median_bitscore_end",
            "dominant_viral_species": "dominant_viral_species_end",
        }
    )

    start = grouped.loc[
        grouped["endpoint_group"].eq("start_only"),
        ["peak_id", "viral_subject_id", *MEASUREMENT_COLUMNS],
    ].rename(
        columns={
            "target_count": "exclusive_start_target_count",
            "median_subject_from_aa": "median_subject_from_aa_start",
            "median_subject_to_aa": "median_subject_to_aa_start",
            "median_subject_midpoint_aa": "median_subject_midpoint_aa_start",
            "minimum_subject_from_aa": "minimum_subject_from_aa_start",
            "maximum_subject_to_aa": "maximum_subject_to_aa_start",
            "median_bitscore": "median_bitscore_start",
            "dominant_viral_species": "dominant_viral_species_start",
        }
    )
    both = grouped.loc[
        grouped["endpoint_group"].eq("both_end_start"),
        ["peak_id", "viral_subject_id", "target_count"],
    ].rename(columns={"target_count": "both_endpoint_target_count"})

    compared = end.merge(
        start,
        on=["peak_id", "viral_subject_id"],
        how="inner",
        validate="one_to_one",
    ).merge(
        both,
        on=["peak_id", "viral_subject_id"],
        how="left",
        validate="one_to_one",
    )
    compared["both_endpoint_target_count"] = (
        compared["both_endpoint_target_count"].fillna(0).astype("int64")
    )
    compared["subject_midpoint_shift_aa"] = (
        compared["median_subject_midpoint_aa_start"]
        - compared["median_subject_midpoint_aa_end"]
    )
    compared["enough_exclusive_target_contigs"] = (
        compared["exclusive_end_target_count"].ge(min_targets_per_side)
        & compared["exclusive_start_target_count"].ge(min_targets_per_side)
    )

    compared["subject_coordinate_order"] = "overlapping_subject_coordinates"
    compared.loc[
        compared["subject_midpoint_shift_aa"].ge(min_midpoint_shift_aa),
        "subject_coordinate_order",
    ] = "increasing_subject_coordinates"
    compared.loc[
        compared["subject_midpoint_shift_aa"].le(-min_midpoint_shift_aa),
        "subject_coordinate_order",
    ] = "decreasing_subject_coordinates"

    return (
        compared.loc[:, OUTPUT_COLUMNS]
        .sort_values(
            ["query_id", "peak_position", "score_geometry", "viral_subject_id"]
        )
        .reset_index(drop=True)
    )


def compare_peak_viral_subject_coordinates(
    annotations_path: Path,
    output_path: Path,
    *,
    min_targets_per_side: int = 2,
    min_midpoint_shift_aa: float = 100.0,
    force: bool = False,
) -> dict[str, object]:
    """Compare shared viral subjects without assigning a reference action."""

    if not annotations_path.is_file():
        raise FileNotFoundError(
            f"peak target annotation table does not exist: {annotations_path}"
        )
    if output_path.exists() and not force:
        raise FileExistsError(f"output already exists: {output_path}")
    if min_targets_per_side < 1:
        raise ValueError("min_targets_per_side must be >= 1")
    if min_midpoint_shift_aa <= 0:
        raise ValueError("min_midpoint_shift_aa must be > 0")

    annotations = read_viral_subject_targets(annotations_path)
    targets = prepare_viral_subject_targets(annotations)
    grouped = summarize_viral_subject_targets(targets)
    compared = compare_end_start_subject_coordinates(
        grouped,
        min_targets_per_side=min_targets_per_side,
        min_midpoint_shift_aa=min_midpoint_shift_aa,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    partial_path = output_path.with_suffix(".partial.parquet")
    partial_path.unlink(missing_ok=True)
    try:
        compared.to_parquet(partial_path, index=False)
        partial_path.replace(output_path)
    except Exception:
        partial_path.unlink(missing_ok=True)
        raise

    order_counts = compared["subject_coordinate_order"].value_counts()
    enough_count = int(compared["enough_exclusive_target_contigs"].sum())
    return {
        "output": str(output_path),
        "shared_viral_subject_count": len(compared),
        "peak_count_with_shared_viral_subject": int(compared["peak_id"].nunique()),
        "increasing_subject_coordinate_count": int(
            order_counts.get("increasing_subject_coordinates", 0)
        ),
        "decreasing_subject_coordinate_count": int(
            order_counts.get("decreasing_subject_coordinates", 0)
        ),
        "overlapping_subject_coordinate_count": int(
            order_counts.get("overlapping_subject_coordinates", 0)
        ),
        "enough_exclusive_target_contig_count": enough_count,
        "insufficient_target_contig_count": len(compared) - enough_count,
        "min_targets_per_side": min_targets_per_side,
        "min_midpoint_shift_aa": min_midpoint_shift_aa,
    }
