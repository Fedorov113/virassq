"""Combine measured peak properties into one descriptive row per peak.

The detailed input tables remain authoritative. This module only makes a wide
review table; it does not assign keep, review or quarantine actions::

    peak annotation summary -----------\
    shared viral-subject coordinates ---+--> peak_descriptions.parquet
    alternative representatives -------/
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

ANNOTATION_RELATIONS = {
    "best_domain": ("end_dominant_best_domain", "start_dominant_best_domain"),
    "best_family": ("end_dominant_best_family", "start_dominant_best_family"),
    "best_genus": ("end_dominant_best_genus", "start_dominant_best_genus"),
    "best_species": ("end_dominant_best_species", "start_dominant_best_species"),
    "best_viral_family": (
        "end_dominant_best_viral_family",
        "start_dominant_best_viral_family",
    ),
    "viral_protein_role": (
        "end_dominant_viral_protein_role",
        "start_dominant_viral_protein_role",
    ),
    "viral_protein_named_tokens": (
        "end_dominant_viral_protein_named_tokens",
        "start_dominant_viral_protein_named_tokens",
    ),
}
SUBJECT_COUNT_COLUMNS = [
    "shared_viral_subject_count",
    "shared_viral_subject_with_enough_targets_count",
    "increasing_viral_subject_coordinate_count",
    "decreasing_viral_subject_coordinate_count",
    "overlapping_viral_subject_coordinate_count",
]
ALTERNATIVE_COUNT_COLUMNS = [
    "alternative_representative_count",
    "two_sided_alternative_representative_count",
    "end_only_alternative_representative_count",
    "start_only_alternative_representative_count",
    "maximum_peak_target_count_on_alternative",
    "maximum_end_target_count_on_alternative",
    "maximum_start_target_count_on_alternative",
    "maximum_both_endpoint_target_count_on_alternative",
]


def describe_endpoint_annotation_relations(descriptions: pd.DataFrame) -> None:
    """Add literal same/different/missing states for dominant endpoint fields."""

    for name, (end_column, start_column) in ANNOTATION_RELATIONS.items():
        end = descriptions[end_column]
        start = descriptions[start_column]
        relation = pd.Series(pd.NA, index=descriptions.index, dtype="string")
        relation.loc[end.isna() & start.isna()] = "both_missing"
        relation.loc[end.notna() & start.isna()] = "start_missing"
        relation.loc[end.isna() & start.notna()] = "end_missing"
        relation.loc[end.notna() & start.notna() & end.eq(start)] = "same"
        relation.loc[end.notna() & start.notna() & end.ne(start)] = "different"
        descriptions[f"end_start_{name}_relation"] = relation


def summarize_peak_viral_subject_orders(subjects: pd.DataFrame) -> pd.DataFrame:
    """Collapse exact shared viral-subject rows to one row per peak."""

    measured = subjects.copy()
    measured["increasing_coordinates"] = measured["subject_coordinate_order"].eq(
        "increasing_subject_coordinates"
    )
    measured["decreasing_coordinates"] = measured["subject_coordinate_order"].eq(
        "decreasing_subject_coordinates"
    )
    measured["overlapping_coordinates"] = measured["subject_coordinate_order"].eq(
        "overlapping_subject_coordinates"
    )
    measured["absolute_subject_midpoint_shift_aa"] = measured[
        "subject_midpoint_shift_aa"
    ].abs()
    return (
        measured.groupby("peak_id", sort=True)
        .agg(
            shared_viral_subject_count=("viral_subject_id", "nunique"),
            shared_viral_subject_with_enough_targets_count=(
                "enough_exclusive_target_contigs",
                "sum",
            ),
            increasing_viral_subject_coordinate_count=(
                "increasing_coordinates",
                "sum",
            ),
            decreasing_viral_subject_coordinate_count=(
                "decreasing_coordinates",
                "sum",
            ),
            overlapping_viral_subject_coordinate_count=(
                "overlapping_coordinates",
                "sum",
            ),
            maximum_absolute_subject_midpoint_shift_aa=(
                "absolute_subject_midpoint_shift_aa",
                "max",
            ),
        )
        .reset_index()
    )


def summarize_peak_alternative_representatives(
    alternatives: pd.DataFrame,
) -> pd.DataFrame:
    """Collapse alternative representatives to counts and coordinate maxima."""

    measured = alternatives.copy()
    has_end = measured["end_target_count"].gt(0)
    has_start = measured["start_target_count"].gt(0)
    measured["has_end_and_start_targets"] = has_end & has_start
    measured["has_only_end_targets"] = has_end & ~has_start
    measured["has_only_start_targets"] = has_start & ~has_end
    measured["alternative_alignment_span_fraction"] = (
        measured["alternative_alignment_span_nt"]
        / measured["alternative_query_length"]
    )
    return (
        measured.groupby("peak_id", sort=True)
        .agg(
            alternative_representative_count=("alternative_query_id", "nunique"),
            two_sided_alternative_representative_count=(
                "has_end_and_start_targets",
                "sum",
            ),
            end_only_alternative_representative_count=(
                "has_only_end_targets",
                "sum",
            ),
            start_only_alternative_representative_count=(
                "has_only_start_targets",
                "sum",
            ),
            maximum_peak_target_count_on_alternative=(
                "peak_target_count_on_alternative",
                "max",
            ),
            maximum_end_target_count_on_alternative=("end_target_count", "max"),
            maximum_start_target_count_on_alternative=("start_target_count", "max"),
            maximum_both_endpoint_target_count_on_alternative=(
                "both_endpoint_target_count",
                "max",
            ),
            maximum_alternative_alignment_span_nt=(
                "alternative_alignment_span_nt",
                "max",
            ),
            maximum_alternative_alignment_span_fraction=(
                "alternative_alignment_span_fraction",
                "max",
            ),
        )
        .reset_index()
    )


def add_endpoint_target_count_balance(descriptions: pd.DataFrame) -> None:
    """Add signed and scale-free comparisons of end/start target counts."""

    end = descriptions["end_target_count"]
    start = descriptions["start_target_count"]
    descriptions["end_minus_start_target_count"] = end - start
    descriptions["smaller_endpoint_target_count"] = pd.concat(
        [end, start], axis=1
    ).min(axis=1)
    descriptions["larger_endpoint_target_count"] = pd.concat(
        [end, start], axis=1
    ).max(axis=1)
    descriptions["smaller_to_larger_target_count_fraction"] = (
        descriptions["smaller_endpoint_target_count"]
        / descriptions["larger_endpoint_target_count"]
    )


def build_peak_descriptions(
    peak_annotation_summary_path: Path,
    peak_viral_subject_order_path: Path,
    peak_alternative_representatives_path: Path,
    output_path: Path,
    *,
    force: bool = False,
) -> dict[str, object]:
    """Write one descriptive row per peak without assigning an action."""

    for description, path in (
        ("peak annotation summary", peak_annotation_summary_path),
        ("peak viral-subject order table", peak_viral_subject_order_path),
        ("peak alternative representative table", peak_alternative_representatives_path),
    ):
        if not path.is_file():
            raise FileNotFoundError(f"{description} does not exist: {path}")
    if output_path.exists() and not force:
        raise FileExistsError(f"output already exists: {output_path}")

    descriptions = pd.read_parquet(peak_annotation_summary_path)
    if descriptions["peak_id"].duplicated().any():
        raise ValueError("peak annotation summary must contain one row per peak_id")

    subjects = summarize_peak_viral_subject_orders(
        pd.read_parquet(peak_viral_subject_order_path)
    )
    alternatives = summarize_peak_alternative_representatives(
        pd.read_parquet(peak_alternative_representatives_path)
    )
    known_peak_ids = set(descriptions["peak_id"])
    for name, table in (("viral-subject", subjects), ("alternative", alternatives)):
        unknown_count = len(set(table["peak_id"]) - known_peak_ids)
        if unknown_count:
            raise ValueError(
                f"{name} summary contains {unknown_count} peak_id values absent "
                "from the annotation summary"
            )

    descriptions = descriptions.merge(
        subjects, on="peak_id", how="left", validate="one_to_one"
    ).merge(alternatives, on="peak_id", how="left", validate="one_to_one")

    count_columns = [*SUBJECT_COUNT_COLUMNS, *ALTERNATIVE_COUNT_COLUMNS]
    descriptions[count_columns] = descriptions[count_columns].fillna(0).astype("int64")
    add_endpoint_target_count_balance(descriptions)
    describe_endpoint_annotation_relations(descriptions)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    partial_path = output_path.with_suffix(".partial.parquet")
    partial_path.unlink(missing_ok=True)
    try:
        descriptions.to_parquet(partial_path, index=False)
        partial_path.replace(output_path)
    except Exception:
        partial_path.unlink(missing_ok=True)
        raise

    return {
        "output": str(output_path),
        "peak_count": len(descriptions),
        "peak_count_with_shared_viral_subject": int(
            descriptions["shared_viral_subject_count"].gt(0).sum()
        ),
        "peak_count_with_alternative_representative": int(
            descriptions["alternative_representative_count"].gt(0).sum()
        ),
        "peak_count_with_two_sided_alternative_representative": int(
            descriptions["two_sided_alternative_representative_count"].gt(0).sum()
        ),
    }
