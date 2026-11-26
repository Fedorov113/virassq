"""Click commands for MMseqs2 and individual screening stages."""

from __future__ import annotations

import json
from pathlib import Path

import click

from virassq.alignments import (
    import_raw_alignments,
    normalize_raw_alignments,
)
from virassq.boundary_score_peaks import (
    select_boundary_score_peaks,
)
from virassq.boundary_scoring import (
    score_selected_representatives,
)
from virassq.decisions import (
    DEFAULT_PEAK_DECISION_THRESHOLDS,
    PeakDecisionThresholds,
    decide_peak_actions,
)
from virassq.peak_annotation_summary import (
    summarize_peak_target_annotations,
)
from virassq.peak_target_annotations import (
    annotate_peak_targets_with_diamond_hits,
)
from virassq.peak_targets import (
    assign_peak_targets,
)
from virassq.reclustering import (
    run_reclustering_after_quarantine,
)
from virassq.search import (
    export_search_alignments,
    run_raw_clustering,
)

from virassq.alternative_layouts import (
    measure_peak_alternative_layouts,
)
from virassq.alternative_representatives import (
    find_peak_alternative_representatives,
)
from virassq.peak_descriptions import build_peak_descriptions
from virassq.peak_viral_subject_order import (
    compare_peak_viral_subject_coordinates,
)
from virassq.score_summary import (
    format_boundary_score_summary,
    summarize_boundary_scores,
)

PATH = click.Path(path_type=Path)


@click.command(
    "cluster-raw-contigs",
    help="Cluster raw contigs and retain the raw-to-raw MMseqs2 resultDB.",
)
@click.option("--contigs", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option("--temp-directory", type=PATH, required=True)
@click.option("--mmseqs", default="mmseqs", show_default=True)
@click.option("--threads", type=int, default=32, show_default=True)
@click.option("--min-seq-id", type=float, default=0.90, show_default=True)
@click.option("--min-aln-len", type=int, default=300, show_default=True)
@click.option("--min-target-coverage", type=float, default=0.80, show_default=True)
@click.option("--sensitivity", type=float, default=7.5, show_default=True)
@click.option("--max-seqs", type=int, default=1_000, show_default=True)
@click.option("--max-seq-len", type=int, default=1_000_000, show_default=True)
def cluster_raw_contigs_command(
    contigs: Path,
    output_directory: Path,
    temp_directory: Path,
    mmseqs: str,
    threads: int,
    min_seq_id: float,
    min_aln_len: int,
    min_target_coverage: float,
    sensitivity: float,
    max_seqs: int,
    max_seq_len: int,
) -> None:
    result = run_raw_clustering(
        contigs,
        output_directory,
        temp_directory,
        mmseqs=mmseqs,
        threads=threads,
        min_sequence_identity=min_seq_id,
        min_alignment_length=min_aln_len,
        min_target_coverage=min_target_coverage,
        sensitivity=sensitivity,
        max_hits_per_query=max_seqs,
        max_sequence_length=max_seq_len,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "export-search-alignments",
    help="Export all alignment rows from a persisted MMseqs2 resultDB.",
)
@click.option("--sequence-database", type=PATH, required=True)
@click.option("--result-database", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--mmseqs", default="mmseqs", show_default=True)
@click.option("--threads", type=int, default=32, show_default=True)
def export_search_alignments_command(
    sequence_database: Path,
    result_database: Path,
    output: Path,
    mmseqs: str,
    threads: int,
) -> None:
    result = export_search_alignments(
        sequence_database,
        result_database,
        output,
        mmseqs=mmseqs,
        threads=threads,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "recluster-after-quarantine",
    help="Filter quarantine contigs from persisted MMseqs2 DBs and recluster.",
)
@click.option("--sequence-database", type=PATH, required=True)
@click.option("--result-database", type=PATH, required=True)
@click.option("--quarantine-ids", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option("--mmseqs", default="mmseqs", show_default=True)
@click.option("--threads", type=int, default=32, show_default=True)
@click.option(
    "--cluster-mode",
    type=click.IntRange(0, 3),
    default=2,
    show_default=True,
)
def recluster_after_quarantine_command(
    sequence_database: Path,
    result_database: Path,
    quarantine_ids: Path,
    output_directory: Path,
    mmseqs: str,
    threads: int,
    cluster_mode: int,
) -> None:
    result = run_reclustering_after_quarantine(
        sequence_database,
        result_database,
        quarantine_ids,
        output_directory,
        mmseqs=mmseqs,
        threads=threads,
        cluster_mode=cluster_mode,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "import-raw-alignments", help="Convert raw MMseqs2 alignment TSV to typed Parquet."
)
@click.option("--input", "input_path", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=32, show_default=True)
def import_alignments_command(input_path: Path, output: Path, threads: int) -> None:
    click.echo(
        json.dumps(import_raw_alignments(input_path, output, threads=threads), indent=2)
    )


@click.command(
    "normalize-raw-alignments",
    help="Remove self hits and normalize intervals and orientation.",
)
@click.option("--input", "input_path", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=32, show_default=True)
def normalize_alignments_command(input_path: Path, output: Path, threads: int) -> None:
    click.echo(
        json.dumps(
            normalize_raw_alignments(input_path, output, threads=threads), indent=2
        )
    )


@click.command(
    "score-boundaries",
    help="Count alignment starts and ends along selected NT representatives.",
)
@click.option("--queries", type=PATH, required=True)
@click.option("--alignments", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option("--radius-nt", type=int, default=50, show_default=True)
@click.option(
    "--threads",
    type=int,
    default=32,
    show_default=True,
    help="DuckDB threads used while reading and joining Parquet inputs.",
)
@click.option(
    "--workers",
    type=int,
    default=8,
    show_default=True,
    help="Processes that score independent representatives.",
)
@click.option("--profile-batch-rows", type=int, default=500_000, show_default=True)
@click.option("--force", is_flag=True)
def score_boundaries_command(
    queries: Path,
    alignments: Path,
    output_directory: Path,
    radius_nt: int,
    threads: int,
    workers: int,
    profile_batch_rows: int,
    force: bool,
) -> None:
    result = score_selected_representatives(
        queries,
        alignments,
        output_directory,
        radius_nt=radius_nt,
        threads=threads,
        workers=workers,
        profile_batch_rows=profile_batch_rows,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "summarize-boundary-scores",
    help="Print representative counts at selected boundary-score thresholds.",
)
@click.option("--scoring-directory", type=PATH, required=True)
@click.option(
    "--max-spanning-target-count",
    type=int,
    help=(
        "Optional exploratory filter applied before maxima. By default all "
        "spanning_target_count values are retained."
    ),
)
@click.option(
    "--minimum-score",
    "minimum_scores",
    type=int,
    multiple=True,
    default=(1, 2, 3, 5, 10),
    show_default=True,
)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def summarize_boundary_scores_command(
    scoring_directory: Path,
    max_spanning_target_count: int | None,
    minimum_scores: tuple[int, ...],
    threads: int,
    force: bool,
) -> None:
    result = summarize_boundary_scores(
        scoring_directory,
        max_spanning_target_count=max_spanning_target_count,
        minimum_scores=minimum_scores,
        threads=threads,
        force=force,
    )
    click.echo(format_boundary_score_summary(result))
    click.echo(f"\nTable: {result['table']}")


@click.command(
    "select-boundary-score-peaks",
    help="Select separated peaks for each enabled boundary score.",
)
@click.option("--profiles", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option("--min-local-b-score", type=int)
@click.option("--min-directional-b-score", type=int)
@click.option("--min-overlap-b-score", type=int)
@click.option(
    "--min-one-sided-score",
    type=int,
    help="Apply one threshold to both end-dominant and start-dominant scores.",
)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def select_boundary_score_peaks_command(
    profiles: Path,
    output_directory: Path,
    min_local_b_score: int | None,
    min_directional_b_score: int | None,
    min_overlap_b_score: int | None,
    min_one_sided_score: int | None,
    threads: int,
    force: bool,
) -> None:
    result = select_boundary_score_peaks(
        profiles,
        output_directory,
        min_local_b_score=min_local_b_score,
        min_directional_b_score=min_directional_b_score,
        min_overlap_b_score=min_overlap_b_score,
        min_one_sided_score=min_one_sided_score,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "assign-peak-targets",
    help="Assign raw target contigs and exact count flags to boundary score peaks.",
)
@click.option("--peaks", type=PATH, required=True)
@click.option("--alignments", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def assign_peak_targets_command(
    peaks: Path,
    alignments: Path,
    output: Path,
    threads: int,
    force: bool,
) -> None:
    result = assign_peak_targets(
        peaks,
        alignments,
        output,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "annotate-peak-targets",
    help="Join target contigs counted at each peak to their DIAMOND best hits.",
)
@click.option("--peaks", type=PATH, required=True)
@click.option("--peak-targets", type=PATH, required=True)
@click.option("--contig-best-hits", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def annotate_peak_targets_command(
    peaks: Path,
    peak_targets: Path,
    contig_best_hits: Path,
    output: Path,
    threads: int,
    force: bool,
) -> None:
    result = annotate_peak_targets_with_diamond_hits(
        peaks,
        peak_targets,
        contig_best_hits,
        output,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "summarize-peak-target-annotations",
    help="Summarize target-contig DIAMOND fields on the end and start sides.",
)
@click.option("--peaks", type=PATH, required=True)
@click.option("--peak-target-annotations", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def summarize_peak_target_annotations_command(
    peaks: Path,
    peak_target_annotations: Path,
    output: Path,
    threads: int,
    force: bool,
) -> None:
    result = summarize_peak_target_annotations(
        peaks,
        peak_target_annotations,
        output,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "compare-peak-viral-subject-coordinates",
    help="Compare one viral DIAMOND subject between end and start target contigs.",
)
@click.option("--peak-target-annotations", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--min-targets-per-side", type=int, default=2, show_default=True)
@click.option("--min-midpoint-shift-aa", type=float, default=100.0, show_default=True)
@click.option("--force", is_flag=True)
def compare_peak_viral_subject_coordinates_command(
    peak_target_annotations: Path,
    output: Path,
    min_targets_per_side: int,
    min_midpoint_shift_aa: float,
    force: bool,
) -> None:
    result = compare_peak_viral_subject_coordinates(
        peak_target_annotations,
        output,
        min_targets_per_side=min_targets_per_side,
        min_midpoint_shift_aa=min_midpoint_shift_aa,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "find-peak-alternative-representatives",
    help="Follow peak target contigs to other MMseqs2 representatives.",
)
@click.option("--peak-targets", type=PATH, required=True)
@click.option("--alignments", type=PATH, required=True)
@click.option("--cluster-members", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def find_peak_alternative_representatives_command(
    peak_targets: Path,
    alignments: Path,
    cluster_members: Path,
    output_directory: Path,
    threads: int,
    force: bool,
) -> None:
    result = find_peak_alternative_representatives(
        peak_targets,
        alignments,
        cluster_members,
        output_directory,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "build-peak-descriptions",
    help="Combine peak scores, DIAMOND fields and alternative representatives.",
)
@click.option("--peak-annotation-summary", type=PATH, required=True)
@click.option("--peak-viral-subject-order", type=PATH, required=True)
@click.option("--peak-alternative-representatives", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--force", is_flag=True)
def build_peak_descriptions_command(
    peak_annotation_summary: Path,
    peak_viral_subject_order: Path,
    peak_alternative_representatives: Path,
    output: Path,
    force: bool,
) -> None:
    result = build_peak_descriptions(
        peak_annotation_summary,
        peak_viral_subject_order,
        peak_alternative_representatives,
        output,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "measure-peak-alternative-layouts",
    help="Measure union coverage and endpoint order on alternative representatives.",
)
@click.option("--links", type=PATH, required=True)
@click.option("--output", type=PATH, required=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--force", is_flag=True)
def measure_peak_alternative_layouts_command(
    links: Path,
    output: Path,
    threads: int,
    force: bool,
) -> None:
    result = measure_peak_alternative_layouts(
        links,
        output,
        threads=threads,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


@click.command(
    "decide-peak-actions",
    help="Assign review or quarantine actions from measured peak properties.",
)
@click.option("--peak-descriptions", type=PATH, required=True)
@click.option("--alternative-layouts", type=PATH, required=True)
@click.option("--alternative-links", type=PATH, required=True)
@click.option("--output-directory", type=PATH, required=True)
@click.option(
    "--max-spanning-target-count",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.max_spanning_target_count,
    show_default=True,
)
@click.option(
    "--min-end-start-target-count",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.min_end_start_target_count,
    show_default=True,
)
@click.option(
    "--min-directional-or-overlap-b-score",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.min_directional_or_overlap_b_score,
    show_default=True,
)
@click.option(
    "--min-dominant-annotation-fraction",
    type=float,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.min_dominant_annotation_fraction,
    show_default=True,
)
@click.option(
    "--min-alternative-union-coverage-fraction",
    type=float,
    default=(DEFAULT_PEAK_DECISION_THRESHOLDS.min_alternative_union_coverage_fraction),
    show_default=True,
)
@click.option(
    "--max-alternative-gap-nt",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.max_alternative_gap_nt,
    show_default=True,
)
@click.option(
    "--min-one-sided-score",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.min_one_sided_score,
    show_default=True,
)
@click.option(
    "--min-unsupported-extension-nt",
    type=int,
    default=DEFAULT_PEAK_DECISION_THRESHOLDS.min_unsupported_extension_nt,
    show_default=True,
)
@click.option("--force", is_flag=True)
def decide_peak_actions_command(
    peak_descriptions: Path,
    alternative_layouts: Path,
    alternative_links: Path,
    output_directory: Path,
    max_spanning_target_count: int,
    min_end_start_target_count: int,
    min_directional_or_overlap_b_score: int,
    min_dominant_annotation_fraction: float,
    min_alternative_union_coverage_fraction: float,
    max_alternative_gap_nt: int,
    min_one_sided_score: int,
    min_unsupported_extension_nt: int,
    force: bool,
) -> None:
    thresholds = PeakDecisionThresholds(
        max_spanning_target_count=max_spanning_target_count,
        min_end_start_target_count=min_end_start_target_count,
        min_directional_or_overlap_b_score=(min_directional_or_overlap_b_score),
        min_dominant_annotation_fraction=min_dominant_annotation_fraction,
        min_alternative_union_coverage_fraction=(
            min_alternative_union_coverage_fraction
        ),
        max_alternative_gap_nt=max_alternative_gap_nt,
        min_one_sided_score=min_one_sided_score,
        min_unsupported_extension_nt=min_unsupported_extension_nt,
    )
    result = decide_peak_actions(
        peak_descriptions,
        output_directory,
        alternative_layouts_path=alternative_layouts,
        alternative_links_path=alternative_links,
        thresholds=thresholds,
        force=force,
    )
    click.echo(json.dumps(result, indent=2))


stage_commands = (
    cluster_raw_contigs_command,
    recluster_after_quarantine_command,
    export_search_alignments_command,
    import_alignments_command,
    normalize_alignments_command,
    score_boundaries_command,
    summarize_boundary_scores_command,
    select_boundary_score_peaks_command,
    assign_peak_targets_command,
    annotate_peak_targets_command,
    summarize_peak_target_annotations_command,
    compare_peak_viral_subject_coordinates_command,
    find_peak_alternative_representatives_command,
    build_peak_descriptions_command,
    measure_peak_alternative_layouts_command,
    decide_peak_actions_command,
)
