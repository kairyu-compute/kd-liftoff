"""Feature hierarchy loading and reference gene sequence extraction for DingoLift."""

from __future__ import annotations

import os
import sys

from dingolift import fasta_io
from dingolift.feature_models import FeatureHierarchy, NewFeature, ParentOrder
from dingolift.gff_store import FeatureStore, SqliteFeatureDB


def extract_features_to_lift(ref_chroms, liftover_type, parents_to_lift, args):
    print("extracting features")
    os.makedirs(args.dir, exist_ok=True)
    feature_db = create_feature_db_connections(args)
    feature_hierarchy, parent_order = seperate_parents_and_children(feature_db, parents_to_lift)
    get_gene_sequences(feature_hierarchy.parents, ref_chroms, args, liftover_type)
    return feature_hierarchy, feature_db, parent_order


def create_feature_db_connections(args):
    disable_transcripts = not bool(args.infer_transcripts)
    disable_genes = not bool(args.infer_genes)
    return build_database(args.db, args.g, disable_transcripts, disable_genes)


def build_database(db, gff_file, disable_transcripts, disable_genes):
    if db is None:
        try:
            return FeatureStore(
                gff_file,
                disable_infer_transcripts=disable_transcripts,
                disable_infer_genes=disable_genes,
            )
        except ValueError as exc:
            sys.exit(str(exc))
    return SqliteFeatureDB(db)


def seperate_parents_and_children(feature_db, parent_types_to_lift) -> tuple[FeatureHierarchy, ParentOrder]:
    return feature_db.build_hierarchy(list(parent_types_to_lift))


def get_gene_sequences(parent_dict: dict[str, NewFeature], ref_chroms, args, liftover_type):
    if liftover_type == "unplaced":
        open(os.path.join(args.dir, "unplaced_genes.fa"), "w", encoding="utf-8").close()

    sorted_parents = sorted(parent_dict.values(), key=lambda x: x.seqid)
    if not sorted_parents:
        sys.exit(
            "GFF does not contain any gene features. Use -f to provide a list of other feature types to lift over."
        )

    for chrom in ref_chroms:
        out_path = _get_fasta_out_path(chrom, args.reference, liftover_type, args.dir)
        chrom_filter = None if chrom == args.reference else chrom
        append = liftover_type == "unplaced"
        fasta_io.extract_gene_sequences_to_fasta(
            args.reference,
            sorted_parents,
            out_path,
            chrom_filter=chrom_filter,
            flank=float(args.flank),
            append=append,
        )


def _get_fasta_out_path(chrom_name: str, reference_fasta_name: str, liftover_type: str, inter_files: str) -> str:
    if chrom_name == reference_fasta_name and liftover_type in ("chrm_by_chrm", "copies"):
        fasta_out_name = "reference_all"
    elif liftover_type == "unmapped":
        fasta_out_name = "unmapped_to_expected_chrom"
    elif liftover_type == "unplaced":
        fasta_out_name = "unplaced"
    else:
        fasta_out_name = chrom_name
    return os.path.join(inter_files, f"{fasta_out_name}_genes.fa")
