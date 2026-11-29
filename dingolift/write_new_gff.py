"""GFF3/GTF output writer matching upstream Liftoff 1.6.3 formatting."""

from __future__ import annotations

import sys

from dingolift import __upstream_version__, __version__, liftoff_utils


def write_header(f, out_type: str) -> None:
    if out_type == "gff3":
        f.write("##gff-version 3\n")
    f.write(f"# DingoLift v{__version__} (Liftoff v{__upstream_version__})\n")
    f.write("# " + " ".join(sys.argv) + "\n")


def write_new_gff(lifted_features, args, feature_db) -> None:
    close_file = args.o != "stdout"
    f = open(args.o, "w", encoding="utf-8", buffering=256 * 1024) if close_file else sys.stdout
    try:
        out_type = feature_db.dialect["fmt"]
        write_header(f, out_type)
        parents = liftoff_utils.get_parent_list(lifted_features)
        parents.sort(key=lambda x: x.id)
        final_parent_list = finalize_parent_features(parents, args)
        final_parent_list.sort(key=lambda x: (x.seqid, x.start))
        lines: list[str] = []
        for final_parent in final_parent_list:
            child_features = lifted_features[final_parent.attributes["copy_id"][0]]
            parent_child_dict = build_parent_dict(child_features, final_parent)
            _collect_feature_lines([final_parent], parent_child_dict, out_type, lines)
        if lines:
            f.write("\n".join(lines) + "\n")
    finally:
        if close_file:
            f.close()


def finalize_parent_features(parents, args):
    final_parent_list = []
    copy_num_dict: dict[str, int] = {}
    for parent in parents:
        if parent.id in copy_num_dict:
            copy_num_dict[parent.id] += 1
        else:
            copy_num_dict[parent.id] = 0
        add_attributes(parent, copy_num_dict[parent.id], args)
        final_parent_list.append(parent)
    return final_parent_list


def add_attributes(parent, copy_num: int, args) -> None:
    parent.score = "."
    keys_to_readd = ("copy_num_ID", "partial_mapping", "low_identity", "extra_copy_number")
    if "copy_id" not in parent.attributes:
        parent.attributes["copy_id"] = parent.attributes["copy_num_ID"]
    for key in keys_to_readd:
        parent.attributes.pop(key, None)
    parent.attributes["extra_copy_number"] = [str(copy_num)]
    parent.attributes["copy_num_ID"] = [f"{parent.id}_{copy_num}"]
    if float(parent.attributes["coverage"][0]) < args.a:
        parent.attributes["partial_mapping"] = ["True"]
    if float(parent.attributes["sequence_ID"][0]) < args.s:
        parent.attributes["low_identity"] = ["True"]


def build_parent_dict(child_features, final_parent):
    parent_child_dict: dict[str, list] = {}
    extra_copy = final_parent.attributes["extra_copy_number"]
    for child in child_features:
        if "Parent" in child.attributes:
            child.attributes["extra_copy_number"] = extra_copy
            parent_child_dict.setdefault(child.attributes["Parent"][0], []).append(child)
    return parent_child_dict


def _collect_feature_lines(children, parent_dict, output_type: str, out_lines: list[str]) -> None:
    for child in children:
        out_lines.append(format_line(child, output_type))
        sub = parent_dict.get(child.id)
        if sub:
            _collect_feature_lines(sub, parent_dict, output_type, out_lines)


def format_line(feature, output_type: str) -> str:
    if feature.attributes["extra_copy_number"][0] != "0":
        attr_dict = edit_copy_ids(feature)
    else:
        attr_dict = feature.attributes
    if output_type == "gff3":
        return make_gff_line(attr_dict, feature)
    return make_gtf_line(attr_dict, feature)


def make_gff_line(attr_dict, feature) -> str:
    parts = [f"ID={attr_dict['ID'][0]}"]
    for attr, values in attr_dict.items():
        if attr != "copy_id" and attr != "ID":
            parts.append(f"{attr}={','.join(values)}")
    return (
        f"{feature.seqid}\t{feature.source}\t{feature.featuretype}\t{feature.start}\t"
        f"{feature.end}\t.\t{feature.strand}\t.\t{';'.join(parts)}"
    )


def edit_copy_ids(feature):
    new_attr_dict = feature.attributes.copy()
    copy_num = feature.attributes["extra_copy_number"][0]
    for attr, values in feature.attributes.items():
        if attr[-3:] == "_id":
            new_attr_dict[attr] = [f"{values[0]}_{copy_num}"]
        elif attr == "ID":
            new_attr_dict["ID"] = [f"{values[0]}_{copy_num}"]
        elif attr == "Parent":
            new_attr_dict["Parent"] = [f"{values[0]}_{copy_num}"]
    return new_attr_dict


def make_gtf_line(attr_dict, feature) -> str:
    parts = []
    for attr, values in attr_dict.items():
        if attr != "copy_id" and values:
            parts.append(f'{attr} "{",".join(values)}"; ')
    return (
        f"{feature.seqid}\t{feature.source}\t{feature.featuretype}\t{feature.start}\t"
        f"{feature.end}\t.\t{feature.strand}\t.\t{''.join(parts)}"
    )
