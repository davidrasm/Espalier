#!/usr/bin/env python3
"""
Build a small reassortment-ready flu fixture from a larger one, for fast pipeline tests.

The full FluTest_subsampled fixture has 434 taxa, which makes an end-to-end pipeline
run take tens of minutes. This script cuts it down to a taxon count that still exercises
every stage (discordant segment trees, a non-trivial MAF, reassortment inference) while
running in seconds.

Taxa are chosen evenly across the sampling date range rather than at random, so the
fixture keeps the temporal and phylogenetic breadth of the source and is reproducible
without a seed.

Usage:
    python scripts/make_flu_smoke_fixture.py \
        --input-dir TestFiles/FluTest_subsampled \
        --output-dir TestFiles/FluTest_smoke \
        --max-taxa 40
"""

import argparse
import os
import sys
from pathlib import Path

import dendropy
from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from Espalier.Reassortment import find_matching_tree


def parse_date_key(label, date_field=-1):
    """Sort key from the pipe-delimited FASTA header, falling back to the label itself."""
    parts = label.split("|")
    if len(parts) >= 2:
        return (0, parts[date_field].strip(), label)
    return (1, "", label)


def evenly_spaced(items, count):
    """Deterministically pick count items spread across the ordered sequence."""
    if count >= len(items):
        return list(items)
    step = len(items) / float(count)
    return [items[min(int(index * step), len(items) - 1)] for index in range(count)]


def prune_tree(tree_file, keep_labels, out_file):
    tree = dendropy.Tree.get(
        path=str(tree_file),
        schema="newick",
        rooting="default-rooted",
        preserve_underscores=True,
    )
    retain = [
        leaf.taxon
        for leaf in tree.leaf_node_iter()
        if leaf.taxon is not None and leaf.taxon.label in keep_labels
    ]
    tree.retain_taxa(retain)
    tree.purge_taxon_namespace()
    tree.write(
        path=str(out_file),
        schema="newick",
        suppress_rooting=True,
        suppress_annotations=True,
    )
    return sum(1 for _ in tree.leaf_node_iter())


def main():
    parser = argparse.ArgumentParser(
        description="Build a small flu fixture from a larger reassortment-ready fixture"
    )
    parser.add_argument("--input-dir", "-i", required=True,
                        help="Source directory containing alignments/ and trees/")
    parser.add_argument("--output-dir", "-o", required=True,
                        help="Destination directory for the reduced fixture")
    parser.add_argument("--max-taxa", type=int, default=40,
                        help="Number of taxa to retain (default: 40)")
    parser.add_argument("--date-field", type=int, default=-1,
                        help="Pipe-delimited header field holding the date (default: last)")
    args = parser.parse_args()

    in_aln = Path(args.input_dir) / "alignments"
    in_tre = Path(args.input_dir) / "trees"
    out_aln = Path(args.output_dir) / "alignments"
    out_tre = Path(args.output_dir) / "trees"
    out_aln.mkdir(parents=True, exist_ok=True)
    out_tre.mkdir(parents=True, exist_ok=True)

    seq_files = sorted(path for path in in_aln.iterdir() if path.is_file()
                       and not path.name.startswith("."))
    if not seq_files:
        raise SystemExit(f"No alignments found in {in_aln}")

    # Only keep taxa present in every segment, so the pipeline sees a complete matrix
    records_by_file = {}
    shared = None
    for seq_file in seq_files:
        records = {record.id: record for record in SeqIO.parse(str(seq_file), "fasta")}
        records_by_file[seq_file] = records
        shared = set(records) if shared is None else (shared & set(records))

    ordered = sorted(shared, key=lambda label: parse_date_key(label, args.date_field))
    keep = set(evenly_spaced(ordered, args.max_taxa))
    print(f"Source taxa shared across {len(seq_files)} segments: {len(shared)}")
    print(f"Retaining {len(keep)} taxa spread across the date range")

    for seq_file in seq_files:
        kept = [record for label, record in records_by_file[seq_file].items()
                if label in keep]
        kept.sort(key=lambda record: parse_date_key(record.id, args.date_field))
        out_file = out_aln / seq_file.name
        SeqIO.write(kept, str(out_file), "fasta")
        print(f"  {seq_file.name}: wrote {len(kept)} sequences")

        tree_file = find_matching_tree(str(seq_file), str(in_tre))
        if tree_file is None:
            raise SystemExit(f"No tree found for {seq_file.name} in {in_tre}")
        out_tree = out_tre / Path(tree_file).name
        n_tips = prune_tree(tree_file, keep, out_tree)
        print(f"  {Path(tree_file).name}: pruned to {n_tips} tips")

    print(f"\nWrote fixture to {args.output_dir}")


if __name__ == "__main__":
    main()
