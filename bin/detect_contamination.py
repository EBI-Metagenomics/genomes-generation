#!/usr/bin/env python3

import argparse
import csv
import sys

# Clade values CAT uses for positions it could not assign to a taxon at a given rank
UNASSIGNED = ("not classified", "NA", "no support")


def parse_table(lines, required_columns, path):
    """
    Parse a CAT table whose first line is the "# "-prefixed column header.
    Columns are accessed by name so a change in column order between CAT
    versions cannot silently select the wrong field.
    """
    header = lines[0].lstrip("# ").rstrip("\n").split("\t")
    missing = [c for c in required_columns if c not in header]
    if missing:
        sys.exit(f"Column(s) {missing} not found in header of {path}: {header}")
    # Rows of unclassified contigs are shorter than the header: missing fields become None
    return csv.DictReader(lines[1:], fieldnames=header, delimiter="\t", quoting=csv.QUOTE_NONE)


def get_contamination(cat_file, tax):
    """
    Parse CAT summarise output ([prefix].summary.txt) for a given rank.
    The first line holds the total genome length; the "# rank" header
    comes after a few more comment lines.
    """
    with open(cat_file) as f:
        lines = f.read().splitlines()
    # Line 1 looks like "# total number of contigs in bin.fa is 123 representing 2,345,678 positions."
    # The second-to-last word is the bin length in bp, written with thousands separators.
    total_bp = int(lines[0].split()[-2].replace(",", ""))
    # Index of the table header ("# rank\tclade\t..."), which follows the summary comment lines;
    # None if no such line exists.
    header_idx = next((i for i, l in enumerate(lines) if l.startswith("# rank")), None)
    if header_idx is None:
        sys.exit(f"No '# rank' header found in {cat_file}")
    rows = parse_table(lines[header_idx:], ["rank", "clade", "number of positions"], cat_file)

    total_cont = 0
    cont_tax = []
    # Placeholder until the first real clade is seen
    main_tax = "Not classified"
    # The table lists all ranks in turn; within a rank, CAT sorts clades by
    # "number of positions", largest first.
    for row in rows:
        if row["rank"] != tax:
            continue
        taxon = row["clade"]
        if taxon in UNASSIGNED:
            continue
        if main_tax == "Not classified":
            # First (largest) real clade is the bin's main lineage
            main_tax = taxon
        else:
            # Every other clade at this rank is a minority lineage, i.e. contamination
            cont_tax.append(taxon)
            total_cont += int(row["number of positions"])
    # Share of the whole bin (unclassified bp included) that belongs to contaminating clades
    cont = float(total_cont) / total_bp * 100
    return main_tax, cont_tax, cont


def get_contigs(contig_stats, taxa):
    """
    Parse CAT >= 5 contig2classification.official_names.txt.
    Classified contigs are flagged "taxid assigned" or "taxid assigned (1/2)",
    and rank values look like "Bacteria: 1.00" or "Bacteria*: 1.00".
    """
    with open(contig_stats) as f:
        rows = parse_table(f.read().splitlines(), ["contig", "classification", "superkingdom", "phylum"], contig_stats)
    excl_contigs = set()
    for row in rows:
        if not row["classification"].startswith("taxid assigned"):
            continue
        # "Bacillota*: 0.87" -> "Bacillota" (drop the support score and the "*" marker);
        # a missing field (None) becomes ""
        kingdom, phylum = (
            (row[rank] or "").rsplit(": ", 1)[0].rstrip("*")
            for rank in ("superkingdom", "phylum")
        )
        # taxa mixes contaminating kingdoms and phyla: a match at either rank excludes the contig
        if kingdom in taxa or phylum in taxa:
            excl_contigs.add(row["contig"])
    return excl_contigs


def main():
    parser = argparse.ArgumentParser(
        description="Detect contamination in a bin from CAT results"
    )
    parser.add_argument(
        "-s", "--summary", required=True, help="[genome_prefix].summary.txt"
    )
    parser.add_argument(
        "-n", "--names", required=True, help="[genome_prefix].contig2classification.official_names.txt"
    )
    parser.add_argument(
        "-i", "--sample-name", required=True, help="genome prefix, used for output file names"
    )
    args = parser.parse_args()

    kingdom, kingdom_cont_tax, kingdom_cont = get_contamination(args.summary, "superkingdom")
    phylum, phylum_cont_tax, phylum_cont = get_contamination(args.summary, "phylum")

    with open(f"{args.sample_name}.cont-stats.tsv", "w") as out:
        out.write(f"Lineage\t{kingdom}\t{phylum}\n")
        out.write(
            f"Contamination\t{kingdom_cont:.2f}% ({','.join(kingdom_cont_tax)})"
            f"\t{phylum_cont:.2f}% ({','.join(phylum_cont_tax)})\n"
        )

    # The contigs file is always created; it stays empty when there is no contamination,
    # which the Nextflow module uses to decide whether to clean the bin.
    excl_tax = kingdom_cont_tax + phylum_cont_tax
    excl_contigs = get_contigs(args.names, excl_tax) if excl_tax else set()
    with open(f"{args.sample_name}.contamination_contigs.txt", "w") as out:
        for contig in sorted(excl_contigs):
            out.write(f"{contig}\n")


if __name__ == "__main__":
    main()
