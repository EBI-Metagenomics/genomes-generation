#!/usr/bin/env python3

import argparse
import csv
import sys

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
    total_bp = int(lines[0].split()[-2].replace(",", ""))
    header_idx = next((i for i, l in enumerate(lines) if l.startswith("# rank")), None)
    if header_idx is None:
        sys.exit(f"No '# rank' header found in {cat_file}")
    rows = parse_table(lines[header_idx:], ["rank", "clade", "number of positions"], cat_file)

    total_cont = 0
    cont_tax = []
    main_tax = "Not classified"
    for row in rows:
        if row["rank"] != tax:
            continue
        taxon = row["clade"]
        if taxon in UNASSIGNED:
            continue
        if main_tax == "Not classified":
            main_tax = taxon
        else:
            cont_tax.append(taxon)
            total_cont += int(row["number of positions"])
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
        kingdom, phylum = (
            (row[rank] or "").rsplit(": ", 1)[0].rstrip("*")
            for rank in ("superkingdom", "phylum")
        )
        if kingdom in taxa or phylum in taxa:
            excl_contigs.add(row["contig"])
    return excl_contigs


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Detect decontamination on CAT results"
    )
    parser.add_argument(
        "-s", "--summary", dest="summary", help="[genome_prefix].summary.txt", required=True
    )
    parser.add_argument(
        "-n", "--names", dest="names", help="[genome_prefix].contig2classification.official_names.txt", required=False
    )
    parser.add_argument(
        "-i", "--sample-name", dest="sample_name", help="genome prefix", required=False
    )
    args = parser.parse_args()

    res_kingdom = get_contamination(args.summary, "superkingdom")
    res_phylum = get_contamination(args.summary, "phylum")
    with open(args.sample_name+".cont-stats.tsv", "w") as outstats:
        outstats.write("Lineage\t%s\t%s\n" % (res_kingdom[0], res_phylum[0]))
        outstats.write("Contamination\t%.2f%% (%s)\t%.2f%% (%s)\n" % (res_kingdom[2], ",".join(res_kingdom[1]),
                                                                  res_phylum[2], ",".join(res_phylum[1])))
    with open(args.sample_name+".contamination_contigs.txt", "w") as outcontigs:
        if res_kingdom[1] or res_phylum[1]:
            excl_tax = res_kingdom[1]+res_phylum[1]
            excl_contigs = get_contigs(args.names, excl_tax)
            for c in excl_contigs:
                outcontigs.write("%s\n" % c)
