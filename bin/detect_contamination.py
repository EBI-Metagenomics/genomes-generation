#!/usr/bin/env python3
"""
Detect contamination in a bin from CAT_pack contig classification results.

Inputs (CAT_pack 6, also works with CAT 5):
  --summary  output of `CAT_pack summarise -i <names> -c <bin.fa>`
  --names    output of `CAT_pack add_names --only_official` on contig2classification.txt

Outputs:
  <sample>.cont-stats.tsv             main lineage and contamination % at top rank and phylum
  <sample>.contamination_contigs.txt  contigs assigned to a contaminating taxon (can be empty)

Columns are looked up by header name, not position. The script exits with an error
if the files do not look as expected, so a CAT format change cannot silently turn
into "no contamination".
"""

import argparse
import re
import sys

# NCBI renamed the top rank from "superkingdom" to "domain" in 2025
TOP_RANKS = ("superkingdom", "domain")
UNCLASSIFIED = {"not classified", "no support", "na", ""}


def fail(message):
    sys.exit(f"ERROR detect_contamination.py: {message}")


def read_header(line, path, required):
    columns = [c.strip() for c in line.lstrip("#").rstrip("\n").split("\t")]
    missing = [c for c in required if c not in columns]
    if missing:
        fail(f"{path}: header is missing column(s) {missing}, found {columns}")
    return {name: i for i, name in enumerate(columns)}


def parse_summary(path):
    """Return total bp and {rank: [(taxon, positions), ...]} in file order."""
    total_bp = None
    header = None
    ranks = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith("#"):
                if total_bp is None:
                    match = re.search(r"representing\s+([\d,]+)\s+positions", line)
                    if match:
                        total_bp = int(match.group(1).replace(",", ""))
                if "\trank" in line or line.lstrip("# ").startswith("rank\t"):
                    header = read_header(line, path, ["rank", "clade", "number of positions"])
                continue
            if header is None:
                fail(f"{path}: data line before the '# rank ...' header")
            cols = line.rstrip("\n").split("\t")
            ranks.setdefault(cols[header["rank"]], []).append(
                (cols[header["clade"]], int(cols[header["number of positions"]].replace(",", "")))
            )
    if total_bp is None:
        fail(f"{path}: could not find 'representing <N> positions' line")
    if total_bp == 0:
        fail(f"{path}: total number of positions is 0")
    if ranks and not any(r in ranks for r in TOP_RANKS):
        fail(f"{path}: none of the ranks {TOP_RANKS} found, ranks present: {sorted(ranks)}")
    return total_bp, ranks


def get_contamination(total_bp, rows):
    """The largest classified clade is the main lineage, the rest are contamination."""
    main_tax = "Not classified"
    cont_tax = []
    total_cont = 0
    for taxon, positions in rows:
        if taxon.lower() in UNCLASSIFIED:
            continue
        if main_tax == "Not classified":
            main_tax = taxon
        else:
            cont_tax.append(taxon)
            total_cont += positions
    return main_tax, cont_tax, total_cont / total_bp * 100


def get_contigs(path, top_rank, taxa):
    """Contigs whose top-rank or phylum assignment is one of `taxa`."""
    excl_contigs = set()
    header = None
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith("#"):
                header = read_header(line, path, ["contig", top_rank, "phylum"])
                continue
            if header is None:
                fail(f"{path}: data line before the '# contig ...' header")
            cols = line.rstrip("\n").split("\t")
            for rank in (top_rank, "phylum"):
                i = header[rank]
                # unclassified contigs have fewer columns
                if i < len(cols) and cols[i].split(":")[0].strip() in taxa:
                    excl_contigs.add(cols[header["contig"]])
                    break
    return excl_contigs


def main():
    parser = argparse.ArgumentParser(description="Detect contamination from CAT_pack results")
    parser.add_argument("-s", "--summary", required=True, help="CAT_pack summarise output")
    parser.add_argument("-n", "--names", required=True, help="CAT_pack add_names --only_official output")
    parser.add_argument("-i", "--sample-name", dest="sample_name", required=True, help="output prefix")
    args = parser.parse_args()

    total_bp, ranks = parse_summary(args.summary)
    top_rank = next((r for r in TOP_RANKS if r in ranks), TOP_RANKS[0])

    res_top = get_contamination(total_bp, ranks.get(top_rank, []))
    res_phylum = get_contamination(total_bp, ranks.get("phylum", []))

    with open(f"{args.sample_name}.cont-stats.tsv", "w") as out:
        out.write(f"Lineage\t{res_top[0]}\t{res_phylum[0]}\n")
        out.write(
            "Contamination\t%.2f%% (%s)\t%.2f%% (%s)\n"
            % (res_top[2], ",".join(res_top[1]), res_phylum[2], ",".join(res_phylum[1]))
        )

    with open(f"{args.sample_name}.contamination_contigs.txt", "w") as out:
        excl_tax = set(res_top[1] + res_phylum[1])
        if excl_tax:
            for contig in sorted(get_contigs(args.names, top_rank, excl_tax)):
                out.write(f"{contig}\n")


if __name__ == "__main__":
    main()
