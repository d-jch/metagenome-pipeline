#!/usr/bin/env python3
"""Convert Kraken2 report format to KronaTools text input format."""
import sys

HOST_TAXIDS = {'9606', '9605'}

def parse_kraken_report(report_path):
    """Parse kraken2 report and yield (reads, lineage_list) tuples, skipping host."""
    lineage = []
    skip_until_depth = None  # skip subtree below this depth
    with open(report_path) as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 6:
                continue
            pct, reads_clade, reads_direct, rank, taxid, name = parts[:6]
            reads_direct = int(reads_direct)
            name = name.strip()
            taxid = taxid.strip()
            rank = rank.strip()

            # Determine indent depth from leading spaces in name field
            depth = (len(parts[5]) - len(parts[5].lstrip())) // 2

            # Exit skip mode when we've moved back up the tree
            if skip_until_depth is not None and depth <= skip_until_depth:
                skip_until_depth = None

            # Enter skip mode for host taxids
            if taxid in HOST_TAXIDS:
                skip_until_depth = depth
                lineage = lineage[:depth]
                continue

            if skip_until_depth is not None:
                continue

            lineage = lineage[:depth]
            if name not in ('unclassified', 'root'):
                lineage.append(name)

            if reads_direct > 0 and lineage:
                yield reads_direct, list(lineage)


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} kraken2.report output_krona.tsv")
        sys.exit(1)

    report_path = sys.argv[1]
    output_path = sys.argv[2]

    with open(output_path, 'w') as out:
        for reads, lineage in parse_kraken_report(report_path):
            out.write(f"{reads}\t" + "\t".join(lineage) + "\n")

    print(f"Wrote Krona input to {output_path}")


if __name__ == '__main__':
    main()
