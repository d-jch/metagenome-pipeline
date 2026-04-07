#!/usr/bin/env python3
"""
generate_report.py — Parse fastp JSON + Bracken TSV, render HTML report.

Usage:
    python3 generate_report.py \
        --sample     SAMPLE_ID \
        --fastp-json 01_qc/SAMPLE_fastp.json \
        --bracken-s  03_bracken/SAMPLE_bracken_S.tsv \
        --bracken-g  03_bracken/SAMPLE_bracken_G.tsv \
        --krona-html 04_krona/SAMPLE_krona.html \
        --output     report/SAMPLE_report.html
"""
import argparse
import csv
import json
import os
from datetime import datetime
from pathlib import Path

from jinja2 import Environment, FileSystemLoader

SCRIPT_DIR = Path(__file__).parent
DATA_DIR   = SCRIPT_DIR.parent / 'data'

# Taxids to exclude from identification tables (host: Homo sapiens sp. + Homo genus)
HOST_TAXIDS = {'9606', '9605'}

# Kraken2 report clade-name → organism type label
CLADE_TYPE_MAP = {
    'bacteria':      'Bacteria',
    'archaea':       'Archaea',
    'viruses':       'Viruses',
    'eukaryota':     'Eukaryota',
    'fungi':         'Fungi',
    'metazoa':       'Metazoa',
    'viridiplantae': 'Eukaryota',
    'alveolata':     'Protozoa',
    'amoebozoa':     'Protozoa',
    'metamonada':    'Protozoa',
    'discoba':       'Protozoa',
}

TYPE_CLASSES = {
    'Bacteria':  'bacteria',
    'Viruses':   'virus',
    'Fungi':     'fungi',
    'Archaea':   'bacteria',
    'Eukaryota': 'fungi',
    'Protozoa':  'fungi',
    'Metazoa':   'fungi',
}


def load_chinese_names(tsv_path: Path) -> dict[str, str]:
    """Load taxid → Chinese name mapping from data/chinese_names.tsv."""
    mapping: dict[str, str] = {}
    if not tsv_path.exists():
        return mapping
    with open(tsv_path, newline='') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t', 1)
            if len(parts) == 2:
                mapping[parts[0].strip()] = parts[1].strip()
    return mapping


# ── Helpers ───────────────────────────────────────────────────────────────────

def fmt_reads(n: int) -> str:
    if n >= 1_000_000:
        return f"{n/1_000_000:.2f}M"
    if n >= 1_000:
        return f"{n/1_000:.1f}K"
    return str(n)


def fmt_bases(n: int) -> str:
    if n >= 1_000_000_000:
        return f"{n/1_000_000_000:.2f}Gb"
    if n >= 1_000_000:
        return f"{n/1_000_000:.2f}Mb"
    if n >= 1_000:
        return f"{n/1_000:.1f}Kb"
    return str(n)


# ── Parsers ───────────────────────────────────────────────────────────────────

def parse_fastp(json_path: str) -> dict:
    with open(json_path) as f:
        d = json.load(f)
    before = d['summary']['before_filtering']
    after  = d['summary']['after_filtering']
    return {
        'read_length':   before.get('read1_mean_length', 150),
        'raw_reads':     fmt_reads(before['total_reads']),
        'raw_bases':     fmt_bases(before['total_bases']),
        'gc':            f"{before['gc_content']*100:.1f}%",
        'q20':           f"{before['q20_rate']*100:.1f}%",
        'q30':           f"{before['q30_rate']*100:.1f}%",
        'clean_reads':   fmt_reads(after['total_reads']),
        'clean_bases':   fmt_bases(after['total_bases']),
    }


def build_taxid_type_map(kraken_report_path: str) -> dict[str, str]:
    """Build {taxid: type_label} from Kraken2 report using depth-stack."""
    taxid_type: dict[str, str] = {}
    if not kraken_report_path or not os.path.exists(kraken_report_path):
        return taxid_type
    stack: list[tuple[int, str]] = []
    with open(kraken_report_path) as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 6:
                continue
            taxid = parts[4].strip()
            name_field = parts[5]
            name = name_field.strip()
            depth = (len(name_field) - len(name_field.lstrip())) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            label = CLADE_TYPE_MAP.get(name.lower())
            if label:
                stack.append((depth, label))
            taxid_type[taxid] = stack[-1][1] if stack else 'Unknown'
    return taxid_type


def parse_bracken(tsv_path: str, taxid_type: dict, cn_names: dict) -> tuple[list[dict], int]:
    """Parse Bracken TSV, skip host taxids, return (rows, host_read_pairs).

    Abundance uses fraction_total_reads directly (no re-normalisation).
    host_read_pairs is new_est_reads for taxid 9606 (0 if absent).
    """
    if not os.path.exists(tsv_path):
        return [], 0

    required = {
        'name', 'taxonomy_id', 'kraken_assigned_reads',
        'new_est_reads', 'fraction_total_reads',
    }
    rows_raw = []
    host_reads = 0
    with open(tsv_path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not required.issubset(set(reader.fieldnames or [])):
            return [], 0
        for row in reader:
            taxid = str(int(float(row['taxonomy_id'])))
            if taxid in HOST_TAXIDS:
                host_reads += int(float(row['new_est_reads']))
                continue
            rows_raw.append((float(row['fraction_total_reads']), taxid, row))

    rows_raw.sort(reverse=True)

    rows = []
    for frac, taxid, row in rows_raw:
        pct = frac * 100
        org_type = taxid_type.get(taxid, 'Bacteria')
        if org_type in ('Unknown', ''):
            org_type = 'Bacteria'
        rows.append({
            'name':         row['name'],
            'name_cn':      cn_names.get(taxid, ''),
            'type':         org_type,
            'type_class':   TYPE_CLASSES.get(org_type, 'bacteria'),
            'real_reads':   f"{int(row['kraken_assigned_reads']):,}",
            'est_reads':    f"{int(float(row['new_est_reads'])):,}",
            'abundance':    f"{pct:.2f}%",
            'abundance_pct': min(pct, 100),
        })
    return rows, host_reads


def build_classification(species_rows: list[dict]) -> dict:
    counts = {'Bacteria': 0, 'Viruses': 0, 'Fungi': 0,
              'Archaea': 0, 'Protozoa': 0, 'Metazoa': 0}
    for r in species_rows:
        counts[r['type']] = counts.get(r['type'], 0) + 1
    return {
        'total_species': len(species_rows),
        'bacteria':  counts['Bacteria'],
        'viruses':   counts['Viruses'],
        'fungi':     counts['Fungi'],
        'archaea':   counts['Archaea'],
        'protozoa':  counts['Protozoa'],
        'metazoa':   counts['Metazoa'],
    }


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='Generate metagenome HTML report')
    parser.add_argument('--sample',       required=True)
    parser.add_argument('--fastp-json',   required=True)
    parser.add_argument('--bracken-s',    required=True, help='Bracken species TSV')
    parser.add_argument('--bracken-g',    required=True, help='Bracken genus TSV')
    parser.add_argument('--krona-html',   required=True)
    parser.add_argument('--kraken-report', default='',  help='Kraken2 report (for type inference)')
    parser.add_argument('--output',       required=True)
    args = parser.parse_args()

    fastp = parse_fastp(args.fastp_json)
    taxid_type = build_taxid_type_map(args.kraken_report)
    cn_names   = load_chinese_names(DATA_DIR / 'chinese_names.tsv')
    species_rows, host_reads = parse_bracken(args.bracken_s, taxid_type, cn_names)
    genus_rows, _            = parse_bracken(args.bracken_g, taxid_type, cn_names)
    fastp['host_reads'] = fmt_reads(host_reads)
    classification = build_classification(species_rows)

    krona_html = Path(args.krona_html).read_text(encoding='utf-8') \
        if os.path.exists(args.krona_html) \
        else '<p style="padding:20px;color:#888">Krona chart not available</p>'

    env = Environment(loader=FileSystemLoader(str(SCRIPT_DIR)), autoescape=False)
    html = env.get_template('template.html').render(
        sample_id=args.sample,
        generated_at=datetime.now().strftime('%Y-%m-%d %H:%M'),
        qc=fastp,
        classification=classification,
        species_rows=species_rows,
        genus_rows=genus_rows,
        krona_html=krona_html,
    )

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(html, encoding='utf-8')
    print(f"Report written: {args.output}")
    print(f"  Species (non-host): {classification['total_species']}")


if __name__ == '__main__':
    main()
