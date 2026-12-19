"""Fetch KEGG pathway links for a list of NCBI Gene ids (human, 'hsa').

    python scripts/00_fetch_kegg_links.py 1612 2100 5292 > kegg_check.tsv

STATUS: NOT run from the cloud workspace where this project was analysed (its network blocked rest.kegg.jp).
The saved table data/retrieved/kegg_gene_pathway_links.tsv was instead obtained by opening this same REST URL
in a web browser on 2026-12-07 (https://rest.kegg.jp/link/pathway/hsa:<geneid>+hsa:<geneid>...).
Run this script on your own machine to confirm that it reproduces the saved table; the response format
(two tab-separated columns, 'hsa:1612  path:hsa04140') is KEGG's documented one.
KEGG's answer lists only genes that have at least one pathway; a gene absent from it has none.
Output has the same two columns as the saved table.
"""
import sys, urllib.request
from collections import defaultdict


def main(gene_ids):
    url = "https://rest.kegg.jp/link/pathway/" + "+".join(f"hsa:{g}" for g in gene_ids)
    with urllib.request.urlopen(url, timeout=60) as r:
        text = r.read().decode()
    links = defaultdict(list)
    for line in text.strip().splitlines():
        gene, path = line.split("\t")
        links[gene.split(":")[1]].append(path.split(":hsa")[1])       # 'path:hsa04140' -> '04140'
    print("geneid\tkegg_pathway_ids")
    for g in gene_ids:
        print(f"{g}\t{' '.join(sorted(links.get(str(g), [])))}")


if __name__ == "__main__":
    main(sys.argv[1:])
