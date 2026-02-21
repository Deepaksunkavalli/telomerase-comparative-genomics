#!/usr/bin/env python
import argparse, os
import pandas as pd
import requests

BASE = "https://rest.ensembl.org"

def get_json(url):
    r = requests.get(url, headers={"Content-Type":"application/json"})
    if not r.ok:
        raise RuntimeError(f"{r.status_code} {r.text}")
    return r.json()

def get_gene_info(species, symbol):
    return get_json(f"{BASE}/lookup/symbol/{species}/{symbol}?expand=1")

def get_gene_info_by_id(gene_id):
    return get_json(f"{BASE}/lookup/id/{gene_id}?expand=1")

def get_ortholog_gene_id(human_gene_id, target_species):
    target_species = target_species.replace("_female","")
    url = f"{BASE}/homology/id/{human_gene_id}?target_species={target_species}&type=orthologues"
    data = get_json(url)
    items = data.get("data", [])
    if not items:
        raise RuntimeError("No homology data")
    homs = items[0].get("homologies", [])
    best = None
    for h in homs:
        tgt = h.get("target", {})
        if tgt.get("species") != target_species:
            continue
        if h.get("type") == "ortholog_one2one":
            best = h
            break
        if best is None:
            best = h
    if best is None:
        raise RuntimeError(f"No ortholog in {target_species}")
    return best["target"]["id"]

def longest_translation(gene):
    best_id, best_len = None, 0
    for tx in gene.get("Transcript", []):
        tr = tx.get("Translation")
        if not tr:
            continue
        L = tr.get("length", 0)
        if L > best_len:
            best_len = L
            best_id = tr["id"]
    if not best_id:
        raise RuntimeError("No translation found")
    return best_id, best_len

def fetch_fasta_id(ensembl_id):
    url = f"{BASE}/sequence/id/{ensembl_id}?content-type=text/x-fasta"
    r = requests.get(url)
    if not r.ok:
        raise RuntimeError(f"sequence/id failed: {r.status_code} {r.text}")
    return r.text

def fetch_region_fasta(species, region):
    url = f"{BASE}/sequence/region/{species}/{region}?content-type=text/x-fasta"
    r = requests.get(url)
    if not r.ok:
        raise RuntimeError(f"sequence/region failed: {r.status_code} {r.text}")
    return r.text

def promoter_region(gene, prom_len=2000):
    seq_region = gene["seq_region_name"]
    strand = gene["strand"]
    start = gene["start"]
    end = gene["end"]
    if strand == 1:
        prom_end = start - 1
        prom_start = max(1, prom_end - prom_len + 1)
    else:
        prom_start = end + 1
        prom_end = prom_start + prom_len - 1
    region = f"{seq_region}:{prom_start}..{prom_end}:{strand}"
    return region, seq_region, prom_start, prom_end, strand

def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)

def append_table(path, row):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    exists = os.path.exists(path)
    with open(path, "a") as f:
        if not exists:
            f.write("species\tprotein_id\tlength\tsource_method\tnotes\n")
        f.write(row + "\n")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species_table", required=True)
    ap.add_argument("--symbol", default="TERT")
    ap.add_argument("--promoter_len", type=int, default=2000)
    args = ap.parse_args()

    tab = pd.read_csv(args.species_table, sep="\t")
    human = get_gene_info("homo_sapiens", args.symbol)

    out_table = "results/tables/tert_orthologs.tsv"
    if os.path.exists(out_table):
        os.remove(out_table)

    for _, row in tab.iterrows():
        sp = row["ensembl_species"]
        if sp == "homo_sapiens":
            gene = human
            method = "Ensembl_symbol"
        else:
            gene = get_gene_info(sp, args.symbol)
            method = "Ensembl_symbol"

        tr_id, tr_len = longest_translation(gene)
        prot_fa = fetch_fasta_id(tr_id)
        write(f"data/proteins/TERT/{sp}_TERT.faa", prot_fa)

        region, chrom, ps, pe, strand = promoter_region(gene, args.promoter_len)
        prom_fa = fetch_region_fasta(sp, region)
        write(f"data/promoters/{sp}_TERT_promoter_2kb.fa", prom_fa)

        bed_start0 = ps - 1
        bed_strand = "+" if strand == 1 else "-"
        write(
            f"data/promoters/{sp}_TERT_promoter_2kb.bed",
            f"{chrom}\t{bed_start0}\t{pe}\t{sp}_TERT\t0\t{bed_strand}\n"
        )

        append_table(out_table, f"{sp}\t{tr_id}\t{tr_len}\t{method}\tOK")

if __name__ == "__main__":
    main()