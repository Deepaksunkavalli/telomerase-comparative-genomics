rule download_ensembl_tert:
    input:
        "config/species.tsv"
    output:
        "results/tables/tert_orthologs.tsv"
    shell:
        """
        python workflow/scripts/download_ensembl_tert.py \
            --species_table config/species.tsv \
            --symbol TERT \
            --promoter_len 2000
        """