rule motifs:
    input:
        "results/tables/tert_orthologs.tsv"
    output:
        "results/motifs/meme_out/meme.html"
    shell:
        """
        mkdir -p results/motifs
        cat data/promoters/*_TERT_promoter_2kb.fa > results/motifs/promoters_all.fa
        meme results/motifs/promoters_all.fa -dna -oc results/motifs/meme_out -nmotifs 10
        """