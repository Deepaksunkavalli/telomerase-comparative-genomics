rule align_and_tree:
    input:
        "results/tables/tert_orthologs.tsv"
    output:
        msa="results/alignments/TERT_all.mafft.faa",
        tree="results/phylogeny/TERT.tree"
    shell:
        r"""
        mkdir -p results/alignments results/phylogeny
        cat data/proteins/TERT/*_TERT.faa > results/alignments/TERT_all.faa
        mafft --auto results/alignments/TERT_all.faa > {output.msa}
        FastTree {output.msa} > {output.tree}
        """