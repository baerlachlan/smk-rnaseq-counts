rule rrna_get:
    output:
        "resources/rdna.fa"
    log:
        "logs/rrna_get/rrna_get.log",
    shell:
        """
        wget -O {output} \
            "https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?tool=portal&save=file&log$=seqview&db=nuccore&report=fasta&id=555853&extrafeat=null&conwithfeat=on&hide-cdd=on&ncbi_phid=CE89B83286F157810000000000B500AC" 2> {log}
        """


rule rrna_index:
    input:
        ref="resources/rdna.fa",
    output:
        multiext(
            "resources/rrna_index/rdna",
            ".1.bt2",
            ".2.bt2",
            ".3.bt2",
            ".4.bt2",
            ".rev.1.bt2",
            ".rev.2.bt2",
        ),
    log:
        "logs/rrna_index/rrna_index.log",
    wrapper:
        "v7.2.0/bio/bowtie2/build"


## bowtie2 is used rather than STAR, as the rDNA reference is ~43 kb and has no introns.
## STAR sizes its search windows for introns, which makes alignment of the many
## non-rRNA reads to such a small reference extremely slow.
## The bowtie2 alignment summary (output.log) reports the proportion of reads aligned
rule rrna_align:
    input:
        unpack(align_inputs),
        idx=multiext(
            "resources/rrna_index/rdna",
            ".1.bt2",
            ".2.bt2",
            ".3.bt2",
            ".4.bt2",
            ".rev.1.bt2",
            ".rev.2.bt2",
        ),
    output:
        aln=temp("results/rrna/bam/{SAMPLE}.unsorted.bam"),
        log="results/rrna/log/{SAMPLE}.log",
    log:
        "logs/rrna_align/{SAMPLE}.log",
    params:
        index="resources/rrna_index/rdna",
        reads=rrna_align_reads,
        extra=config["rrna"]["align"]["extra"],
    conda:
        "../envs/bowtie2.yml"
    shell:
        """
        (bowtie2 --threads {threads} -x {params.index} {params.reads} {params.extra} \
        2> {output.log} | samtools view -b -o {output.aln} -) 2> {log}
        """


rule rrna_align_sort:
    input:
        "results/rrna/bam/{SAMPLE}.unsorted.bam",
    output:
        "results/rrna/bam/{SAMPLE}.bam" if config["align"]["keep_bam"] else temp("results/rrna/bam/{SAMPLE}.bam")
    log:
        "logs/rrna_align_sort/{SAMPLE}.log",
    wrapper:
        "v7.2.0/bio/samtools/sort"


rule rrna_align_index:
    input:
        "results/rrna/bam/{SAMPLE}.bam",
    output:
        "results/rrna/bam/{SAMPLE}.bam.bai",
    log:
        "logs/rrna_align_index/{SAMPLE}.log",
    wrapper:
        "v7.2.0/bio/samtools/index"
