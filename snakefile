import os

configfile: "config.yaml"

SAMPLES = config["samples"]
REF_ID = config["reference"]["id"]

# Reguła końcowa (Target rule) - definiuje, co chcemy ostatecznie uzyskać
rule all:
    input:
        expand("results/qc/fastqc_raw/{sample}_1_fastqc.html", sample=SAMPLES),
        expand("results/qc/fastp/{sample}_fastp.html", sample=SAMPLES),
        expand("results/mapping/{sample}.sorted.bam.bai", sample=SAMPLES),
        expand("results/coverage/{sample}_coverage.txt", sample=SAMPLES),
        expand("results/variants/{sample}_variants.vcf", sample=SAMPLES)

# 1. Pobranie referencji z Ensembl za pomocą sh (wget/curl)
rule get_reference:
    output:
        fasta="data/reference/reference.fasta"
    params:
        url=config["reference"]["ensembl_url"]
    conda:
        "envs/environment.yaml"
    shell:
        """
        wget -qO- {params.url} | gunzip -c > {output.fasta}
        """

# 2. Pobranie danych SRA
rule get_sra_data:
    output:
        fq1="data/raw/{sample}_1.fastq.gz",
        fq2="data/raw/{sample}_2.fastq.gz"
    conda:
        "envs/environment.yaml"
    shell:
        """
        fastq-dump --split-files --gzip --outdir data/raw {wildcards.sample}
        """

# 3. Kontrola jakości surowych odczytów (FastQC)
rule fastqc_raw:
    input:
        fq1="data/raw/{sample}_1.fastq.gz",
        fq2="data/raw/{sample}_2.fastq.gz"
    output:
        html1="results/qc/fastqc_raw/{sample}_1_fastqc.html",
        zip1="results/qc/fastqc_raw/{sample}_1_fastqc.zip",
        html2="results/qc/fastqc_raw/{sample}_2_fastqc.html",
        zip2="results/qc/fastqc_raw/{sample}_2_fastqc.zip"
    conda:
        "envs/environment.yaml"
    shell:
        """
        fastqc -o results/qc/fastqc_raw -t 2 {input.fq1} {input.fq2}
        """

# 4. Przycinanie adapterów i filtrowanie jakości (fastp)
rule trim_reads:
    input:
        fq1="data/raw/{sample}_1.fastq.gz",
        fq2="data/raw/{sample}_2.fastq.gz"
    output:
        fq1="data/trimmed/{sample}_1.trimmed.fastq.gz",
        fq2="data/trimmed/{sample}_2.trimmed.fastq.gz",
        html="results/qc/fastp/{sample}_fastp.html",
        json="results/qc/fastp/{sample}_fastp.json"
    threads: config["threads"]["trimming"]
    conda:
        "envs/environment.yaml"
    shell:
        """
        fastp -i {input.fq1} -I {input.fq2} \
              -o {output.fq1} -O {output.fq2} \
              -h {output.html} -j {output.json} \
              --thread {threads}
        """

# 5. Przygotowanie referencji (Indeksowanie dla BWA i Samtools)
rule index_reference:
    input:
        fasta="data/reference/reference.fasta"
    output:
        idx=multiext("data/reference/reference.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa", ".fai")
    conda:
        "envs/environment.yaml"
    shell:
        """
        bwa index {input.fasta}
        samtools faidx {input.fasta}
        """

# 6. Mapowanie do referencji i sortowanie (BWA mem + Samtools sort)
rule map_reads:
    input:
        fasta="data/reference/reference.fasta",
        idx=rules.index_reference.output.idx,
        fq1="data/trimmed/{sample}_1.trimmed.fastq.gz",
        fq2="data/trimmed/{sample}_2.trimmed.fastq.gz"
    output:
        bam="results/mapping/{sample}.sorted.bam"
    threads: config["threads"]["mapping"]
    conda:
        "envs/environment.yaml"
    shell:
        """
        bwa mem -t {threads} {input.fasta} {input.fq1} {input.fq2} | \
        samtools sort -@ {threads} -o {output.bam} -
        """

# 7. Indeksowanie pliku BAM
rule index_bam:
    input:
        bam="results/mapping/{sample}.sorted.bam"
    output:
        bai="results/mapping/{sample}.sorted.bam.bai"
    conda:
        "envs/environment.yaml"
    shell:
        """
        samtools index {input.bam}
        """

# 8. Ocena pokrycia genomu
rule coverage:
    input:
        bam="results/mapping/{sample}.sorted.bam",
        bai="results/mapping/{sample}.sorted.bam.bai"
    output:
        cov="results/coverage/{sample}_coverage.txt"
    conda:
        "envs/environment.yaml"
    shell:
        """
        samtools coverage {input.bam} > {output.cov}
        """

# 9. Identyfikacja wariantów (Bcftools mpileup & call)
rule call_variants:
    input:
        fasta="data/reference/reference.fasta",
        bam="results/mapping/{sample}.sorted.bam",
        bai="results/mapping/{sample}.sorted.bam.bai"
    output:
        vcf="results/variants/{sample}_variants.vcf"
    conda:
        "envs/environment.yaml"
    shell:
        """
        bcftools mpileup -Ou -f {input.fasta} {input.bam} | \
        bcftools call -mv -Ov -o {output.vcf}
        """
