#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process GET_REFERENCE {
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    path "reference.fasta", emit: fasta

    script:
    """
    wget -qO- ${params.ref_url} | gunzip -c > reference.fasta
    """
}

process GET_SRA_DATA {
    publishDir "${params.outdir}/raw", mode: 'copy'

    input:
    val sample_id

    output:
    tuple val(sample_id), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz"), emit: reads

    script:
    """
    fastq-dump --split-files --gzip ${sample_id}
    """
}

process FASTQC_RAW {
    publishDir "${params.outdir}/qc/fastqc_raw", mode: 'copy'

    input:
    tuple val(sample_id), path(fq1), path(fq2)

    output:
    path "*_fastqc.{html,zip}"

    script:
    """
    fastqc -t 2 ${fq1} ${fq2}
    """
}

process TRIM_READS {
    publishDir "${params.outdir}/trimmed", mode: 'copy', pattern: "*.fastq.gz"
    publishDir "${params.outdir}/qc/fastp", mode: 'copy', pattern: "*.{html,json}"

    input:
    tuple val(sample_id), path(fq1), path(fq2)

    output:
    tuple val(sample_id), path("${sample_id}_1.trimmed.fastq.gz"), path("${sample_id}_2.trimmed.fastq.gz"), emit: trimmed_reads
    path "${sample_id}_fastp.html"
    path "${sample_id}_fastp.json"

    script:
    """
    fastp -i ${fq1} -I ${fq2} \
          -o ${sample_id}_1.trimmed.fastq.gz -O ${sample_id}_2.trimmed.fastq.gz \
          -h ${sample_id}_fastp.html -j ${sample_id}_fastp.json \
          --thread ${task.cpus}
    """
}

process INDEX_REFERENCE {
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path fasta

    output:
    tuple path(fasta), path("${fasta}.*"), emit: ref_and_index

    script:
    """
    bwa index ${fasta}
    samtools faidx ${fasta}
    """
}

process MAP_READS {
    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
    tuple path(fasta), path(indexes)
    tuple val(sample_id), path(fq1), path(fq2)

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), emit: sorted_bam

    script:
    """
    bwa mem -t ${task.cpus} ${fasta} ${fq1} ${fq2} | \
    samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam -
    """
}

process INDEX_BAM {
    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path(bam), path("${bam}.bai"), emit: bam_and_bai

    script:
    """
    samtools index ${bam}
    """
}

process COVERAGE {
    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path "${sample_id}_coverage.txt"

    script:
    """
    samtools coverage ${bam} > ${sample_id}_coverage.txt
    """
}

process CALL_VARIANTS {
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple path(fasta), path(indexes)
    tuple val(sample_id), path(bam), path(bai)

    output:
    path "${sample_id}_variants.vcf"

    script:
    """
    bcftools mpileup -Ou -f ${fasta} ${bam} | \
    bcftools call -mv -Ov -o ${sample_id}_variants.vcf
    """
}


workflow {
    // Zainicjowanie kanału wejściowego z nazwą próbki
    sample_ch = Channel.of(params.sample)

    // Przygotowanie surowych danych
    GET_REFERENCE()
    GET_SRA_DATA(sample_ch)

    // Kontrola jakości
    FASTQC_RAW(GET_SRA_DATA.out.reads)
    TRIM_READS(GET_SRA_DATA.out.reads)

    // Mapowanie
    INDEX_REFERENCE(GET_REFERENCE.out.fasta)
    MAP_READS(INDEX_REFERENCE.out.ref_and_index, TRIM_READS.out.trimmed_reads)
    INDEX_BAM(MAP_READS.out.sorted_bam)

    // Pokrycie i warianty
    COVERAGE(INDEX_BAM.out.bam_and_bai)
    CALL_VARIANTS(INDEX_REFERENCE.out.ref_and_index, INDEX_BAM.out.bam_and_bai)
}
