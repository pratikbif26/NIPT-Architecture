#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// --- Parameters ---
params.input_fastq    = "${projectDir}/data/fastq/*.fq.gz"
params.genome_fasta   = "${projectDir}/data/reference/GRCh37.fa"
params.outdir         = "results"
params.summary_dir    = "${params.outdir}/Summary_Reports"
params.paired_end     = false
params.min_reads      = 1000000
params.max_samples    = 0 

workflow {
    raw_input_ch = Channel.fromPath(params.input_fastq, checkIfExists: true)
        .map { file -> tuple(file.simpleName, file) }

    input_ch = params.max_samples > 0 ? raw_input_ch.take(params.max_samples) : raw_input_ch
    genome_ch = Channel.fromPath("${params.genome_fasta}*", checkIfExists: true).collect()

    // --- Phase 1: Quality Control and Alignment ---
    FASTQC(input_ch)
    TRIM_OUT   = TRIMMING(FASTQC.out.reads_for_trimming)
    ALIGN_OUT  = ALIGNMENT(TRIM_OUT.trimmed_fastq, genome_ch)
    FILTER_OUT = FILTERING(ALIGN_OUT.aligned_sam)

    // --- Early Phase 2: Quality Gate ---
    GATE_OUT   = QUALITY_GATE(FILTER_OUT.filtered_bams)

    // Samples failing the read gate are dropped; analyze.nf re-applies the gate and writes the no-call report
    GATE_OUT.gated.filter { id, bam, bai, g -> g.text.split('\t')[4].trim() == 'PASS' }
        .map { id, bam, bai, g -> tuple(id, bam, bai) }
}

// --- Process Definitions ---
process FASTQC {
    tag "QC: $sample_id"
    publishDir "${params.summary_dir}/1_QC", mode: 'copy', pattern: "*.{html,zip}"
    input: tuple val(sample_id), path(reads)
    output: tuple val(sample_id), path(reads), emit: reads_for_trimming
    script: "fastqc $reads -t ${task.cpus ?: 1}"
    stub:
    """
    true
    """
}

process TRIMMING {
    tag "Trim: $sample_id"
    publishDir "${params.summary_dir}/1_QC", mode: 'copy', pattern: "*.{json,html}"
    input: tuple val(sample_id), path(reads)
    output:
    tuple val(sample_id), path("${sample_id}_R1.trimmed.fastq.gz"), emit: trimmed_fastq
    tuple val(sample_id), path("${sample_id}.json"),                emit: fastp_json
    tuple val(sample_id), path("${sample_id}.html"),                emit: fastp_html
    script:
    """
    fastp -i ${reads} -o ${sample_id}_R1.trimmed.fastq.gz \\
          --length_required 35 --thread ${task.cpus ?: 1} \\
          -j ${sample_id}.json -h ${sample_id}.html
    """
    stub:
    """
    touch ${sample_id}_R1.trimmed.fastq.gz ${sample_id}.json ${sample_id}.html
    """
}

process ALIGNMENT {
    tag "Align: $sample_id"
    input:
    tuple val(sample_id), path(trimmed_read)
    path genome_files
    output: tuple val(sample_id), path("${sample_id}.sam"), emit: aligned_sam
    script:
    def genome = genome_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    """
    bwa mem -t ${task.cpus ?: 1} -K 10000000 ${genome} ${trimmed_read} > ${sample_id}.sam
    """
    stub:
    """
    touch ${sample_id}.sam
    """
}

process FILTERING {
    tag "Filter: $sample_id"
    publishDir "${params.summary_dir}/2_Alignment", mode: 'copy'
    input: tuple val(sample_id), path(raw_sam)
    output:
    tuple val(sample_id), path("${sample_id}_final.bam"), path("${sample_id}_final.bam.bai"), emit: filtered_bams
    tuple val(sample_id), path("${sample_id}_alignment_metrics.json"),                         emit: alignment_metrics
    script:
    """
    TOTAL_READS=\$(samtools view -c ${raw_sam})
    MAPPED_READS=\$(samtools view -c -F 4 ${raw_sam})

    # MAPQ>=30, drop unmapped/secondary/supplementary, then remove duplicates (single-end: no fixmate needed)
    samtools view -b -q 30 -F 0x904 ${raw_sam} | samtools sort -o sorted.bam -
    samtools markdup -r sorted.bam ${sample_id}_final.bam
    samtools index ${sample_id}_final.bam
    FINAL_READS=\$(samtools view -c ${sample_id}_final.bam)

    python3 -c "
import json
total  = int('\$TOTAL_READS')
mapped = int('\$MAPPED_READS')
final  = int('\$FINAL_READS')
rate   = round((mapped/total)*100, 4) if total else 0.0
raw_m  = round(total/1000000, 4)
json.dump({
    'sample_id':        '${sample_id}',
    'total_reads':      total,
    'mapped_reads':     mapped,
    'final_reads':      final,
    'mapping_rate_pct': rate,
    'rawdata_millions': raw_m
}, open('${sample_id}_alignment_metrics.json', 'w'))
"
    """
    stub:
    """
    touch ${sample_id}_final.bam ${sample_id}_final.bam.bai
    echo '{"sample_id": "${sample_id}", "total_reads": 0}' > ${sample_id}_alignment_metrics.json
    """
}

process QUALITY_GATE {
    tag "Gate: $sample_id"
    publishDir "${params.summary_dir}/2_Alignment", mode: 'copy', pattern: "*_gate_log.txt"
    input: tuple val(sample_id), path(bam), path(bai)
    output:
    tuple val(sample_id), path(bam), path(bai), path("${sample_id}_read_gate.tsv"), emit: gated
    path "${sample_id}_gate_log.txt", emit: log
    script:
    """
    READ_COUNT=\$(samtools view -c $bam)
    STATUS="PASS"
    if [ "\$READ_COUNT" -lt "${params.min_reads}" ]; then STATUS="FAIL"; fi
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "${sample_id}" read_count "\$READ_COUNT" "${params.min_reads}" "\$STATUS" > ${sample_id}_read_gate.tsv
    {
      echo "--- NIPT Quality Gate Report ---"
      echo "Sample ID: ${sample_id}"
      echo "Read Count (post MAPQ/dup filter): \$READ_COUNT"
      echo "Threshold Required: ${params.min_reads}"
      echo "Final Decision: \$STATUS"
      echo "Timestamp: \$(date)"
    } > ${sample_id}_gate_log.txt
    """
    stub:
    """
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "${sample_id}" read_count 2000000 "${params.min_reads}" PASS > ${sample_id}_read_gate.tsv
    echo "stub gate" > ${sample_id}_gate_log.txt
    """
}
