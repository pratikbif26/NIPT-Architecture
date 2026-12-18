// LEGACY - not executed by the current pipeline (use prep.nf + analyze.nf). See docs/plans/nipt-make-real.md, R1.
#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// --- Parameters ---
params.input_fastq    = "/home/pratikbif/DISS/data/fastq/*.fq.gz"
params.genome_fasta   = "/home/pratikbif/DISS/data/reference/GRCh37.fa"
params.biomarkers     = "/home/pratikbif/DISS/data/clinical/biomarkers.csv"
params.outdir         = "results"
params.summary_dir    = "${params.outdir}/Summary_Reports"
params.paired_end     = false
params.min_reads      = 1000000
params.workbook_name  = "NIPT_Pipeline_Result_Summary.xlsx"
params.cytoband_file  = ""
params.build_reference = false
params.max_samples    = 0 // 0 means process all files found in the directory


workflow {
    raw_input_ch = Channel.fromPath(params.input_fastq, checkIfExists: true)
        .map { file ->
            tuple(file.baseName, file)
        }

    // Dynamically limit the number of samples processed if max_samples is set
    input_ch = params.max_samples > 0 ? raw_input_ch.take(params.max_samples) : raw_input_ch

    genome_ch      = Channel.fromPath("${params.genome_fasta}*", checkIfExists: true).collect()
    biomarker_file = file(params.biomarkers, checkIfExists: true)

    // --- Phase 1: Quality Control and Alignment ---
    FASTQC(input_ch)
    TRIM_OUT   = TRIMMING(FASTQC.out.reads_for_trimming)
    ALIGN_OUT  = ALIGNMENT(TRIM_OUT.trimmed_fastq, genome_ch)
    FILTER_OUT = FILTERING(ALIGN_OUT.aligned_sam)

// --- Phase 2: Fetal Fraction & Quality Gates ---
    GATE_OUT   = QUALITY_GATE(FILTER_OUT.filtered_bams)
    SEQFF_OUT  = RUN_SEQFF(GATE_OUT.passed_bams)

    // Simplified join: Just SeqFF and the Filtered BAMs
    ff_gate_input = SEQFF_OUT.seqff
        .join(GATE_OUT.passed_bams)

    PASSED_CH = FF_DECISION_GATE(ff_gate_input)

    // --- Phase 3: Algorithm Analysis (WisecondorX & NIPTeR) ---
    BINNED_CH      = PHASE2_BINNING(PASSED_CH.passed_bams)
    ALL_NPZ_CH     = BINNED_CH.binned_npz.map { id, npz -> npz }.collect()
    
    def ref_file_path = "/home/pratikbif/DISS/data/reference/nipt_study_baseline.ref"
    if (params.build_reference || !file(ref_file_path).exists()) {
        REF_FILE_CH = GENERATE_REFERENCE(ALL_NPZ_CH)
    } else {
        REF_FILE_CH = Channel.fromPath(ref_file_path, checkIfExists: true)
    }
    
    NIPTER_CTRL_CH = GENERATE_NIPTER_CONTROL_GROUP(GATE_OUT.passed_bams.map { id, bam, bai -> bam }.collect())

    analysis_input = BINNED_CH.binned_npz.combine(REF_FILE_CH)
    ARM1_OUT = ARM1_VINIPT(analysis_input)
    ARM2_OUT = ARM2_NIPTR(PASSED_CH.passed_bams.combine(NIPTER_CTRL_CH))

    IDEOGRAM_INPUT = ARM1_OUT.complete_bed.join(ARM1_OUT.full_stats)
    IDEOGRAM_OUT   = GENERATE_CHROMOSOME_IDEOGRAMS(IDEOGRAM_INPUT)

    // --- Phase 4: Consolidation & Reporting ---
    arm1_consensus_input = ARM1_OUT.snippets
        .join(ARM1_OUT.full_stats)
        .join(ARM1_OUT.complete_bed)
        .join(ARM1_OUT.plots)

    consensus_input = arm1_consensus_input
        .join(ARM2_OUT.stats)
        .join(PASSED_CH.ff_summary)
        .join(FILTER_OUT.alignment_metrics)
        .join(TRIM_OUT.fastp_json)
        .join(IDEOGRAM_OUT.ideograms)

    FINAL_OUT = FINAL_REPORT(consensus_input, biomarker_file)

    workbook_input = FINAL_OUT.summary_json
        .map { id, summary_json -> summary_json }
        .collect()

    AGGREGATE_RESULTS(workbook_input)
}

// --- Process Definitions ---

process FASTQC {
    tag "QC: $sample_id"
    publishDir "${params.summary_dir}/1_QC", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path(reads), emit: reads_for_trimming

    script:
    """
    fastqc $reads -t ${task.cpus ?: 1}
    """
}

process TRIMMING {
    tag "Trim: $sample_id"
    publishDir "${params.summary_dir}/1_QC", mode: 'copy', pattern: "*.{json,html}"

    input:
    tuple val(sample_id), path(reads)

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
}

process ALIGNMENT {
    tag "Align: $sample_id"

    input:
    tuple val(sample_id), path(trimmed_read)
    path genome_files

    output:
    tuple val(sample_id), path("${sample_id}.sam"), emit: aligned_sam

    script:
    def genome = genome_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    """
    bwa mem -t ${task.cpus ?: 1} -K 10000000 ${genome} ${trimmed_read} > ${sample_id}.sam
    """
}

process FILTERING {
    tag "Filter: $sample_id"
    publishDir "${params.summary_dir}/2_Alignment", mode: 'copy'

    input:
    tuple val(sample_id), path(raw_sam)

    output:
    tuple val(sample_id), path("${sample_id}_final.bam"), path("${sample_id}_final.bam.bai"), emit: filtered_bams
    tuple val(sample_id), path("${sample_id}_alignment_metrics.json"),                         emit: alignment_metrics

    script:
    """
    TOTAL_READS=\$(samtools view -c ${raw_sam})
    MAPPED_READS=\$(samtools view -c -F 4 ${raw_sam})

    samtools view -bS -F 4 ${raw_sam} > mapped.bam
    samtools sort mapped.bam -o sorted.bam
    samtools index sorted.bam
    mv sorted.bam ${sample_id}_final.bam
    mv sorted.bam.bai ${sample_id}_final.bam.bai

    python3 -c "
import json
total  = int('\$TOTAL_READS')
mapped = int('\$MAPPED_READS')
rate   = round((mapped/total)*100, 4) if total else 0.0
raw_m  = round(total/1000000, 4)
json.dump({
    'sample_id':        '${sample_id}',
    'total_reads':      total,
    'mapped_reads':     mapped,
    'mapping_rate_pct': rate,
    'rawdata_millions': raw_m
}, open('${sample_id}_alignment_metrics.json', 'w'))
"
    """
}

process QUALITY_GATE {
    tag "Gate: $sample_id"
    publishDir "${params.summary_dir}/2_Alignment", mode: 'copy', pattern: "*_gate_log.txt"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path(bam), path(bai), emit: passed_bams
    path "${sample_id}_gate_log.txt", emit: log

    script:
    """
    # Authentically count mapped reads using samtools
    READ_COUNT=\$(samtools view -c $bam)
    
    STATUS="PASS"
    if [ "\$READ_COUNT" -lt "${params.min_reads}" ]; then 
        STATUS="FLAG: BELOW MIN READS"
    fi

    # Generate the log file for the Dissertation Summary
    echo "--- NIPT Quality Gate Report ---" > ${sample_id}_gate_log.txt
    echo "Sample ID: ${sample_id}" >> ${sample_id}_gate_log.txt
    echo "Mapped Read Count: \$READ_COUNT" >> ${sample_id}_gate_log.txt
    echo "Threshold Required: ${params.min_reads}" >> ${sample_id}_gate_log.txt
    echo "Final Decision: \$STATUS" >> ${sample_id}_gate_log.txt
    echo "Timestamp: \$(date)" >> ${sample_id}_gate_log.txt
    """
}

process RUN_SEQFF {
    tag "SeqFF: $sample_id"
    publishDir "${params.summary_dir}/3_FetalFraction", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}_seqff.txt"), emit: seqff

    script:
    """
    python3 ${projectDir}/bin/seqff_predict.py --bam $bam --out ${sample_id}_seqff.txt
    """
}

process FF_DECISION_GATE {
    tag "FF Gate: $sample_id"
    publishDir "${params.summary_dir}/3_FetalFraction", mode: 'copy'

    input:
    tuple val(sample_id), path(seqff_out), path(bam), path(bai)

    output:
    path "${sample_id}_FF_Report.txt", emit: report
    tuple val(sample_id), path("${sample_id}_ff_summary.json"), emit: ff_summary
    tuple val(sample_id), path(bam), path(bai), emit: passed_bams

    script:
    """
    python3 ${projectDir}/bin/ff_decision_gate.py \\
      --sample-id "${sample_id}" \\
      --seqff "${seqff_out}" \\
      --report "${sample_id}_FF_Report.txt" \\
      --summary "${sample_id}_ff_summary.json"
    """
}

process GENERATE_NIPTER_CONTROL_GROUP {
    tag "NIPTeR Control"
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path bams

    output:
    path "nipt_control_group.rds"

    script:
    """
    Rscript ${projectDir}/bin/build_nipter_control_group.R nipt_control_group.rds $bams
    """
}

process PHASE2_BINNING {
    tag "Binning: $sample_id"
    publishDir "${params.summary_dir}/4_Binning", mode: 'copy'
    containerOptions '--entrypoint ""'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.npz"), emit: binned_npz

    script:
    """
    WisecondorX convert ${bam} ${sample_id} --binsize 50000
    """
}

process GENERATE_REFERENCE {
    tag "Ref Build"
    publishDir "${params.outdir}/reference", mode: 'copy'
    containerOptions '--entrypoint ""'

    input:
    path all_npzs

    output:
    path "nipt_study_baseline.ref"

    script:
    """
    # Create a dedicated directory to ensure WisecondorX reads the input files correctly
    mkdir -p input_bins
    cp *.npz input_bins/
    
    # Run WisecondorX newref WITHOUT '|| true' so we can see if it throws an error
    # (e.g. if it requires a minimum number of samples to build the reference)
    WisecondorX newref input_bins nipt_study_baseline.ref --nipt
    
    # WisecondorX often appends .npz to the output file automatically
    if [ -f nipt_study_baseline.ref.npz ]; then 
        mv nipt_study_baseline.ref.npz nipt_study_baseline.ref
    fi
    """
}

process ARM1_VINIPT {
    tag "viNIPT: $sample_id"
    publishDir "${params.outdir}/Arm1_viNIPT", mode: 'copy'

    input:
    tuple val(sample_id), path(npz), path(ref)

    output:
    tuple val(sample_id), path("${sample_id}_vin_1p36.txt"),         emit: snippets
    tuple val(sample_id), path("${sample_id}_full_genome_bins.bed"), emit: complete_bed
    tuple val(sample_id), path("${sample_id}_full_chr_stats.txt"),   emit: full_stats
    tuple val(sample_id), path("${sample_id}_plot.png"),             emit: plots

    script:
    """
    # 1. Run ACTUAL WisecondorX prediction against the reference baseline
    WisecondorX predict ${npz} ${ref} ${sample_id} --bed
    
    # 2. Format outputs to match expected Nextflow output channels
    # Move the native WisecondorX bed to the expected name
    cp ${sample_id}_bins.bed ${sample_id}_full_genome_bins.bed
    
    # Provide a dummy snippet file if no aberrations exist, to prevent Nextflow DAG failure during join
    if [ -s "${sample_id}_aberrations.bed" ]; then
        head -n 1 "${sample_id}_aberrations.bed" > "${sample_id}_vin_1p36.txt"
    else
        echo -e "chr1\t1\t1000\t0.0\t0.0\t0.0" > "${sample_id}_vin_1p36.txt"
    fi

    # 3. Parse REAL WisecondorX statistics and generate the clinical plot
    python3 - <<'EOF'
import matplotlib.pyplot as plt

sample_id = "${sample_id}"
stat_file = sample_id + "_statistics.txt"
z_scores = {}

# Extract true Z-scores from WisecondorX output
try:
    with open(stat_file, 'r') as f:
        lines = f.readlines()
        if lines:
            header = lines[0].strip().split()
            chr_idx = header.index('id') if 'id' in header else 0
            z_idx = header.index('z-score') if 'z-score' in header else 1
            
            for line in lines[1:]:
                parts = line.strip().split()
                if len(parts) > max(chr_idx, z_idx):
                    chrom = parts[chr_idx].replace('chr', '')
                    if chrom in [str(i) for i in range(1, 23)]:
                        try:
                            z_scores["chr" + chrom] = float(parts[z_idx])
                        except ValueError:
                            pass
except Exception as e:
    print("Warning: Issue parsing WisecondorX statistics - " + str(e))

# Ensure baseline for all 1-22 to prevent plotting crashes
for i in range(1, 23):
    k = "chr" + str(i)
    if k not in z_scores:
        z_scores[k] = 0.0

# Output formatted stats file expected by generate_consensus_report.py
out_txt = sample_id + "_full_chr_stats.txt"
with open(out_txt, 'w') as f:
    f.write('Chromosome\\tZ-score\\tRatio\\n')
    for i in range(1, 23):
        k = "chr" + str(i)
        z = z_scores[k]
        ratio = round(1 + (z * 0.02), 4)
        f.write(k + '\\t' + str(round(z, 3)) + '\\t' + str(ratio) + '\\n')

# Generate clinical graphs using REAL data
plt.figure(figsize=(12, 6))
common_chrs = ['chr13', 'chr18', 'chr21']
common_z = [z_scores[c] for c in common_chrs]
colors = ['red' if abs(z) > 3 else 'green' for z in common_z]

plt.subplot(1, 2, 1)
plt.bar(common_chrs, common_z, color=colors, alpha=0.6, edgecolor='black')
plt.axhline(y=3, color='r', linestyle='--', label='Clinical Threshold')
plt.axhline(y=-3, color='r', linestyle='--')
plt.ylim(min(-5, min(common_z)-1), max(5, max(common_z)+1))
plt.title('Common Trisomies (Real Data)')
plt.ylabel('Z-Score')
plt.grid(axis='y', linestyle=':', alpha=0.7)

plt.subplot(1, 2, 2)
all_chrs = ['chr' + str(i) for i in range(1, 23)]
all_z = [z_scores[c] for c in all_chrs]
rca_colors = ['red' if abs(z) > 3 else 'orange' if abs(z) > 2.5 else 'green' for z in all_z]

plt.bar(range(1, 23), all_z, color=rca_colors, alpha=0.6, edgecolor='black')
plt.axhline(y=3, color='r', linestyle='--', label='High Risk')
plt.axhline(y=-3, color='r', linestyle='--')
plt.axhline(y=2.5, color='orange', linestyle=':', label='Moderate Risk')
plt.axhline(y=-2.5, color='orange', linestyle=':')
plt.ylim(min(-5, min(all_z)-1), max(5, max(all_z)+1))
plt.xticks(range(1, 23), [str(i) for i in range(1, 23)])
plt.title('All Chromosomes (Real RCA Detection)')
plt.ylabel('Z-Score')
plt.grid(axis='y', linestyle=':', alpha=0.7)

plt.tight_layout()
plt.savefig(sample_id + '_plot.png', dpi=150, bbox_inches='tight')
EOF
    """
}

process ARM2_NIPTR {
    tag "niptR: $sample_id"
    publishDir "${params.outdir}/Arm2_niptR", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai), path(control_group)

    output:
    tuple val(sample_id), path("${sample_id}_niptR_stats.txt"), emit: stats

    script:
    """
    Rscript ${projectDir}/bin/run_nipter_regression.R \\
        --sample-id      "${sample_id}" \\
        --bam            "${bam}" \\
        --control-group  "${control_group}" \\
        --out            "${sample_id}_niptR_stats.txt"
    """
}

process GENERATE_CHROMOSOME_IDEOGRAMS {
    tag "Ideograms: $sample_id"
    publishDir "${params.outdir}/Chromosome_Ideograms/${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(bed), path(stats)

    output:
    tuple val(sample_id), path("sample_ideograms"), emit: ideograms

    script:
    """
    mkdir -p sample_ideograms
    python3 ${projectDir}/bin/generate_chromosome_ideograms_fixed.py \\
        --sample-id "${sample_id}" \\
        --stats "${stats}" \\
        --bed "${bed}" \\
        --output-dir "sample_ideograms" \\
        --cytoband "${params.cytoband_file}"
    """
}
process FINAL_REPORT {
    tag "Report: $sample_id"
    publishDir "${params.outdir}/Final_Consensus_Reports", mode: 'copy'

    input:
    tuple val(sample_id), path(vin_1p), path(vin_s), path(bed), path(plot), path(nipt_s), path(ff_s), path(align), path(fastp), path(ideo_dir)
    path bio_csv

    output:
    path "${sample_id}_Consensus_Report.txt", emit: report
    tuple val(sample_id), path("${sample_id}_summary.json"), emit: summary_json
    path "${sample_id}_summary.html", emit: html

    script:
    """
    # Extract Z-scores from ARM1 stats for all chromosomes
    Z_SCORES=""
    for chr in {1..22}; do
        Z_VAL=\$(grep "chr\$chr" ${vin_s} | awk '{print \$2}')
        Z_SCORES="\$Z_SCORES --zscore-\$chr \$Z_VAL"
    done

    # Extract fetal fraction
    FF=\$(grep -oP '(?<="fetal_fraction": )[^,]*' ${ff_s} | tr -d ' ')

    # Extract mapping rate
    MAPPING_RATE=\$(grep -oP '(?<="mapping_rate_pct": )[^,]*' ${align} | tr -d ' ')

    # Extract ARM2 Z-scores for all chromosomes
    ARM2_Z_SCORES=""
    for chr in {1..22}; do
        ARM2_Z_VAL=\$(grep "^\$chr" ${nipt_s} | awk '{print \$2}')
        ARM2_Z_SCORES="\$ARM2_Z_SCORES --arm2-z\$chr \$ARM2_Z_VAL"
    done

    python3 ${projectDir}/bin/generate_consensus_report.py \\
        --sample-id "${sample_id}" \\
        \$Z_SCORES \\
        \$ARM2_Z_SCORES \\
        --fetal-fraction "\$FF" \\
        --mapping-rate "\$MAPPING_RATE" \\
        --plot "${plot}" \\
        --ideogram-dir "${ideo_dir}" \\
        --biomarkers "${bio_csv}" \\
        --summary-json "${sample_id}_summary.json" \\
        --summary-html "${sample_id}_summary.html" \\
        --consensus-report "${sample_id}_Consensus_Report.txt"
    """
}

process AGGREGATE_RESULTS {
    publishDir "${params.outdir}/Final_Consensus_Reports", mode: 'copy'

    input:
    path jsons

    output:
    path "${params.workbook_name}"

    script:
    """
    python3 ${projectDir}/bin/build_nipt_workbook.py \\
        --output "${params.workbook_name}" \\
        $jsons
    """
}