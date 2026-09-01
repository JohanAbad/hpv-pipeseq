nextflow.enable.dsl=2

/*
========================================================================================
    HPV GENOMIC QUALITY CONTROL & GENOTYPING PIPELINE (MEDAKA BACKEND)
========================================================================================
*/

// --- PARAMETERS & DEFAULT VALUES ---
params.fastqs       = "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/raws/2_16.12.2025/barcode*/*.fastq.gz"
params.ref_fasta    = "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/references/224_references.fasta"
params.outdir       = "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/results"

// Quality Control Parameters
params.min_qual     = 12
params.min_len      = 100
params.max_len      = 500
params.trim_start   = 0
params.trim_end     = 25

// Genotyping & Consensus Parameters
params.min_depth    = 30.0
params.medaka_model = "r1041_e82_400bps_sup_v4.2.0"

/*
========================================================================================
    PROCESSES
========================================================================================
*/

process INDEX_REFERENCE {
    tag "Indexing ${ref_fasta.name}"
    
    input:
    path ref_fasta

    output:
    tuple path("ref.fasta"), path("ref.fasta.fai"), emit: indexed_ref

    script:
    """
    cp -L ${ref_fasta} ref.fasta
    samtools faidx ref.fasta
    """
}

process QC {
    tag "QC on ${sample_id}"
    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(fastq_raw)

    output:
    tuple val(sample_id), path("${sample_id}_V2.fastq.gz"), emit: fastq_qc
    path "NanoPlot_${sample_id}_V0"
    path "NanoPlot_${sample_id}_V1"
    path "NanoQC_${sample_id}_V1"
    path "NanoQC_${sample_id}_V2"

    script:
    """
    NanoPlot --fastq ${fastq_raw} -t ${task.cpus} -o "NanoPlot_${sample_id}_V0"

    chopper -i ${fastq_raw} -q 12 -l 100 --maxlength 500 -t ${task.cpus} | gzip > "${sample_id}_V1.fastq.gz"

    sleep 2

    NanoPlot --fastq "${sample_id}_V1.fastq.gz" -t ${task.cpus} -o "NanoPlot_${sample_id}_V1"
    nanoQC -o "NanoQC_${sample_id}_V1" "${sample_id}_V1.fastq.gz"

    chopper -i "${sample_id}_V1.fastq.gz" \
        -q ${params.min_qual} \
        -l ${params.min_len} \
        --maxlength ${params.max_len} \
        --trim-approach fixed-crop \
        --headcrop ${params.trim_start} \
        --tailcrop ${params.trim_end} \
        -t ${task.cpus} | gzip > "${sample_id}_V2.fastq.gz"

    nanoQC -o "NanoQC_${sample_id}_V2" "${sample_id}_V2.fastq.gz"
    """
}

process MAPEO {
    tag "Mapping ${sample_id}"
    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(fastq_qc)
    tuple path(ref_fasta), path(ref_fai)

    output:
    tuple val(sample_id), path("${sample_id}_v2_sorted.bam"), path("${sample_id}_v2_sorted.bam.bai"), emit: bam_bai

    script:
    """
    minimap2 -ax map-ont -t ${task.cpus} ${ref_fasta} ${fastq_qc} | \
    samtools view -S -b - | \
    samtools sort -@ ${task.cpus} -o "${sample_id}_v2_sorted.bam" -

    samtools index "${sample_id}_v2_sorted.bam"
    """
}

process GET_COV_GENOTYPES {
    tag "Filtering Genotypes ${sample_id}"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}_positive_genotypes.tsv"), emit: list_file

    script:
    """
    samtools coverage ${bam} | \
    awk -v min_d=${params.min_depth} 'NR > 1 && \$7 >= min_d {print \$1 "\\t" \$7}' > "${sample_id}_positive_genotypes.tsv"
    """
}

process MEDAKA_CONSENSUS {
    tag "Medaka ${sample_id} - ${genotype}"
    publishDir path: { "${params.outdir}/${sample_id}/medaka_results" }, mode: 'copy'

    input:
    tuple val(sample_id), val(genotype), val(depth), path(bam), path(bai)
    tuple path(ref_fasta), path(ref_fai)

    output:
    path "${sample_id}_consensus_*.fasta", emit: fasta
    path "${sample_id}_*_variants.vcf"   , emit: vcf, optional: true

    script:
    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")
    """
    # 1. Extraer la secuencia de referencia especifica para este genotipo
    samtools faidx "${ref_fasta}" '${genotype}' > "target_ref.fasta"

    # 2. Aislar las lecturas que mapean exclusivamente a este genotipo
    samtools view -b "${bam}" '${genotype}' > "target_reads.bam"
    samtools index "target_reads.bam"

    # 3. Correr consensus neuronal con Medaka
    medaka consensus "target_reads.bam" "${safe_name}_consensus.hdf" \
        --model "${params.medaka_model}" \
        --threads ${task.cpus}

    # 4. Generar el FASTA consenso pulido
    medaka stitch "${safe_name}_consensus.hdf" "target_ref.fasta" "${sample_id}_consensus_${safe_name}.fasta"

    # 5. Generar el VCF de variantes a partir del modelo
    medaka tools annotate "${safe_name}_consensus.hdf" "target_ref.fasta" "target_reads.bam" "${sample_id}_${safe_name}_variants.vcf" || true

    # 6. Renombrar la cabecera en el FASTA
    sed -i.bak "s/^>.*/>${sample_id}_${safe_name}/" "${sample_id}_consensus_${safe_name}.fasta"
    rm -f *.bak *.hdf "target_reads.bam"*
    """
}

/*
========================================================================================
    WORKFLOW ENTRYPOINT
========================================================================================
*/

workflow {
    log.info """\\
    ========================================================================================
     H P V   G E N O T Y P I N G   P I P E L I N E   ( M E D A K A )
    ========================================================================================
    Input FASTQs        : ${params.fastqs}
    Reference FASTA     : ${params.ref_fasta}
    Output Directory    : ${params.outdir}
    Min Quality Score   : ${params.min_qual}
    Min Read Length     : ${params.min_len}
    Max Read Length     : ${params.max_len}
    Trim Head (bp)      : ${params.trim_start}
    Trim Tail (bp)      : ${params.trim_end}
    Min Consensus Depth : ${params.min_depth}x
    Medaka Model        : ${params.medaka_model}
    ========================================================================================
    """

    fastq_ch = Channel.fromPath(params.fastqs, checkIfExists: true)
        .map { file ->
            def matcher = (file.toString() =~ /(barcode\\d+)/)
            def sample_id = matcher ? matcher[0][1] : file.simpleName
            return tuple(sample_id, file)
        }

    ref_fasta_file = file(params.ref_fasta, checkIfExists: true)
    INDEX_REFERENCE(ref_fasta_file)
    indexed_ref_ch = INDEX_REFERENCE.out.indexed_ref.first()

    QC(fastq_ch)
    MAPEO(QC.out.fastq_qc, indexed_ref_ch)
    GET_COV_GENOTYPES(MAPEO.out.bam_bai)

    positive_genotypes_ch = GET_COV_GENOTYPES.out.list_file
        .splitCsv(sep: '\\t')
        .map { sample_id, row ->
            return tuple(sample_id, row[0], row[1])
        }

    // Combinar los genotipos detectados con el archivo BAM de la muestra
    medaka_inputs_ch = positive_genotypes_ch
        .combine(MAPEO.out.bam_bai, by: 0)

    // Ejecutar el consenso y llamado de variantes con Medaka en paralelo
    MEDAKA_CONSENSUS(medaka_inputs_ch, indexed_ref_ch)
}
