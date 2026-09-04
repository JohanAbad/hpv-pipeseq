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
params.sample_sheet = "${projectDir}/data_test/sample_sheet.csv"

// Genotyping & Consensus Parameters
params.min_depth    = 30.0


/*
========================================================================================
    PROCESSES
========================================================================================
*/

process CONCAT_FASTQS {
    tag "Unificando ${sample_id}"

    input:
    tuple val(sample_id), path(fastqs)

    output:
    tuple val(sample_id), path("${sample_id}_merged.fastq.gz"), emit: merged_fastq

    script:
    """
    cat ${fastqs} > "${sample_id}_merged.fastq.gz"
    """
}

process DETECT_MEDAKA_MODEL {
    tag "Detecting Medaka model"

    input:
    path any_fastq

    output:
    stdout emit: model_name

    script:
    """
    #!/bin/bash
    # 1. Extraer la cadena de basecall_model_version_id de la cabecera (ej: dna_r10.4.1_e8.2_400bps_hac@v5.2.0)
    RAW_MODEL=\$(gzip -dc ${any_fastq} | head -n 4 | grep -o 'basecall_model_version_id=[^ ]*' | cut -d'=' -f2 | head -n 1)

    # 2. Normalizar a la sintaxis interna de Medaka (eliminar 'dna_', reemplazar '@' por '_', y quitar puntos antes de la versión)
    # Ejemplo: dna_r10.4.1_e8.2_400bps_hac@v5.2.0 -> r1041_e82_400bps_hac_v5.2.0
    CLEAN_KEY=\$(echo "\$RAW_MODEL" | sed -E 's/^dna_//; s/@/_/; s/r10\\.4\\.1/r1041/; s/e8\\.2/e82/')

    # 3. Formatear la lista de modelos de Medaka a una sola columna limpia
    # Elimina 'Available: ', cambia comas por saltos de línea y quita espacios
    medaka tools list_models | sed 's/Available: //' | tr ',' '\\n' | tr -d ' ' > available_models.txt

    # 4. Buscar coincidencia exacta o la versión más compatible
    MATCH=\$(grep -w "\$CLEAN_KEY" available_models.txt | head -n 1)

    if [ -z "\$MATCH" ]; then
        # Si no coincide la versión exacta (ej. v5.2.0), buscar por química y precisión (ej: r1041_e82_400bps_hac)
        BASE_PREFIX=\$(echo "\$CLEAN_KEY" | sed -E 's/_v[0-9].*//')
        MATCH=\$(grep "^\${BASE_PREFIX}" available_models.txt | grep -v 'variant' | grep -v 'dwells' | tail -n 1)
    fi

    if [ -n "\$MATCH" ]; then
        echo -n "\$MATCH"
    else
        echo -n "r1041_e82_400bps_hac_v5.2.0"
    fi
    """
}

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
    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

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
    val medaka_model

    output:
    path "${sample_id}_consensus_*.fasta"         , emit: fasta
    path "${sample_id}_*consensus.vcf"            , emit: vcf, optional: true
    path "${sample_id}_*_depth.tsv"               , emit: depth_tsv

    script:
    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")
    """
    # 1. Extraer la referencia específica para este genotipo
    samtools faidx "${ref_fasta}" '${genotype}' > "target_ref.fasta"

    # 2. Aislar las lecturas de este genotipo en FASTQ
    samtools view -b "${bam}" '${genotype}' | samtools fastq - > "target_reads.fastq"

    # 3. Generar consenso con Medaka usando -r N nativo
    medaka_consensus -i "target_reads.fastq" \
                     -d "target_ref.fasta" \
                     -o "medaka_out" \
                     -m "${medaka_model}" \
                     -r N \
                     -t ${task.cpus}

    # 4. Copiar consenso generado al archivo esperado
    cp medaka_out/consensus.fasta "${sample_id}_consensus_${safe_name}.fasta"

    # 5. Renombrar cabecera en el FASTA
    sed -i.bak "s/^>.*/>${sample_id}_${safe_name}/" "${sample_id}_consensus_${safe_name}.fasta"

    # 6. Generar perfil de cobertura base a base para los gráficos de amplicón
    samtools depth -a -r '${genotype}' "${bam}" > "${sample_id}_${safe_name}_depth.tsv"

    # 7. Rescatar el VCF si fue generado
    if [ -f medaka_out/consensus.vcf ]; then
        cp medaka_out/consensus.vcf "${sample_id}_${safe_name}_consensus.vcf"
    fi

    rm -f *.bak "target_reads.fastq"
    """
}

process GENERATE_REPORT {
    tag "Generating HPV HTML Reports"
    publishDir path: "${params.outdir}/global_report", mode: 'copy'

    input:
    path cov_files
    path fasta_files
    path sample_sheet

    output:
    path "hpv_pipeline_report.html", emit: global_report
    path "reporte_*.html"          , emit: individual_reports

    script:
    def sheet_flag = sample_sheet.name != 'NO_FILE' ? "--sample-sheet ${sample_sheet}" : ""
    """
    python3 ${projectDir}/bin/generate_report.py \
        --cov-files ${cov_files} \
        --fasta-files ${fasta_files} \
        ${sheet_flag} \
        --output-html hpv_pipeline_report.html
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
    Input FASTQs         : ${params.fastqs}
    Reference FASTA      : ${params.ref_fasta}
    Output Directory     : ${params.outdir}
    Min Quality Score    : ${params.min_qual}
    Min Read Length      : ${params.min_len}
    Max Read Length      : ${params.max_len}
    Trim Head (bp)       : ${params.trim_start}
    Trim Tail (bp)       : ${params.trim_end}
    Min Consensus Depth  : ${params.min_depth}x
    Medaka Model         : [Auto-detecting from FASTQ headers]
    ========================================================================================
    """

    // 1. Canal de FASTQs vinculando Sample Sheet y agrupando múltiples partes por muestra
    def sample_map = [:]
    def sheet_file = file(params.sample_sheet)
    
    if (sheet_file.exists()) {
        sheet_file.splitCsv(header: true).each { row ->
            def keys = row.keySet() as List
            if (keys.size() >= 2) {
                def b_id = row[keys[0]].toString().trim()
                def p_id = row[keys[1]].toString().trim()
                if (b_id && p_id) {
                    sample_map[b_id] = p_id
                }
            }
        }
    }

    raw_fastqs_ch = Channel.fromPath(params.fastqs, checkIfExists: true)
        .map { file ->
            def raw_barcode = file.toString().find(/barcode[0-9]+/) ?: file.parent.name
            def final_id = sample_map.get(raw_barcode, raw_barcode)
            return tuple(final_id, file)
        }
        .groupTuple()

    // 2. Unificar fragmentos de lectura
    CONCAT_FASTQS(raw_fastqs_ch)

    // 3. Indexar genoma de referencia
    ref_fasta_file = file(params.ref_fasta, checkIfExists: true)
    INDEX_REFERENCE(ref_fasta_file)
    indexed_ref_ch = INDEX_REFERENCE.out.indexed_ref

    // 4. Detección automática del modelo
    first_fastq = Channel.fromPath(params.fastqs, checkIfExists: true).first()
    DETECT_MEDAKA_MODEL(first_fastq)
    detected_model_ch = DETECT_MEDAKA_MODEL.out.model_name
        .first()
        .view { model -> ">>> Medaka model successfully detected: ${model.trim()} <<<" }

    // 5. Control de calidad sobre lecturas unificadas y mapeo
    QC(CONCAT_FASTQS.out.merged_fastq)
    MAPEO(QC.out.fastq_qc, indexed_ref_ch)
    GET_COV_GENOTYPES(MAPEO.out.bam_bai)

    // 6. Filtrar genotipos con cobertura suficiente
    positive_genotypes_ch = GET_COV_GENOTYPES.out.list_file
        .splitCsv(sep: "\t")
        .map { sample_id, row ->
            return tuple(sample_id, row[0], row[1])
        }

    // 7. Cruzar genotipos detectados con BAM
    medaka_inputs_ch = positive_genotypes_ch
        .combine(MAPEO.out.bam_bai, by: 0)

    // 8. Medaka consensus en pasada única
    MEDAKA_CONSENSUS(medaka_inputs_ch, indexed_ref_ch, detected_model_ch)

    // 9. Recolectar archivos y generar reporte
    all_cov_ch    = GET_COV_GENOTYPES.out.list_file.map { it[1] }.collect()
    all_fastas_ch = MEDAKA_CONSENSUS.out.fasta.collect()
    all_depth_ch  = MEDAKA_CONSENSUS.out.depth_tsv.collect()

    sheet_ch = params.sample_sheet ? file(params.sample_sheet) : file('NO_FILE')
    GENERATE_REPORT(all_cov_ch, all_fastas_ch, sheet_ch)
}
