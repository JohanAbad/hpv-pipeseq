nextflow.enable.dsl=2

/*
========================================================================================
    HPV GENOMIC QUALITY CONTROL & GENOTYPING PIPELINE
    MEDAKA BACKEND
========================================================================================
*/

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

    # 1. Extraer la cadena basecall_model_version_id de la cabecera
    RAW_MODEL=\$(gzip -dc ${any_fastq} | head -n 4 | \
        grep -o 'basecall_model_version_id=[^ ]*' | \
        cut -d'=' -f2 | \
        head -n 1)

    # 2. Normalizar a la sintaxis interna de Medaka
    CLEAN_KEY=\$(echo "\$RAW_MODEL" | \
        sed -E 's/^dna_//; s/@/_/; s/r10\\.4\\.1/r1041/; s/e8\\.2/e82/')

    # 3. Obtener modelos disponibles
    medaka tools list_models | \
        sed 's/Available: //' | \
        tr ',' '\\n' | \
        tr -d ' ' > available_models.txt

    # 4. Buscar coincidencia exacta
    MATCH=\$(grep -w "\$CLEAN_KEY" available_models.txt | head -n 1)

    # 5. Buscar modelo compatible si no existe coincidencia exacta
    if [ -z "\$MATCH" ]; then

        BASE_PREFIX=\$(echo "\$CLEAN_KEY" | \
            sed -E 's/_v[0-9].*//')

        MATCH=\$(grep "^\${BASE_PREFIX}" available_models.txt | \
            grep -v 'variant' | \
            grep -v 'dwells' | \
            tail -n 1)
    fi

    # 6. Fallback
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
    path "${sample_id}_porechop_abi.log", optional: true

    script:
    """
    set -euo pipefail

    # ============================================================================
    # 1. QC inicial
    # ============================================================================
    NanoPlot \
        --fastq ${fastq_raw} \
        -t ${task.cpus} \
        -o "NanoPlot_${sample_id}_V0"

    # ============================================================================
    # 2. Filtrado por calidad y longitud
    # ============================================================================
    chopper \
        -i ${fastq_raw} \
        -q ${params.min_qual} \
        -l ${params.min_len} \
        --maxlength ${params.max_len} \
        -t ${task.cpus} \
        | gzip > "chopped_temp.fastq.gz"

    # ============================================================================
    # 3. Recorte de adaptadores y quimeras
    # ============================================================================
    porechop_abi \
        -i chopped_temp.fastq.gz \
        -o "${sample_id}_V2.fastq.gz" \
        --threads ${task.cpus} \
        ${params.porechop_abi_opts} \
        > "${sample_id}_porechop_abi.log"

    # ============================================================================
    # 4. Limpiar archivo intermedio
    # ============================================================================
    rm -f chopped_temp.fastq.gz

    # ============================================================================
    # 5. QC posterior al filtrado
    # ============================================================================
    NanoPlot \
        --fastq "${sample_id}_V2.fastq.gz" \
        -t ${task.cpus} \
        -o "NanoPlot_${sample_id}_V1"
    """
}
process MAPEO {

    tag "Mapping & Primer Clip on ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(fastq_qc)
    tuple path(ref_fasta), path(ref_fai)
    path primers_bed

    output:
    tuple val(sample_id),
          path("${sample_id}_v2_sorted.bam"),
          path("${sample_id}_v2_sorted.bam.bai"),
          emit: bam_bai

    script:

    def both_ends_flag = params.filter_both_ends ? "--both-ends" : ""

    """
    set -euo pipefail

    # ============================================================================
    # 1. Alineamiento
    # ============================================================================
    minimap2 \
        -ax map-ont \
        -t ${task.cpus} \
        ${ref_fasta} \
        ${fastq_qc} \
        | samtools view -b -F 2308 -q 20 - \
        | samtools sort -@ ${task.cpus} -o raw_sorted.bam -

    # ============================================================================
    # 2. Recorte de primers
    # ============================================================================
    samtools ampliconclip \
        -b ${primers_bed} \
        ${both_ends_flag} \
        --soft-clip \
        raw_sorted.bam \
        | samtools sort \
            -@ ${task.cpus} \
            -o "${sample_id}_v2_sorted.bam" -

    # ============================================================================
    # 3. Indexar BAM
    # ============================================================================
    samtools index "${sample_id}_v2_sorted.bam"

    rm -f raw_sorted.bam
    """
}
process GET_COV_GENOTYPES {

    tag "Filtering Genotypes ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
          path("${sample_id}_positive_genotypes.tsv"),
          emit: list_file

    script:
    """
    set -euo pipefail

    samtools coverage ${bam} \
        | awk -v min_d=${params.min_depth} \
        'NR > 1 && \$7 >= min_d {print \$1 "\\t" \$7}' \
        > "${sample_id}_positive_genotypes.tsv"
    """
}
process MEDAKA_CONSENSUS {

    tag "Medaka ${sample_id} - ${genotype}"

    publishDir path: { "${params.outdir}/${sample_id}/medaka_results" }, mode: 'copy'

    input:
    tuple val(sample_id),
          val(genotype),
          val(depth),
          path(bam),
          path(bai)

    tuple path(ref_fasta), path(ref_fai)

    val medaka_model

    output:
    path "${sample_id}_consensus_*.fasta", emit: fasta
    path "${sample_id}_*consensus.vcf", emit: vcf, optional: true
    path "${sample_id}_*_depth.tsv", emit: depth_tsv

    script:

    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")

    """
    set -euo pipefail

    # ============================================================================
    # 1. Extraer referencia específica del genotipo
    # ============================================================================
    samtools faidx \
        "${ref_fasta}" \
        '${genotype}' \
        > "target_ref.fasta"

    # ============================================================================
    # 2. Extraer lecturas correspondientes al genotipo
    # ============================================================================
    samtools view -b \
        "${bam}" \
        '${genotype}' \
        | samtools fastq - \
        > "target_reads.fastq"

    # ============================================================================
    # 3. Generar consenso con Medaka
    # ============================================================================
    medaka_consensus \
        -i "target_reads.fastq" \
        -d "target_ref.fasta" \
        -o "medaka_out" \
        -m "${medaka_model}" \
        -r N \
        -t ${task.cpus}

    # ============================================================================
    # 4. Copiar consenso al nombre esperado
    # ============================================================================
    cp \
        medaka_out/consensus.fasta \
        "${sample_id}_consensus_${safe_name}.fasta"

    # ============================================================================
    # 5. Renombrar cabecera FASTA
    # ============================================================================
    sed -i.bak \
        "s/^>.*/>${sample_id}_${safe_name}/" \
        "${sample_id}_consensus_${safe_name}.fasta"

    # ============================================================================
    # 6. Cobertura base a base
    # ============================================================================
    samtools depth \
        -a \
        -r '${genotype}' \
        "${bam}" \
        > "${sample_id}_${safe_name}_depth.tsv"

    # ============================================================================
    # 7. Recuperar VCF si Medaka lo generó
    # ============================================================================
    if [ -f medaka_out/consensus.vcf ]; then
        cp \
            medaka_out/consensus.vcf \
            "${sample_id}_${safe_name}_consensus.vcf"
    fi

    rm -f *.bak
    rm -f "target_reads.fastq"
    """
}
process GENERATE_REPORT {

    tag "Generating HPV HTML Reports"

    publishDir path: "${params.outdir}/global_report", mode: 'copy'

    input:
    path cov_files
    path fasta_files
    path sample_sheet
    val medaka_model
    val logo_path

    output:
    path "hpv_pipeline_report.html", emit: global_report
    path "reporte_*.html", emit: individual_reports

    script:
    """
    set -euo pipefail

    python3 "${projectDir}/bin/generate_reportLV.py" \
        --cov-files ${cov_files} \
        --fasta-files ${fasta_files} \
        --sample-sheet "${sample_sheet}" \
        --logo-path "${logo_path}" \
        --min-qual "${params.min_qual}" \
        --min-len "${params.min_len}" \
        --max-len "${params.max_len}" \
        --min-depth "${params.min_depth}" \
        --medaka-model "${medaka_model}" \
        --output-html hpv_pipeline_report.html
    """
}
/*
========================================================================================
    WORKFLOW
========================================================================================
*/

workflow {

    log.info """
    ========================================================================================
     H P V   G E N O T Y P I N G   P I P E L I N E
    ========================================================================================
     Input FASTQs         : ${params.fastqs}
     Reference FASTA      : ${params.ref_fasta}
     Primers BED          : ${params.primers_bed}
     Sample Sheet         : ${params.sample_sheet}
     Output Directory     : ${params.outdir}
     Logo                 : ${params.logo_path}
     Min Quality Score    : ${params.min_qual}
     Read Length Window   : ${params.min_len} - ${params.max_len} bp
     Primer Clipping      : samtools ampliconclip
     Both Ends            : ${params.filter_both_ends}
     Min Consensus Depth : ${params.min_depth}x
     Medaka Model         : Auto-detecting from FASTQ headers
    ========================================================================================
    """

    /*
    ============================================================================
    1. SAMPLE SHEET
    ============================================================================
    */

    def sample_map = [:]

    def sheet_file = file(
        params.sample_sheet,
        checkIfExists: true
    )

    sheet_file.splitCsv(header: true).each { row ->

        def b_key = row.keySet().find {
            k ->
            k.toLowerCase().contains("barcode") ||
            k.toLowerCase().contains("alias")
        } ?: row.keySet()[0]

        def p_key = row.keySet().find {
            k ->
            k.toLowerCase().contains("sample") ||
            k.toLowerCase().contains("paciente") ||
            k.toLowerCase().contains("id")
        } ?: row.keySet()[1]

        def b_id = row[b_key]?.toString()?.trim()
        def p_id = row[p_key]?.toString()?.trim()

        if (b_id && p_id) {
            sample_map[b_id] = p_id
        }
    }


    /*
    ============================================================================
    2. FASTQ INPUT
    ============================================================================
    */

    raw_fastqs_ch = Channel
        .fromPath(
            params.fastqs,
            checkIfExists: true
        )
        .map { file ->

            def raw_barcode =
                file.toString().find(/barcode[0-9]+/) ?:
                file.parent.name

            def final_id =
                sample_map.get(
                    raw_barcode,
                    raw_barcode
                )

            tuple(
                final_id,
                file
            )
        }
        .groupTuple()


    /*
    ============================================================================
    3. CONCATENATE FASTQS
    ============================================================================
    */

    CONCAT_FASTQS(
        raw_fastqs_ch
    )


    /*
    ============================================================================
    4. REFERENCE
    ============================================================================
    */

    ref_fasta_file = file(
        params.ref_fasta,
        checkIfExists: true
    )

    primers_bed_file = file(
        params.primers_bed,
        checkIfExists: true
    )

    INDEX_REFERENCE(
        ref_fasta_file
    )

    indexed_ref_ch =
        INDEX_REFERENCE.out.indexed_ref


    /*
    ============================================================================
    5. DETECT MEDAKA MODEL
    ============================================================================
    */

    first_fastq =
        Channel
            .fromPath(
                params.fastqs,
                checkIfExists: true
            )
            .first()

    DETECT_MEDAKA_MODEL(
        first_fastq
    )

    detected_model_ch =
        DETECT_MEDAKA_MODEL.out.model_name
            .first()
            .map { model -> model.trim() }
            .view {
                model ->
                ">>> Medaka model successfully detected: ${model} <<<"
            }


    /*
    ============================================================================
    6. QC
    ============================================================================
    */

    QC(
        CONCAT_FASTQS.out.merged_fastq
    )


    /*
    ============================================================================
    7. MAPPING
    ============================================================================
    */

    MAPEO(
        QC.out.fastq_qc,
        indexed_ref_ch,
        primers_bed_file
    )


    /*
    ============================================================================
    8. COVERAGE / GENOTYPES
    ============================================================================
    */

    GET_COV_GENOTYPES(
        MAPEO.out.bam_bai
    )


    /*
    ============================================================================
    9. FILTER POSITIVE GENOTYPES
    ============================================================================
    */

    positive_genotypes_ch =
        GET_COV_GENOTYPES.out.list_file
            .splitCsv(sep: "\t")
            .map {
                sample_id, row ->
                tuple(
                    sample_id,
                    row[0],
                    row[1]
                )
            }


    /*
    ============================================================================
    10. CROSS GENOTYPES WITH BAM
    ============================================================================
    */

    medaka_inputs_ch =
        positive_genotypes_ch
            .combine(
                MAPEO.out.bam_bai,
                by: 0
            )


    /*
    ============================================================================
    11. MEDAKA CONSENSUS
    ============================================================================
    */

    MEDAKA_CONSENSUS(
        medaka_inputs_ch,
        indexed_ref_ch,
        detected_model_ch
    )


    /*
    ============================================================================
    12. COLLECT REPORT INPUTS
    ============================================================================
    */

    all_cov_ch =
        GET_COV_GENOTYPES.out.list_file
            .map { it[1] }
            .collect()

    all_fastas_ch =
        MEDAKA_CONSENSUS.out.fasta
            .collect()


    /*
    ============================================================================
    13. GENERATE REPORT
    ============================================================================
    */

    GENERATE_REPORT(
        all_cov_ch,
        all_fastas_ch,
        sheet_file,
        detected_model_ch,
        params.logo_path
    )
}
