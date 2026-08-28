nextflow.enable.dsl=2

/*
========================================================================================
    HPV GENOMIC QUALITY CONTROL & GENOTYPING PIPELINE
========================================================================================
    Ported to Nextflow DSL2 for HPC (SLURM) compatibility.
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

log.info """\
========================================================================================
 H P V   G E N O T Y P I N G   P I P E L I N E   ( N E X T F L O W )
========================================================================================
Input FASTQs       : ${params.fastqs}
Reference FASTA    : ${params.ref_fasta}
Output Directory   : ${params.outdir}
Min Quality Score  : ${params.min_qual}
Min Read Length    : ${params.min_len}
Max Read Length    : ${params.max_len}
Trim Head (bp)     : ${params.trim_start}
Trim Tail (bp)     : ${params.trim_end}
Min Consensus Depth: ${params.min_depth}x
========================================================================================
"""

/*
========================================================================================
    PROCESSES
========================================================================================
*/

// Process 0: Index Reference FASTA
process INDEX_REFERENCE {
    tag "Indexing ${ref_fasta.name}"
    
    input:
    path ref_fasta

    output:
    tuple path("ref.fasta"), path("ref.fasta.fai"), emit: indexed_ref

    script:
    """
    ln -s ${ref_fasta} ref.fasta
    samtools faidx ref.fasta
    """
}

// Process 1: Quality Control and Trimming (NanoPlot, Chopper, nanoQC)
process QC {
    tag "QC on ${sample_id}"
    
    publishDir "${params.outdir}/${sample_id}", mode: 'copy'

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
    # 1. NanoPlot del Raw Data Original (V0)
    NanoPlot --fastq ${fastq_raw} -t ${task.cpus} -o "NanoPlot_${sample_id}_V0"

    # 2. Filtrado con Chopper (V1)
    chopper -i ${fastq_raw} -q 12 -l 100 --maxlength 500 -t ${task.cpus} | gzip > "${sample_id}_V1.fastq.gz"

    # Pausa breve de seguridad para sincronizar la escritura del FASTQ filtrado
    sleep 2

    # 3. NanoPlot del filtrado (V1)
    NanoPlot --fastq "${sample_id}_V1.fastq.gz" -t ${task.cpus} -o "NanoPlot_${sample_id}_V1"

    # 4. NanoQC del filtrado (V1) - Sin parámetro --fastq para evitar errores
    nanoQC -o "NanoQC_${sample_id}_V1" "${sample_id}_V1.fastq.gz"

    # 5. Trimming con Chopper (V2)
    chopper -i "${sample_id}_V1.fastq.gz" \
        -q ${params.min_qual} \
        -l ${params.min_len} \
        --maxlength ${params.max_len} \
        --trim-approach fixed-crop \
        --headcrop ${params.trim_start} \
        --tailcrop ${params.trim_end} \
        -t ${task.cpus} | gzip > "${sample_id}_V2.fastq.gz"

    # 6. NanoQC del filtrado final (V2)
    nanoQC -o "NanoQC_${sample_id}_V2" "${sample_id}_V2.fastq.gz"
    """
}

// Process 2: Alignment (Minimap2 & Samtools)
process MAPEO {
    tag "Mapping ${sample_id}"
    
    publishDir "${params.outdir}/${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(fastq_qc)
    tuple path(ref_fasta), path(ref_fai)

    output:
    tuple val(sample_id), path("${sample_id}_v2_sorted.bam"), path("${sample_id}_v2_sorted.bam.bai"), emit: bam_bai

    script:
    """
    minimap2 -ax map-ont -t ${task.cpus} ${ref_fasta} ${fastq_qc} > temp_mapped.sam
    samtools view -S -b temp_mapped.sam | samtools sort -o "${sample_id}_v2_sorted.bam"
    samtools index "${sample_id}_v2_sorted.bam"
    rm -f temp_mapped.sam
    """
}

// Process 3: Variant Calling (BCFtools)
process CALL_VARIANTS {
    tag "Variant Calling ${sample_id}"
    
    publishDir "${params.outdir}/${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(ref_fasta), path(ref_fai)

    output:
    tuple val(sample_id), path("${sample_id}_variants.vcf.gz"), path("${sample_id}_variants.vcf.gz.csi"), emit: vcf_csi

    script:
    """
    bcftools mpileup -d 10000 -Ou -f ${ref_fasta} ${bam} | \
    bcftools call -mv -Oz -o "${sample_id}_variants.vcf.gz"
    
    bcftools index -f "${sample_id}_variants.vcf.gz"
    """
}

// Process 4: Filter Positive Genotypes by Average Coverage (>= 30x)
process GET_COV_GENOTYPES {
    tag "Filtering Genotypes ${sample_id}"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}_positive_genotypes.csv"), emit: list_file

    script:
    """
    # Genera un archivo CSV con: genotype,depth para aquellos con profundidad >= min_depth
    samtools coverage ${bam} | \
    awk -v min_d=${params.min_depth} 'NR > 1 && \$7 >= min_d {print \$1 "," \$7}' > "${sample_id}_positive_genotypes.csv"
    """
}

// Process 5: Generate Consensus with N-masking in low coverage regions
process CONSENSUS {
    tag "Consensus ${sample_id} - ${genotype}"
    
    publishDir "${params.outdir}/${sample_id}/consensus_fastas2", mode: 'copy'

    input:
    tuple val(sample_id), val(genotype), val(depth), path(bam), path(bai), path(vcf), path(vcf_csi)
    tuple path(ref_fasta), path(ref_fai)

    output:
    path "${sample_id}_consensus_${genotype}.fasta"

    script:
    """
    # 1. Crear un BED de las regiones con cobertura < 5x para este genotipo específico
    samtools depth -a -r "${genotype}" "${bam}" | \
    awk '\$3 < 5 {print \$1 "\\t" (\$2-1) "\\t" \$2}' > "${genotype}_low_cov.bed"

    # 2. Generar el consenso enmascarando las zonas de baja cobertura y renombrando la cabecera al vuelo
    if [ -s "${genotype}_low_cov.bed" ]; then
        # Hay regiones con baja cobertura para enmascarar
        samtools faidx "${ref_fasta}" "${genotype}" | \
        bcftools consensus -m "${genotype}_low_cov.bed" "${vcf}" | \
        sed "s/^>${genotype}/>${sample_id}_${genotype}/" > "${sample_id}_consensus_${genotype}.fasta"
    else
        # No hay regiones con baja cobertura o el archivo BED está vacío
        samtools faidx "${ref_fasta}" "${genotype}" | \
        bcftools consensus "${vcf}" | \
        sed "s/^>${genotype}/>${sample_id}_${genotype}/" > "${sample_id}_consensus_${genotype}.fasta"
    fi

    rm -f "${genotype}_low_cov.bed"
    """
}


/*
========================================================================================
    WORKFLOW ENTRYPOINT
========================================================================================
*/

workflow {
    // 1. Crear canal para lecturas de entrada FASTQ
    // Agrupa y extrae el identificador del barcode de la ruta del archivo
    fastq_ch = Channel.fromPath(params.fastqs)
        .map { file ->
            // Extrae el barcode usando regex (ej: barcode18)
            def matcher = (file.toString() =~ /(barcode\d+)/)
            def sample_id = matcher ? matcher[0][1] : file.simpleName
            return tuple(sample_id, file)
        }

    // 2. Indexar la referencia FASTA
    ref_fasta_file = file(params.ref_fasta)
    INDEX_REFERENCE(ref_fasta_file)
    
    // Convertimos a Value Channel usando .first() para evitar el consumo prematuro (queue-channel exhaustion)
    indexed_ref_ch = INDEX_REFERENCE.out.indexed_ref.first()

    // 3. Ejecutar Control de Calidad
    QC(fastq_ch)

    // 4. Ejecutar Mapeo Genómico
    MAPEO(QC.out.fastq_qc, indexed_ref_ch)

    // 5. Variant Calling
    CALL_VARIANTS(MAPEO.out.bam_bai, indexed_ref_ch)

    // 6. Obtener genotipos que superan el umbral de profundidad
    GET_COV_GENOTYPES(MAPEO.out.bam_bai)

    // 7. Preparar canales altamente paralelizados para el Consenso
    // Transformamos el archivo CSV positivo por muestra en items individuales
    positive_genotypes_ch = GET_COV_GENOTYPES.out.list_file
        .splitCsv()
        .map { sample_id, row ->
            // row es una lista: [genotype, depth]
            return tuple(sample_id, row[0], row[1])
        }

    // Unimos los canales por sample_id para consolidar toda la información requerida
    // BAM/BAI del mapeo y VCF/CSI del variant calling
    sample_data_ch = MAPEO.out.bam_bai.join(CALL_VARIANTS.out.vcf_csi)
    
    // Cruzamos la lista de genotipos con los datos de sus respectivas muestras
    consensus_inputs_ch = positive_genotypes_ch
        .join(sample_data_ch)
        // Estructura de salida: [sample_id, genotype, depth, bam, bai, vcf, vcf_csi]

    // 8. Lanzar la generación de consenso en paralelo para cada genotipo/muestra
    CONSENSUS(consensus_inputs_ch, indexed_ref_ch)
}
