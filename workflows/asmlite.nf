// workflows/asmlite.nf — unified workflow

include { INPUT_CHECK       } from '../subworkflows/local/input_check'
include { FASTP             } from '../modules/nf-core/fastp/main'
include { FASTQC            } from '../modules/nf-core/fastqc/main'
include { KRAKEN2_KRAKEN2   } from '../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN_BRACKEN   } from '../modules/nf-core/bracken/bracken/main'
include { BRACKEN_COMBINEBRACKENOUTPUTS } from '../modules/nf-core/bracken/combinebrackenoutputs/main'
include { BRACKEN_ADD_UNCLASSIFIED      } from '../modules/local/bracken_add_unclassified'
include { PREPARE_ASSEMBLY  } from '../subworkflows/local/prepare_assembly'
include { PROKKA            } from '../modules/nf-core/prokka/main'
include { PHAROKKA_PHAROKKA } from '../modules/nf-core/pharokka/pharokka/main'
include { MAPPING           } from '../subworkflows/local/mapping'
include { CALL_VARIANTS     } from '../subworkflows/local/call_variants'
include { JOINT_SNPS        } from '../subworkflows/local/joint_snps'
include { STATS             } from '../subworkflows/local/stats'
include { MULTIQC           } from '../modules/nf-core/multiqc/main'

workflow ASMLITE {
    main:
    ch_multiqc = channel.empty()

    // 1. Parse samplesheet
    INPUT_CHECK(params.input)
    ch_reads = INPUT_CHECK.out.reads

    // 2. Trim
    ch_fastp_input = ch_reads.map { meta, reads -> [meta, reads, []] }
    FASTP(ch_fastp_input, false, false, false)
    ch_trimmed = FASTP.out.reads
    ch_multiqc = ch_multiqc.mix(FASTP.out.json.map { meta, json -> json })

    // 3. QC
    if (!params.skip_qc) {
        FASTQC(ch_trimmed)
        ch_multiqc = ch_multiqc.mix(FASTQC.out.zip.map { meta, zip -> zip })
    }

    // 4. Kraken2/Bracken
    if (!params.skip_kraken && params.kraken2_db) {
        ch_kraken_db = channel.value(file(params.kraken2_db, checkIfExists: true))

        KRAKEN2_KRAKEN2(ch_trimmed, ch_kraken_db, false, false)
        BRACKEN_BRACKEN(KRAKEN2_KRAKEN2.out.report, ch_kraken_db)

        ch_bracken_kraken = BRACKEN_BRACKEN.out.reports
            .join(KRAKEN2_KRAKEN2.out.report)
        BRACKEN_ADD_UNCLASSIFIED(ch_bracken_kraken)

        ch_all_bracken = BRACKEN_ADD_UNCLASSIFIED.out.tsv.map { meta, tsv -> tsv }.collect()
        BRACKEN_COMBINEBRACKENOUTPUTS(
            ch_all_bracken.map { files -> [[id: 'all_samples'], files] }
        )
    }

    // 5. Assembly + map to self
    if (!params.skip_assembly) {
        PREPARE_ASSEMBLY(ch_trimmed)

        // 6. Annotate
        if (params.pharokka) {
            ch_pharokka_db = channel.value(file(params.pharokka_db, checkIfExists: true))
            PHAROKKA_PHAROKKA(PREPARE_ASSEMBLY.out.scaffolds, ch_pharokka_db)
        } else {
            PROKKA(PREPARE_ASSEMBLY.out.scaffolds, [], [])
        }

        // 7. Stats on assembly
        if (!params.skip_stats) {
            STATS(PREPARE_ASSEMBLY.out.bam_bai, PREPARE_ASSEMBLY.out.scaffolds)
            ch_multiqc = ch_multiqc.mix(STATS.out.wgs_metrics.map { meta, f -> f })
            ch_multiqc = ch_multiqc.mix(STATS.out.alignment_metrics.map { meta, f -> f })
            ch_multiqc = ch_multiqc.mix(STATS.out.samtools_stats.map { meta, f -> f })
            ch_multiqc = ch_multiqc.mix(STATS.out.samtools_flagstat.map { meta, f -> f })
            ch_multiqc = ch_multiqc.mix(STATS.out.quast_results.map { meta, d -> d })
        }
    }

    // 8. Map to per-sample references + variant calling
    if (!params.skip_variants) {
        if (params.references) {
            log.warn "Ignoring deprecated --references value. Reference FASTA paths are now read from the 'reference' column in --input."
        }
        MAPPING(ch_trimmed)

        CALL_VARIANTS(MAPPING.out.bam_bai_ref)
        JOINT_SNPS(MAPPING.out.bam_bai_ref, CALL_VARIANTS.out.normalized_vcf)
        ch_multiqc = ch_multiqc.mix(CALL_VARIANTS.out.stats.map { meta, f -> f })
    }

    // 9. MultiQC
    if (!params.skip_stats) {
        def mqc_config = params.multiqc_config ? file(params.multiqc_config) : []
        MULTIQC(
            ch_multiqc.collect().map { files ->
                [[id: 'multiqc'], files, mqc_config, [], [], []]
            }
        )
    }
}
