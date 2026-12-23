include { JOINT_SNP_MATRIX; READABLE_SNP_MATRIX } from '../../modules/local/joint_snps'

workflow JOINT_SNPS {
    take:
    bam_bai_ref
    normalized_vcfs

    main:
    ch_groups = bam_bai_ref
        .map { meta, bam, bai, fasta, fai ->
            [meta.ref_name, [meta, bam, bai, fasta, fai]]
        }
        .groupTuple()
        .flatMap { ref_name, rows ->
            def by_ref = rows.groupBy { it[0].reference }
            by_ref.collect { ref_path, samples ->
                samples.sort { it[0].id }
                def dir = by_ref.size() == 1 ? ref_name : "${ref_name}/${ref_path.md5()}"
                [[id: ref_name, output_dir: dir], samples]
            }
        }

    def groups = ch_groups.branch { meta, samples ->
        single: samples.size() == 1
        joint: true
    }
    // A one-sample joint call is already available before the per-sample DP filter.
    ch_single = groups.single
        .map { meta, samples -> [samples[0][0], meta] }
        .join(normalized_vcfs)
        .map { sample_meta, meta, vcf -> [meta, [], [], [], [], vcf] }

    ch_joint = groups.joint.map { meta, samples ->
        [meta, samples.collect { it[1] }, samples.collect { it[2] }, samples[0][3], samples[0][4], []]
    }
    JOINT_SNP_MATRIX(ch_joint.mix(ch_single))
    READABLE_SNP_MATRIX(JOINT_SNP_MATRIX.out.matrix)

    emit:
    xlsx = READABLE_SNP_MATRIX.out.xlsx
}
