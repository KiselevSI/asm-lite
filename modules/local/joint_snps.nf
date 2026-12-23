process JOINT_SNP_MATRIX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/../nf-core/bcftools/mpileup/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(bams), path(bais), path(fasta), path(fai), path(normalized)

    output:
    tuple val(meta), path('*.snp_matrix.tsv'), emit: matrix

    script:
    def bam_args = bams.collect { "'${it}'" }.join(' ')
    def calls = normalized ? "bcftools view -Ou '${normalized}'" : """\
    bcftools mpileup -Ou -f '${fasta}' -q 0 -Q 0 --max-depth 10000 -a AD,DP ${bam_args} \\
        | bcftools call -Ou -m --ploidy 1 -v \\
        | bcftools norm -Ou -f '${fasta}' -m -both"""
    """
    set -o pipefail
    ${calls} \\
        | bcftools view -Ob -v snps -m2 -M2 -i 'QUAL>=20' -o joint.bcf

    {
        printf 'CHROM\\tPOS\\tREF\\tALT\\tQUAL\\tFILTER'
        bcftools query -l joint.bcf | while IFS= read -r sample; do printf '\\t%s' "\$sample"; done
        printf '\\n'
        bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL\\t%FILTER[\\t%GT:%DP:%AD]\\n' joint.bcf
    } > '${meta.id}.snp_matrix.tsv'
    """

    stub:
    """
    printf 'CHROM\\tPOS\\tREF\\tALT\\tQUAL\\tFILTER\\n' > '${meta.id}.snp_matrix.tsv'
    """
}

process READABLE_SNP_MATRIX {
    tag "${meta.id}"
    label 'process_single'

    conda 'conda-forge::python=3.12'
    container 'python:3.12-slim'

    input:
    tuple val(meta), path(matrix)

    output:
    tuple val(meta), path('*.snp_matrix.readable.xlsx'), emit: xlsx

    script:
    """
    make_snp_excel.py '${matrix}' '${meta.id}.snp_matrix.readable.xlsx'
    """
}
