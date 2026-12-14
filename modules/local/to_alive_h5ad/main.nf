// Merge GEX counts + guide assignment into the ALIVE-ready h5ad (bin/to_alive_h5ad.py, docs/alive_schema.md).
// One sample → <id>.h5ad; several samples (samples/counts_dir/assignment lists in the same order) → pooled h5ad.
process TO_ALIVE_H5AD {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/kb-python:0.28.2--pyhdfd78af_2' :
        'quay.io/biocontainers/kb-python:0.28.2--pyhdfd78af_2' }"

    input:
    tuple val(meta), val(samples), path(counts_dir), path(assignment)
    val   keep_nonsingle
    val   provenance

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    tuple val(meta), path("${prefix}.alive_summary.json"), emit: summary
    tuple val("${task.process}"), val('anndata'), eval("python3 -c 'import anndata; print(anndata.__version__)'"), emit: versions_anndata, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def metadata = groovy.json.JsonOutput.toJson(provenance).bytes.encodeBase64().toString()
    def keep = keep_nonsingle ? '--keep-nonsingle' : ''
    def sample_ids = (samples instanceof List ? samples : [samples]).join(' ')
    """
    to_alive_h5ad.py \\
        --counts-dir ${counts_dir} \\
        --assignment ${assignment} \\
        --sample ${sample_ids} \\
        --pipeline-version ${workflow.manifest.version} \\
        --metadata ${metadata} \\
        ${keep} \\
        $args \\
        --out ${prefix}.h5ad
    check_alive_schema.py ${prefix}.h5ad
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad ${prefix}.alive_summary.json
    """
}
