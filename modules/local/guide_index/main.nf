// Build a kallisto|bustools "kite" feature index from the guide library.
// Every protospacer becomes a feature; kb ref --workflow kite adds all Hamming-distance-1
// variants so one sequencing error in the protospacer still counts.
process GUIDE_INDEX {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/kb-python:0.28.2--pyhdfd78af_2' :
        'quay.io/biocontainers/kb-python:0.28.2--pyhdfd78af_2' }"

    input:
    tuple val(meta), path(guide_library) // CSV: guide_id,target_gene,protospacer[,vector_id]

    output:
    tuple val(meta), path("kite.idx")      , emit: index
    path "t2g.txt"                         , emit: t2g
    path "features.tsv"                    , emit: features   // protospacer <TAB> feature name, as indexed
    path "feature_map.tsv"                 , emit: feature_map // feature name <TAB> guide_id(s) <TAB> target_gene(s)
    path "mismatch.fa"                     , emit: mismatch_fasta
    tuple val("${task.process}"), val('kallistobustools'), eval("kb --version 2>&1 | sed -n 's/kb_python //p'"), emit: versions_kallistobustools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    guide_library.py "${guide_library}"

    kb ref \\
        --workflow kite \\
        -i kite.idx \\
        -g t2g.txt \\
        -f1 mismatch.fa \\
        -t $task.cpus \\
        $args \\
        features.tsv
    """

    stub:
    """
    touch kite.idx t2g.txt features.tsv feature_map.tsv mismatch.fa
    """
}
