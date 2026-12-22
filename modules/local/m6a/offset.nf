process M6A_OFFSET {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::umi_tools=1.1.4"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/umi_tools:1.1.4--py38hbff2b2d_1' :
        'biocontainers/umi_tools:1.1.4--py38hbff2b2d_1' }"

    input:
    tuple val(meta), path(crosslinks)
    path fasta
    path fai

    output:
    tuple val(meta), path("*.m6a_offset.json"), emit: profile
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    m6a_sites.py \\
        offset \\
        --id ${meta.id} \\
        --crosslinks $crosslinks \\
        --fasta $fasta \\
        --fai $fai \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$( python --version | sed -e "s/Python //g" )
        pysam: \$( python -c "import pysam; print(pysam.__version__)" )
        numpy: \$( python -c "import numpy; print(numpy.__version__)" )
    END_VERSIONS
    """
}
