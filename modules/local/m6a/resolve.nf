process M6A_RESOLVE_OFFSETS {
    label 'process_single'

    conda "bioconda::umi_tools=1.1.4"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/umi_tools:1.1.4--py38hbff2b2d_1' :
        'biocontainers/umi_tools:1.1.4--py38hbff2b2d_1' }"

    input:
    path('offsets/*')
    val mode

    output:
    path "m6a_offsets.tsv", emit: offsets
    path "versions.yml"   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    m6a_sites.py \\
        resolve \\
        --mode $mode \\
        $args \\
        offsets/*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$( python --version | sed -e "s/Python //g" )
        pysam: \$( python -c "import pysam; print(pysam.__version__)" )
        numpy: \$( python -c "import numpy; print(numpy.__version__)" )
    END_VERSIONS
    """
}
