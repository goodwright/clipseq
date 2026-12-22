process M6A_QC {
    label 'process_single'

    conda "bioconda::umi_tools=1.1.4"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/umi_tools:1.1.4--py38hbff2b2d_1' :
        'biocontainers/umi_tools:1.1.4--py38hbff2b2d_1' }"

    input:
    path('cims/*')
    path('offsets/*')
    path('sites/*')

    output:
    path "*_mqc.{tsv,json}", emit: mqc
    path "versions.yml"    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    m6a_sites.py \\
        qc \\
        --cims cims/* \\
        --offsets offsets/* \\
        --sites sites/* \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$( python --version | sed -e "s/Python //g" )
        pysam: \$( python -c "import pysam; print(pysam.__version__)" )
        numpy: \$( python -c "import numpy; print(numpy.__version__)" )
    END_VERSIONS
    """
}
