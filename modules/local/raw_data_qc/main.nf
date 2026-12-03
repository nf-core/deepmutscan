process RAW_DATA_QC {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ff/ffcad9a7a34c79027c2eb76c32e8e2e76e4542672856eb04e1a55759547b39cb/data'
        : 'community.wave.seqera.io/library/dms-data-lint_falco:51852aeb4974dcb8'}"

    input:
    tuple val(meta), path(reads, arity: '2')

    output:
    tuple val(meta), path("*.fastq_check.tsv")                     , emit: report
    tuple val(meta), path("*_fastqc_data.txt")                     , emit: data, optional: true
    tuple val(meta), path("*_falco_report.html")                   , emit: html, optional: true
    tuple val(meta), path("*_falco_summary.txt")                   , emit: summary, optional: true
    tuple val(meta), path("*.max_base_qual.tsv")                   , emit: max_base_qual, optional: true
    tuple val("${task.process}"), val('dms_data_lint'), eval("dms_data_lint --version | sed 's/^dms_data_lint //; s/ (.*//'"), emit: versions_dms_data_lint, topic: versions
    tuple val("${task.process}"), val('isa-l'), eval("dms_data_lint --version | sed 's/.*isa-l //; s/)//'"), emit: versions_isal, topic: versions
    tuple val("${task.process}"), val('falco'), eval("falco --version 2>&1 | head -n1 | sed 's/^[^0-9]*//'"), emit: versions_falco, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args  ?: ''
    def args2  = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def r1     = reads[0]
    def r2     = reads[1]
    // Falco reports carry the file name; the reads are linked as <prefix>_1/_2 (as nf-core's FastQC
    // module renames them), so MultiQC shows one sample per library and mate
    def ext1   = r1.name.endsWith('.gz') ? '.fastq.gz' : '.fastq'
    def ext2   = r2.name.endsWith('.gz') ? '.fastq.gz' : '.fastq'
    """
    # Raw data QC of one paired-end library in one task: dms_data_lint (the two files are intact and
    # consistent; the run stops if any library fails) and Falco (the FastQC report, in C++).
    #
    # dms_data_lint reads both files completely, checking the checksum and length of every gzip
    # member, and checks every record: the FASTQ format, equal read numbers, matching read names in
    # the same order and no read name twice. Its checks and messages are those of fq lint 0.12.0
    # (default settings), at about a seventh of the time: ISA-L decompression, one thread per file.
    # Empty files, and the same file given twice, are caught before this, at start-up
    # (validateInputFiles). The task never fails: it writes PASS or FAIL with a plain-language reason
    # to ${prefix}.fastq_check.tsv, and the workflow stops with one message that lists every library
    # that failed.
    #
    # For a pair that passes, dms_data_lint also writes the highest base quality (Phred+33) of each
    # file among its first 10,000 reads, for the workflow's warning when it is below --base_qual:
    # outside the overlap of the two mates, a merged read keeps the instrument's qualities, so on an
    # instrument whose scores stop below --base_qual (Illumina's binned scores: Q37 on a NovaSeq 6000)
    # none of those bases is counted. Binned scores reach their top within the first reads.
    status=0
    dms_data_lint ${args} --max-base-qual ${prefix}.max_base_qual.tsv ${r1} ${r2} > /dev/null 2> lint.log || status=\$?
    cat lint.log >&2

    # dms_data_lint's message: one line, after which it stops
    detail=\$(grep -v '^dms_data_lint: ' lint.log | head -n 1 || true)

    if [ "\$status" -ne 0 ]; then
        if grep -q '^Error: I/O error in ' lint.log; then
            # The message names the file that cannot be read or decompressed
            broken=\$(sed -n 's|^Error: I/O error in \\([^:]*\\): .*|\\1|p' lint.log | head -n 1)
            result="FAIL\tcorrupted, truncated or not gzip-compressed file: \${broken:-file1 or file2} (\$detail)"
        elif grep -q 'r1-src unexpectedly ended' lint.log; then
            result="FAIL\tfile1 (${r1}) has fewer reads than file2 (${r2}): one of them is incomplete, or they are not mates"
        elif grep -q 'r2-src unexpectedly ended' lint.log; then
            result="FAIL\tfile2 (${r2}) has fewer reads than file1 (${r1}): one of them is incomplete, or they are not mates"
        elif grep -q '\\[P001\\]' lint.log; then
            result="FAIL\tread names of file1 and file2 do not match (\$detail). vsearch pairs reads by position, so the mates must be in the same order. If both files contain the same reads in a different order (e.g. lanes concatenated in a different order), re-pair them with 'seqkit pair' (https://github.com/shenwei356/seqkit) or BBTools 'repair.sh' (https://github.com/bbushnell/BBTools); otherwise check that the two files belong to the same library"
        elif grep -q -E '\\[S[0-9]+\\]' lint.log; then
            result="FAIL\tmalformed FASTQ record (\$detail)"
        else
            result="FAIL\tdms_data_lint failed (\$detail)"
        fi
    else
        result="PASS\tcomplete and consistent"
    fi
    printf '%b\\n' "\$result" > ${prefix}.fastq_check.tsv

    # Falco (de Sena Brandine & Smith 2019) computes FastQC's modules and writes FastQC's
    # fastqc_data.txt, which MultiQC reads as it reads FastQC's (its section is named Falco), at a
    # fraction of FastQC's cost: 1.4 instead of 14.5 CPU s per 1.2 M reads, 14 MB instead of 0.6 GB.
    # Only files that passed dms_data_lint are analysed. The two mates run side by side, one thread
    # each: with more threads per file, the per-tile section of fastqc_data.txt varies from run to run.
    # --groups (ext.args2) bins positions after the first 9 bp, as FastQC does by default.
    #
    # Falco 2.0.3 grades two modules against cutoffs in the wrong units (smithlabcode/falco#145, fix in #146):
    # overrepresented sequences and adapter content can read PASS where FastQC's cutoffs give WARN or
    # FAIL. The values themselves, and the plots, are right.
    if [ "\$status" -eq 0 ]; then
        mkdir falco_input
        ln -s ../${r1} falco_input/${prefix}_1${ext1}
        ln -s ../${r2} falco_input/${prefix}_2${ext2}
        falco -t 1 $args2 -o falco_output falco_input/${prefix}_1${ext1} &
        falco_1=\$!
        falco -t 1 $args2 -o falco_output falco_input/${prefix}_2${ext2} &
        falco_2=\$!
        wait \$falco_1
        wait \$falco_2

        # Falco 2.0.3 writes its version line as "##Falco 2.0.3"; MultiQC expects a tab there to show
        # the section as Falco, with its version
        for mate in 1 2; do
            sed '1s/^##Falco /##Falco\t/' falco_output/${prefix}_\${mate}/fastqc_data.txt > ${prefix}_\${mate}_fastqc_data.txt
            mv falco_output/${prefix}_\${mate}/fastqc_report.html ${prefix}_\${mate}_falco_report.html
            mv falco_output/${prefix}_\${mate}/summary.txt ${prefix}_\${mate}_falco_summary.txt
        done
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'PASS\\tstub\\n' > ${prefix}.fastq_check.tsv
    printf '41\\t41\\n' > ${prefix}.max_base_qual.tsv
    for mate in 1 2; do
        touch ${prefix}_\${mate}_fastqc_data.txt ${prefix}_\${mate}_falco_report.html ${prefix}_\${mate}_falco_summary.txt
    done
    """
}
