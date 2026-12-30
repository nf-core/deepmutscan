//
// Subworkflow with functionality specific to the nf-core/deepmutscan pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet

    main:

    ch_versions = Channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/deepmutscan ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/deepmutscan/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,                                 // input_workflow
        validate_params,                          // validate_params
        "${projectDir}/nextflow_schema.json",     // parameters_schema
        params.help,                              // help
        params.help_full,                         // help_full
        params.show_hidden,                       // show_hidden
        before_text,                              // before_text
        after_text,                               // after_text
        command,                                  // command
        true                                      // cli_typecast: cast CLI strings for validation
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //
    // samplesheetToList() reads the samplesheet with assets/schema_input.json: every row is
    // validated (FASTQ extensions, both reads present, allowed types, no duplicate
    // sample/type/replicate) and file paths are returned as file objects.
    //
    def samplesheet_rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
        .collect { meta, file1, file2 ->
            def new_meta = [
                id        : "${meta.sample}_${meta.type}_${meta.replicate}_pe".toString(),
                sample    : meta.sample,
                type      : meta.type,
                replicate : meta.replicate as int
            ]
            [ new_meta, [ file1, file2 ] ]
        }

    validateSamplesheet(samplesheet_rows.collect { row -> row[0] })
    validateInputFiles(samplesheet_rows)

    ch_samplesheet = channel.fromList(samplesheet_rows)

    // Emit the samplesheet channel and an empty version channel for use in the workflow
    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Params given on the command line arrive as Strings, so `--fitness false` yields the String
// "false", which is truthy in Groovy - `if (params.fitness)` would switch fitness ON. Values set
// in a config or a -params-file keep their real type. These two helpers accept either shape.
// nf-schema's cast_cli_params only casts for validation; it does not change params itself.
//
def asBool(value) {
    if (value == null) {
        return false
    }
    if (value instanceof Boolean) {
        return value
    }
    return !(value.toString().trim().toLowerCase() in ['false', '0', 'no', 'null', ''])
}

def asInt(value) {
    if (value == null) {
        return null
    }
    if (value instanceof Number) {
        return value as int
    }
    return value.toString().trim() as int
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    readingFrameError()
    customCodonLibraryError()
    tiledFlanksWarning()
}

//
// The constant flanks only have an effect with --sequencing tiled
//
def tiledFlanksWarning() {
    if (params.sequencing != 'tiled' && (params.flank_5prime || params.flank_3prime)) {
        log.warn("'--flank_5prime' and '--flank_3prime' only have an effect with '--sequencing tiled'; they are ignored for '--sequencing ${params.sequencing}'.")
    }
}

//
// Check that --reading_frame covers whole codons and lies within the reference FASTA
//
def readingFrameError() {
    if (!params.reading_frame || !params.fasta) {
        return  // both are required parameters; the schema validation reports them if missing
    }
    def (start, stop) = params.reading_frame.tokenize('-').collect { coord -> coord as long }
    if (start < 1 || stop < start) {
        error("[--reading_frame ${params.reading_frame}] The reading frame must be given as 'start-stop' with 1 <= start <= stop (1-based, inclusive).")
    }
    def length = stop - start + 1
    if (length % 3 != 0) {
        error("[--reading_frame ${params.reading_frame}] The reading frame spans ${length} nucleotides, which is not a multiple of 3. 'start' must be the first nucleotide of the first codon and 'stop' the last nucleotide of the last codon.")
    }
    def fasta_length = fastaSequenceLength(params.fasta)
    if (stop > fasta_length) {
        error("[--reading_frame ${params.reading_frame}] The reading frame ends at nucleotide ${stop}, but the reference sequence in '--fasta' is only ${fasta_length} nucleotides long.")
    }
}

//
// Length of the (first) sequence in a FASTA file, plain or gzipped
//
def fastaSequenceLength(fasta_path) {
    def fasta  = file(fasta_path, checkIfExists: true)
    def stream = fasta.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(fasta.newInputStream()) : fasta.newInputStream()
    def length = 0L
    def n_records = 0
    stream.withReader { reader ->
        reader.eachLine { line ->
            if (line.startsWith('>')) {
                n_records += 1
            } else if (n_records == 1) {
                length += line.trim().length()
            }
        }
    }
    return length
}

//
// '--mutagenesis_type custom' needs a custom codon library
//
def customCodonLibraryError() {
    if (params.mutagenesis_type == 'custom' && !params.custom_codon_library) {
        error("[--mutagenesis_type custom] Please provide the custom codon library with '--custom_codon_library <file.csv>'.")
    }
}

//
// Check the samplesheet as a whole (row-level checks are done by assets/schema_input.json)
//
def validateSamplesheet(metas) {
    // One biological sample per run
    def samples = metas.collect { meta -> meta.sample }.unique()
    if (samples.size() > 1) {
        error("[samplesheet] nf-core/deepmutscan supports one biological sample per run (found: ${samples.join(', ')}). Please split the samplesheet and run the pipeline once per sample.")
    }

    // Fitness estimation pairs input and output libraries by replicate number
    if (asBool(params.fitness)) {
        def input_reps  = metas.findAll { meta -> meta.type == 'input'  }.collect { meta -> meta.replicate }.sort()
        def output_reps = metas.findAll { meta -> meta.type == 'output' }.collect { meta -> meta.replicate }.sort()
        if (!input_reps || !output_reps) {
            error("[--fitness] Fitness estimation needs at least one 'input' and one 'output' library in the samplesheet (found ${input_reps.size()} input and ${output_reps.size()} output).")
        }
        if (input_reps != output_reps) {
            error("[--fitness] The 'input' and 'output' libraries must have the same replicate numbers, as they are paired by replicate (input: ${input_reps.join(', ')}; output: ${output_reps.join(', ')}).")
        }
    }

    // '--error_correction wildtype' needs exactly one wildtype library
    if (params.error_correction == 'wildtype') {
        def n_wildtype = metas.count { meta -> meta.type == 'wildtype' }
        if (n_wildtype == 0) {
            error(
                "[--error_correction wildtype] No 'wildtype' library found in the samplesheet.\n" +
                "  Add a samplesheet row with type 'wildtype' and sample '${samples[0]}' (deep wildtype-only sequencing),\n" +
                "  or use the internal correction instead (default: --error_correction false_doubles),\n" +
                "  or disable error correction with --error_correction none."
            )
        }
        if (n_wildtype > 1) {
            error("[--error_correction wildtype] Found ${n_wildtype} 'wildtype' libraries in the samplesheet; exactly one is supported. Please keep one wildtype library (e.g. the deepest-sequenced one).")
        }
    }
}

//
// Quick start-up checks of the input FASTQ files, before any process runs. Reads only the first
// record of each file, so it takes a moment even for remote files. The complete files are checked
// by RAW_DATA_QC (dms_data_lint) at the start of the workflow. All problems are reported together.
//
def validateInputFiles(rows) {
    def problems = []

    // Each FASTQ file belongs to one library only, and file1 and file2 are different files
    def libraries_per_file = [:]
    rows.each { row ->
        def meta  = row[0]
        def reads = row[1]
        reads.each { fastq ->
            def key = fastq.toUriString()
            libraries_per_file[key] = (libraries_per_file[key] ?: []) + [meta.id]
        }
        if (reads[0].toUriString() == reads[1].toUriString()) {
            problems << "${meta.id}: file1 and file2 are the same file (${reads[0].name})."
        }
    }
    libraries_per_file.each { path, ids ->
        def unique_ids = ids.unique(false)
        if (unique_ids.size() > 1) {
            problems << "${path.tokenize('/')[-1]} is used by more than one library (${unique_ids.join(', ')})."
        }
    }

    // The first record of each file is a valid FASTQ record, and the two files are mates
    rows.each { row ->
        def meta  = row[0]
        def reads = row[1]
        def first = reads.collect { fastq -> firstFastqRecord(fastq) }
        first.eachWithIndex { record, i ->
            if (record.error) {
                problems << "${meta.id}: file${i + 1} ${reads[i].name} ${record.error}"
            }
        }
        def same_file = reads[0].toUriString() == reads[1].toUriString()
        if (!same_file && !first[0].error && !first[1].error) {
            if (first[0].lines == first[1].lines) {
                problems << "${meta.id}: file1 and file2 start with an identical read (${first[0].name}). The same reads seem to be given twice under two file names."
            } else if (first[0].name != first[1].name) {
                problems << "${meta.id}: the first reads of file1 and file2 have different names (${first[0].name} vs ${first[1].name}). Either the mates are not in the same order (re-pair them with 'seqkit pair' (https://github.com/shenwei356/seqkit) or BBTools 'repair.sh' (https://github.com/bbushnell/BBTools)), or the two files do not belong to the same library."
            }
        }
    }

    if (problems) {
        error(
            "[samplesheet] Problems with the input FASTQ files:\n" +
            problems.collect { problem -> "  - ${problem}" }.join('\n') +
            "\n  Please check these files (e.g. re-download or re-copy them and compare checksums) and the samplesheet."
        )
    }
}

//
// First FASTQ record of a file (plain or gzipped): [lines: first 4 lines, name: read name] or
// [error: description of what is wrong]
//
def firstFastqRecord(fastq) {
    def lines = []
    try {
        def raw    = fastq.newInputStream()
        def stream = fastq.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        stream.withReader { reader ->
            (1..4).each { _i ->
                def line = reader.readLine()
                if (line != null) {
                    lines << line
                }
            }
        }
    } catch (java.util.zip.ZipException e) {
        return [error: "is named '.gz' but is not a valid gzip file (${e.message})."]
    } catch (java.io.EOFException _e) {
        return [error: "is empty, or ends before its first read (truncated)."]
    } catch (Exception e) {
        return [error: "could not be read (${e.class.simpleName}: ${e.message})."]
    }
    if (!lines) {
        return [error: "contains no reads."]
    }
    if (!lines[0].startsWith('@')) {
        return [error: "is not in FASTQ format: the first line should start with '@', but starts with '${lines[0].take(20)}'."]
    }
    if (lines.size() < 4 || !lines[2].startsWith('+') || lines[1].length() != lines[3].length()) {
        return [error: "is not in FASTQ format: its first record is incomplete, or the sequence and quality lines differ in length."]
    }
    // Read name without the '@', anything after the first space and a trailing /1 or /2
    def name = lines[0].substring(1).tokenize(' \t')[0].replaceAll('/[12]$', '')
    return [lines: lines, name: name]
}

//
// Results of RAW_DATA_QC (dms_data_lint over each complete read pair): stop the run with one message
// listing every library that failed, otherwise log a short summary
//
def checkFastqReports(rows) {
    def results = rows.collect { row ->
        def meta   = row[0]
        def fields = row[2].text.trim().tokenize('\t')
        [id: meta.id, status: fields[0], detail: fields.size() > 1 ? fields[1] : '']
    }
    // in library order, not in the order the tasks finished
    def failed = results.findAll { result -> result.status != 'PASS' }.sort { result -> result.id }
    if (failed) {
        error(
            "[FASTQ check] ${failed.size()} of ${results.size()} libraries have faulty input FASTQ files:\n" +
            failed.collect { result -> "  - ${result.id}: ${result.detail}" }.join('\n') +
            "\n  Please replace these files (e.g. re-download or re-copy them and compare checksums) and run the pipeline again."
        )
    }
    if (results) {
        log.info("[FASTQ check] The input FASTQ files of all ${results.size()} libraries are complete and consistent.")
    }
    return rows
}

//
// Warn about libraries whose highest base quality (of each FASTQ file's first 10,000 reads, from
// RAW_DATA_QC) is below --base_qual. vsearch raises the qualities of bases that both mates read, but a
// base outside the mates' overlap keeps the instrument's quality: with scores that stop below
// --base_qual (Illumina's binned scores reach Q37 on a NovaSeq 6000), no variant there is counted and
// those positions have no coverage. The run goes on: if the mates overlap over the whole reading
// frame, nothing is lost.
//
def warnLowBaseQuality(rows, base_qual) {
    def low = rows.collect { meta, tsv ->
        def q = tsv.text.trim().tokenize('\t').collect { x -> x as int }
        [id: meta.id, q1: q[0], q2: q[1]]
    }.findAll { r -> r.q1 < base_qual || r.q2 < base_qual }.sort { r -> r.id }
    if (low) {
        def floor = low.collect { r -> Math.min(r.q1, r.q2) }.min()
        log.warn(
            "[Base quality] ${low.size()} of ${rows.size()} libraries have no base quality as high as --base_qual ${base_qual} " +
            "(highest in the first 10,000 reads of file1 / file2):\n" +
            low.collect { r -> "  - ${r.id}: Q${r.q1} / Q${r.q2}" }.join('\n') +
            "\n  Merged reads keep the instrument's qualities outside the overlap of the two mates, so variants there are not counted " +
            "and those positions have no coverage. Unless the mates overlap over the whole reading frame, consider --base_qual ${floor} " +
            "(see the usage docs, Variant counting)." +
            (params.error_correction == 'false_doubles'
                ? " A --base_qual above the instrument's highest quality also makes the false-double error rates too low."
                : "")
        )
    }
    return rows
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // Only the tools this run actually used, so the methods text matches the command line.
    def fd         = params.error_correction == 'false_doubles'
    def signatures = fd && !asBool(params.skip_error_signatures)
    def citations = [
        "Tools used in the workflow included:",
        "dms_data_lint (Stammnitz), which runs the checks of fq lint (St. Jude Rust Labs), and Falco (de Sena Brandine and Smith 2019) for raw read checks and quality control, with ISA-L (Intel) for decompression,",
        "VSEARCH (Rognes et al. 2016) for read-pair merging, with posterior base qualities after Edgar and Flyvbjerg (2015),",
        "bwa-mem3 (Fulcrum Genomics), derived from BWA-MEM2 (Vasimuddin et al. 2019) and BWA-MEM (Li 2013), for alignment,",
        "SAMtools (Danecek et al. 2021) for alignment filtering,",
        "dms_count (Stammnitz and Wehnert) on HTSlib (Bonfield et al. 2021) for variant counting,",
        fd ? "dms-fdmcorrect (Stammnitz) for the false-double-mutant error correction," : "",
        "R (R Core Team) with ggplot2 (Wickham 2016),",
        asBool(params.dimsum) ? "data.table (Barrett et al.)," : "",
        signatures ? "COSMIC mutational signatures (Alexandrov et al. 2020), FFPE signatures (Guo et al. 2022) and SigProfilerMatrixGenerator trinucleotide counts (Bergstrom et al. 2019) for the error spectrum," : "",
        "Python with NumPy (Harris et al. 2020) and pandas (McKinney 2010) for the reports,",
        asBool(params.dimsum) ? "DiMSum (Faure et al. 2020)," : "",
        asBool(params.mutscan) ? "edgeR (Robinson et al. 2010) and limma (Ritchie et al. 2015), following mutscan (Soneson et al. 2023)," : "",
        params.pdb ? "3Dmol.js (Rego and Koes 2015)," : "",
        "MultiQC (Ewels et al. 2016), and nf-co2footprint for the carbon footprint, following Green Algorithms (Lannelongue et al. 2021)."
    ]

    return citations.findAll { entry -> entry != "" }.join(' ').trim()
}

def toolBibliographyText() {
    def fd         = params.error_correction == 'false_doubles'
    def signatures = fd && !asBool(params.skip_error_signatures)
    def references = [
        "<li>Stammnitz MR. dms-data-lint: integrity and format checks of paired-end FASTQ files. URL: https://github.com/MaximilianStammnitz/dms-data-lint</li>",
        "<li>St. Jude Rust Labs. fq: FASTQ file manipulation and validation. URL: https://github.com/stjude-rust-labs/fq</li>",
        "<li>Intel Corporation. ISA-L: Intelligent Storage Acceleration Library. URL: https://github.com/intel/isa-l</li>",
        "<li>de Sena Brandine G, Smith AD. (2019) Falco: high-speed FastQC emulation for quality control of sequencing data. F1000Research, 8, 1874. doi: 10.12688/f1000research.21142.2</li>",
        "<li>Rognes T, Flouri T, Nichols B, Quince C, Mahe F. (2016) VSEARCH: a versatile open source tool for metagenomics. PeerJ, 4, e2584. doi: 10.7717/peerj.2584</li>",
        "<li>Edgar RC, Flyvbjerg H. (2015) Error filtering, pair assembly and error correction for next-generation sequencing reads. Bioinformatics, 31(21), 3476-3482. doi: 10.1093/bioinformatics/btv401</li>",
        "<li>Fulcrum Genomics. bwa-mem3: a short-read aligner derived from bwa-mem2. URL: https://github.com/fg-labs/bwa-mem3</li>",
        "<li>Vasimuddin M, Misra S, Li H, Aluru S. (2019) Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IEEE IPDPS 2019, 314-324. doi: 10.1109/IPDPS.2019.00041</li>",
        "<li>Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997. doi: 10.48550/arXiv.1303.3997</li>",
        "<li>Danecek P, Bonfield JK, Liddle J, et al. (2021) Twelve years of SAMtools and BCFtools. Gigascience, 10(2), giab008. doi: 10.1093/gigascience/giab008</li>",
        "<li>Stammnitz MR, Wehnert B. dms_count: a single-pass variant counter for deep mutational scanning alignments. URL: https://github.com/MaximilianStammnitz/dms-count</li>",
        fd ? "<li>Stammnitz MR. dms-fdmcorrect: sequencing-error correction of deep mutational scanning counts by false double mutants. URL: https://github.com/MaximilianStammnitz/dms-fdmcorrect</li>" : "",
        "<li>Bonfield JK, Marshall J, Danecek P, et al. (2021) HTSlib: C library for reading/writing high-throughput sequencing data. Gigascience, 10(2), giab007. doi: 10.1093/gigascience/giab007</li>",
        "<li>R Core Team. R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing, Vienna, Austria. URL: https://www.R-project.org/</li>",
        "<li>Wickham H. (2016) ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York. ISBN: 978-3-319-24277-4</li>",
        asBool(params.dimsum) ? "<li>Barrett T, Dowle M, Srinivasan A, et al. data.table: Extension of data.frame. R package. URL: https://CRAN.R-project.org/package=data.table</li>" : "",
        signatures ? "<li>Alexandrov LB, Kim J, Haradhvala NJ, et al. (2020) The repertoire of mutational signatures in human cancer. Nature, 578(7793), 94-101. doi: 10.1038/s41586-020-1943-3</li>" : "",
        signatures ? "<li>Guo Q, Lakatos E, Bakir IA, Curtius K, Graham TA, Mustonen V. (2022) The mutational signatures of formalin fixation on the human genome. Nature Communications, 13, 4487. doi: 10.1038/s41467-022-32041-5</li>" : "",
        signatures ? "<li>Bergstrom EN, Huang MN, Mahto U, et al. (2019) SigProfilerMatrixGenerator: a tool for visualizing and exploring patterns of small mutational events. BMC Genomics, 20, 685. doi: 10.1186/s12864-019-6041-2</li>" : "",
        "<li>Harris CR, Millman KJ, van der Walt SJ, et al. (2020) Array programming with NumPy. Nature, 585(7825), 357-362. doi: 10.1038/s41586-020-2649-2</li>",
        "<li>McKinney W. (2010) Data structures for statistical computing in Python. Proceedings of the 9th Python in Science Conference, 56-61. doi: 10.25080/Majora-92bf1922-00a</li>",
        asBool(params.dimsum) ? "<li>Faure AJ, Schmiedel JM, Baeza-Centurion P, Lehner B. (2020) DiMSum: an error model and pipeline for analyzing deep mutational scanning data and diagnosing common experimental pathologies. Genome Biology, 21(1), 207. doi: 10.1186/s13059-020-02091-3</li>" : "",
        asBool(params.mutscan) ? "<li>Robinson MD, McCarthy DJ, Smyth GK. (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics, 26(1), 139-140. doi: 10.1093/bioinformatics/btp616</li>" : "",
        asBool(params.mutscan) ? "<li>Ritchie ME, Phipson B, Wu D, et al. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research, 43(7), e47. doi: 10.1093/nar/gkv007</li>" : "",
        asBool(params.mutscan) ? "<li>Soneson C, Bendel AM, Diss G, Stadler MB. (2023) mutscan - a flexible R package for efficient end-to-end analysis of multiplexed assays of variant effect data. Genome Biology, 24(1), 132. doi: 10.1186/s13059-023-02967-0</li>" : "",
        params.pdb ? "<li>Rego N, Koes D. (2015) 3Dmol.js: molecular visualization with WebGL. Bioinformatics, 31(8), 1322-1324. doi: 10.1093/bioinformatics/btu829</li>" : "",
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Kaller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047-3048. doi: 10.1093/bioinformatics/btw354</li>",
        "<li>Lannelongue L, Grealey J, Inouye M. (2021) Green Algorithms: quantifying the carbon footprint of computation. Advanced Science, 8(12), 2100707. doi: 10.1002/advs.202100707</li>"
    ]

    return references.findAll { entry -> entry != "" }.join(' ').trim()
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
