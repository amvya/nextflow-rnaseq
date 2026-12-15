nextflow.enable.types = true

// Build a Salmon index from the reference transcript sequences.
process salmonIndex {
    conda "${projectDir}/envs/powb-salmon.yml"
    cpus 8

    input:
        // FASTA file containing the reference transcripts.
        refTrans: Path

    output:
        // Directory containing the completed Salmon index.
        file("indexDir")

    script:
        """salmon index --no-clip \
                        --threads ${task.cpus} \
                        --transcripts $refTrans \
                        --index indexDir
        """
}

// Filter paired-end reads and generate fastp HTML and JSON reports.
process filterReads {
    conda "${projectDir}/envs/powb-fastp.yml"
    cpus 8

    input:
        // Replicate name and the matching R1/R2 FASTQ files.
        record(repName: String, reads1: Path, reads2: Path)

    output:
        // Replicate name, filtered FASTQ files, and fastp reports.
        record(
            repName: repName,
            freads1: file("freads/${reads1.name}"),
            freads2: file("freads/${reads2.name}"),
            reports: files("reports/${repName}.{html,json}")
        )

    script:
        """mkdir -p freads reports
           fastp --thread ${task.cpus} \
                 --in1 $reads1 \
                 --in2 $reads2 \
                 --out1 freads/${reads1} \
                 --out2 freads/${reads2} \
                 --html reports/${repName}.html \
                 --json reports/${repName}.json \
                 --average_qual 30 \
                 --length_required 20 \
                 --cut_mean_quality 30 \
                 --cut_front \
                 --cut_tail
        """
}

// Quantify transcript abundance for each biological replicate with Salmon.
process salmonQuant {
    conda "${projectDir}/envs/powb-salmon.yml"
    cpus 16

    input:
        // Sequencing library type, such as ISR for the provided reads.
        libType: String
        // Salmon index used for quantification.
        indexDir: Path
        // Replicate name and its filtered paired-end reads.
        record(repName: String, freads1: Path, freads2: Path)

    output:
        // Directory containing quant.sf and other Salmon quantification output.
        file(repName)

    script:
        """salmon quant --threads ${task.cpus} \
                        --libType ${libType} \
                        --index ${indexDir} \
                        --mates1 ${freads1} \
                        --mates2 ${freads2} \
                        --output ${repName}
        """
}

// Merge the NumReads column from all replicate quantification directories.
process salmonQuantMerge {
    conda "${projectDir}/envs/powb-salmon.yml"

    input:
        // Sorted list of replicate quantification directories.
        quantDirs: List<Path>

    output:
        // Single tab-separated table containing merged read counts.
        file('numreads_merged.tsv')

    script:
        """salmon quantmerge --quants ${quantDirs.join(' ')} \
                             --names ${quantDirs.collect() { it.name }.join(' ') } \
                             --column NumReads \
                             --output numreads_merged.tsv
        """
}

// Create metadata linking each experimental group and replicate to its quantification directory.
process quantMetadata {
    input:
        // Regex extracting the replicate name from a quantification directory name.
        repNameRegex: String
        // Regex extracting the experimental group name from a quantification directory name.
        groupNameRegex: String
        // Quantification directories for all replicates.
        quantDirs: List<Path>

    output:
        // Metadata table consumed by DESeq2 through tximport.
        file("quant_metadata.tsv")

    exec:
        // Write metadata next to the Nextflow process work directory.
        def metadata = task.workDir.resolve('quant_metadata.tsv')
        metadata << 'groupName\trepName\tquantDir\n'

        quantDirs.each { path ->
            // Extract the replicate and group names from the directory name.
            def repName = (path.simpleName =~ repNameRegex)[0][1]
            def groupName = (path.simpleName =~ groupNameRegex)[0][1]
            metadata << "${groupName}\t${repName}\t${path.name}\n"
        }
}

// Perform differential gene expression analysis with DESeq2.
process calculateDGE {
    conda "${projectDir}/envs/powb-deseq2.yml"

    input:
        // FDR threshold used by DESeq2.
        alpha: Float
        // Experimental group used as the reference for fold-change calculations.
        refGroup: String
        // Metadata table describing groups, replicates, and quantification paths.
        metadata: Path
        // Salmon quantification directories used to import transcript counts.
        quantDirs: List<Path>

    output:
        // Tab-separated DESeq2 results table.
        file('dge.tsv')

    script:
        // The dge.r template is populated with the process parameters.
        template "dge.r"
}

// Create a volcano plot from the differential expression results.
process plotResults {
    conda "${projectDir}/envs/powb-python.yml"

    input:
        // FDR threshold used to classify significant genes.
        alpha: Float
        // Absolute log2 fold-change threshold used to classify significant genes.
        lfcCutOff: Float
        // DESeq2 differential expression table.
        dgeTable: Path

    output:
        // PNG image containing the volcano plot.
        file("dgeplot.png")

    script:
        // The dgeplot.py template is populated with the process parameters.
        template "dgeplot.py"
}

workflow {
    main:
        // Build the Salmon index from the configured reference FASTA.
        indexDir_ch = salmonIndex(file(params.refTrans))

        // Discover R1 FASTQ files and pair each one with its R2 counterpart.
        reads_ch = channel.fromPath(params.reads).map { path ->
            // Extract a replicate name such as rn_wt_lg_1.
            def repName = (path.SimpleName =~ params.repNameRegex)[0][1]

            record(
                repName: repName,
                reads1: file(path),
                reads2: file(path.toString().replace('_R1', '_R2'))
            )
        }

        // Quality-filter reads and collect fastp reports separately.
        freads_ch = filterReads(reads_ch)
        reports_ch = freads_ch.map { rec -> rec.reports }

        // Remove report files from the record before Salmon quantification.
        freads_ch = freads_ch.map { rec ->
            record(
                repName: rec.repName,
                freads1: rec.freads1,
                freads2: rec.freads2
            )
        }

        // Quantify every replicate and collect the result directories as a sorted list.
        quantDirs_ch = salmonQuant(params.libType, indexDir_ch, freads_ch).collect()
            .map { paths -> paths.sort { path -> path.simpleName } }

        // Merge Salmon NumReads values across all replicate directories.
        numReadsMerged_ch = salmonQuantMerge(quantDirs_ch)

        // Generate sample metadata for DESeq2.
        metadata_ch = quantMetadata(
            params.repNameRegex,
            params.groupNameRegex,
            quantDirs_ch
        )

        // Calculate differential gene expression relative to the reference group.
        dge_ch = calculateDGE(
            params.alpha,
            params.refGroup,
            metadata_ch,
            quantDirs_ch
        )

        // Plot the DESeq2 output and publish the resulting channels.
        plot_ch = plotResults(params.alpha, params.lfcCutOff, dge_ch).view()

        publish:
            plot = plot_ch
            dge = dge_ch
            num_mer = numReadsMerged_ch
            reports = reports_ch
}

// Configure the directories used for published workflow outputs.
output {
    plot {
        path 'dge_plot'
    }
    dge {
        path 'dge'
    }
    num_mer {
        path 'merge'
    }
    reports {
        path 'reports'
    }
}
