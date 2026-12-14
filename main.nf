nextflow.enable.types = true


process salmonIndex {
    conda "${projectDir}/envs/powb-salmon.yml"
    cpus 8
    
    input:
        refTrans: Path
    output:
        file( "indexDir" )
    script:
        """salmon index --no-clip \
                        --threads ${task.cpus} \
                        --transcripts $refTrans \
                        --index indexDir
        """
}

process filterReads {
    conda "${projectDir}/envs/powb-fastp.yml"
    cpus 8
    
    input:
        record( repName: String, reads1: Path, reads2: Path )
    output:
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

process salmonQuant {
    conda "${projectDir}/envs/powb-salmon.yml"
    cpus 16
    
    input:
        libType: String
        indexDir: Path
        record( repName: String, freads1: Path, freads2: Path)
    
    output:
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

process salmonQuantMerge {
    conda "${projectDir}/envs/powb-salmon.yml"
    
    input:
        quantDirs: List<Path>
    output:
        file('numreads_merged.tsv')
    script:
        """salmon quantmerge --quants ${quantDirs.join(' ')} \
                             --names ${quantDirs.collect() { it.name }.join(' ') } \
                             --column NumReads \
                             --output numreads_merged.tsv
        """
}

process quantMetadata {
    input:
        repNameRegex: String
        groupNameRegex: String
        quantDirs: List<Path>
    output:
        file( "quant_metadata.tsv" )
    exec:
        def metadata = task.workDir.resolve('quant_metadata.tsv')
        metadata << 'groupName\trepName\tquantDir\n'
        quantDirs.each { path ->
            def repName = (path.simpleName =~ repNameRegex)[0][1]
            def groupName = (path.simpleName =~ groupNameRegex)[0][1]
            metadata << "${groupName}\t${repName}\t${path.name}\n"
        }
}

process calculateDGE {
    conda "${projectDir}/envs/powb-deseq2.yml"
    
    input:
        alpha: Float
        refGroup: String
        metadata: Path
        quantDirs: List<Path>
        
    output:
        file('dge.tsv')
        
    script:
        template "dge.r"
}

process plotResults {
    conda "${projectDir}/envs/powb-python.yml"
    
    input:
        alpha: Float
        lfcCutOff: Float
        dgeTable: Path
    output:
        file( "dgeplot.png" )
    script:
        template "dgeplot.py"
}

workflow {
    main:
        indexDir_ch = salmonIndex( file(params.refTrans) )
        
        reads_ch = channel.fromPath( params.reads ).map{ path ->
            def repName = (path.SimpleName =~ params.repNameRegex)[0][1]
            record(
                repName: repName,
                reads1: file( path ),
                reads2: file( path.toString().replace('_R1', '_R2') )
                )
        }
        freads_ch = filterReads( reads_ch )
        reports_ch = freads_ch.map { rec-> rec.reports }
        freads_ch = freads_ch.map { rec ->
            record(
                repName: rec.repName,
                freads1: rec.freads1,
                freads2: rec.freads2
            )
        }
        quantDirs_ch = salmonQuant(params.libType, indexDir_ch, freads_ch).collect()
        .map { paths -> paths.sort{ path -> path.simpleName } }
        numReadsMerged_ch = salmonQuantMerge(quantDirs_ch)
        metadata_ch = quantMetadata(params.repNameRegex, params.groupNameRegex, quantDirs_ch)
        dge_ch = calculateDGE(params.alpha, params.refGroup ,metadata_ch, quantDirs_ch)
        plot_ch = plotResults(params.alpha, params.lfcCutOff, dge_ch).view()
        
        publish:
            plot = plot_ch
            dge = dge_ch
            num_mer = numReadsMerged_ch
            reports = reports_ch
}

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

















