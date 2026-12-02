#!/usr/bin/env nextflow
nextflow.enable.dsl     = 2
/*
* Pipeline parameters
*/
params.input            = null    // CSV: name,unfiltered_rna_bam,rna_fastq[,hla_alleles]
params.consensus_input  = null    // CSV: name,jaffal_consensus,longgf_consensus,hla_alleles
params.include_pvacfuse = false   // run AGFusion + pVACfuse (needs hla_alleles)

include { Jaffal } from './modules/jaffal.nf'
include { LonggfPrep } from './modules/longgf.nf'
include { Longgf } from './modules/longgf.nf'
include { CTAT_LR } from './modules/ctat_lr.nf'
include { Consensus } from './modules/consensus.nf'
include { AGFusion_Jaffal } from './modules/agfusions_jaffal.nf'
include { PvacFuse_Jaffal } from './modules/pvacfuse_jaffal.nf'
include { AGFusion_LongGF } from './modules/agfusions_longgf.nf'
include { PvacFuse_LongGF } from './modules/pvacfuse_longgf.nf'
include { FilterAgfusion_LongGF } from './modules/filter_agfusion_jaffal_proteinfa.nf'

workflow {
    main:
    // ---- Mode and input checks -------------------------------------------
    // Supplying consensus files means "start at pVACfuse", so it switches pVACfuse on.
    def from_consensus = params.consensus_input ? true : false
    def run_pvac       = from_consensus || params.include_pvacfuse.toString() == 'true'

    if (params.input && from_consensus)
        error "Give either --input (run fusion calling) or --consensus_input (start from consensus files), not both."
    if (!params.input && !from_consensus)
        error "Missing input: give --input or --consensus_input."

    // Optional path: empty or missing CSV field -> null; otherwise a checked Path
    def opt_file = { p -> p?.toString()?.trim() ? file(p.toString().trim(), checkIfExists: true) : null }
    def need_hla = { name, hla ->
        if (!hla) error "Sample '${name}': hla_alleles is required with --include_pvacfuse / --consensus_input, but none was given."
        hla
    }

    // Channels that are published; they stay empty for steps that don't run
    def jaffal_out             = channel.empty()
    def longgf_out             = channel.empty()
    def ctat_out               = channel.empty()
    def consensus_out          = channel.empty()
    def jaffal_agfusion_out    = channel.empty()
    def longgf_agfusion_out    = channel.empty()
    def filtered_longgf_out    = channel.empty()
    def jaffal_pvacfuse_out    = channel.empty()
    def longgf_pvacfuse_out    = channel.empty()

    def pvac_jaffal_ch  = channel.empty()
    def pvac_longgf_ch  = channel.empty()
    def alleles_channel = channel.empty()

    if (!from_consensus) {
        // ---- Full run: fusion calling + consensus ------------------------
        // hla_alleles column is optional (may be left empty or omitted)
        // Parse input CSV and create two separate channels 
        input_data = channel
            .fromPath(params.input)
            .splitCsv(header: ['name', 'unfiltered_rna_bam', 'rna_fastq', 'hla_alleles'], sep: ",")
            .filter { row -> row.name != 'name' }      // tolerate a header line
            .map{ row -> tuple(
                row.name,
                file(row.unfiltered_rna_bam, checkIfExists: true),
                file(row.rna_fastq, checkIfExists: true),
                opt_file(row.hla_alleles)
            ) }
        
        // Channel 1: name, RNA-seq BAM
        bam_channel   = input_data.map{ name, unfiltered_rna_bam, rna_fastq, hla_alleles -> tuple(name, unfiltered_rna_bam) }

        // Channel 2: name, RNA-seq FASTQ
        fastq_channel = input_data.map{ name, unfiltered_rna_bam, rna_fastq, hla_alleles -> tuple(name, rna_fastq) }

        //Workflow logic
        //Start by calling with multiple fusion gene calles 
        Jaffal(fastq_channel)
        LonggfPrep(bam_channel)
        Longgf(LonggfPrep.out)
        CTAT_LR(fastq_channel)

        //find consensus between outputs, and filter out only consensus call from within Longgf or Jaffal output
        Consensus(Jaffal.out.join(Longgf.out).join(CTAT_LR.out))

        jaffal_out    = Jaffal.out
        longgf_out    = Longgf.out
        ctat_out      = CTAT_LR.out
        consensus_out = Consensus.out

        // if running with include_pvacfuse and input parameters (not input_consensus) create these channels:
        if (run_pvac) {
            // index 2 = jaffal ..._read_and_classification_filtered_NOnonmalignant
            // index 5 = longgf ..._read_and_classification_filtered_NOnonmalignant
            pvac_jaffal_ch  = Consensus.out.map{ row -> tuple(row[0], row[2]) }
            pvac_longgf_ch  = Consensus.out.map{ row -> tuple(row[0], row[5]) }
            alleles_channel = input_data.map{ name, unfiltered_rna_bam, rna_fastq, hla_alleles -> tuple(name, need_hla(name, hla_alleles)) }
        }
    }
    // if running with include_pvacfuse and input_consensus parameters create these channels:
    else {
        // ---- Start from consensus files ----------------------------------
        consensus_data = channel
            .fromPath(params.consensus_input)
            .splitCsv(header: ['name', 'jaffal_consensus', 'longgf_consensus', 'hla_alleles'], sep: ",")
            .filter { row -> row.name != 'name' }
            .map{ row -> tuple(
                row.name,
                file(row.jaffal_consensus, checkIfExists: true),
                file(row.longgf_consensus, checkIfExists: true),
                need_hla(row.name, opt_file(row.hla_alleles))
            ) }

        pvac_jaffal_ch  = consensus_data.map{ name, jaffal_consensus, longgf_consensus, hla_alleles -> tuple(name, jaffal_consensus) }
        pvac_longgf_ch  = consensus_data.map{ name, jaffal_consensus, longgf_consensus, hla_alleles -> tuple(name, longgf_consensus) }
        alleles_channel = consensus_data.map{ name, jaffal_consensus, longgf_consensus, hla_alleles -> tuple(name, hla_alleles) }
    }
    // ---- AGFusion + pVACfuse (optional) ----------------------------------
    if (run_pvac) {
        AGFusion_Jaffal(pvac_jaffal_ch)
        PvacFuse_Jaffal(AGFusion_Jaffal.out.join(alleles_channel))

        AGFusion_LongGF(pvac_longgf_ch)
        FilterAgfusion_LongGF(AGFusion_LongGF.out)
        longgf_pvacfuse_input_ch = FilterAgfusion_LongGF.out
            .join(alleles_channel)
            .join(PvacFuse_Jaffal.out.map { row -> tuple(row[0], true) })  // wait for this sample's JAFFAL run
            .map { row -> row[0..-2] }                                      // drop the 'true' again
        PvacFuse_LongGF(longgf_pvacfuse_input_ch)

        jaffal_agfusion_out = AGFusion_Jaffal.out
        longgf_agfusion_out = AGFusion_LongGF.out
        filtered_longgf_out = FilterAgfusion_LongGF.out
        jaffal_pvacfuse_out = PvacFuse_Jaffal.out
        longgf_pvacfuse_out = PvacFuse_LongGF.out
    }

    publish:
    jaffal                   = jaffal_out
    longgf                   = longgf_out
    ctat_lr                  = ctat_out
    consensus                = consensus_out
    jaffal_agfusion          = jaffal_agfusion_out
    longgf_agfusion          = longgf_agfusion_out
    filtered_longgf_agfusion = filtered_longgf_out
    jaffal_pvacfuse_neoag    = jaffal_pvacfuse_out
    longgf_pvacfuse_neoag    = longgf_pvacfuse_out
}




output {    

    jaffal              { path { name, jaffal                                   -> "${name}/jaffal" } }
    longgf              { path { name, longgf                                   -> "${name}/longgf" } }
    ctat_lr             { path { name, ctat_tsv, ctat_html                      -> "${name}/ctat_lr" } }
    consensus           { path { name, jaffal_consensus_NOnonmalignant,jaffal_consensus_read_and_classification_filtered_NOnonmalignant, jaffal_breakpoint_consensus_NOnonmalignant, longgf_consensus_NOnonmalignant, longgf_consensus_read_and_classification_filtered_NOnonmalignant, longgf_breakpoint_consensus_NOnonmalignant, ctat_consensus_NOnonmalignant, ctat_consensus_read_and_classification_filtered_NOnonmalignant, ctat_breakpoint_consensus_NOnonmalignant       -> "${name}/${params.consensus_outdir}" } }
    jaffal_agfusion     { path { name, agfusion                                 -> "${name}/agfusion" } }
    longgf_agfusion     { path { name, agfusion                                 -> "${name}/agfusion" } }
    //filtered_jaffal_agfusion    { path { name, agfusion_filtered, problematic_transcripts_report, missing_exons_report -> "${name}/agfusion" } }
    filtered_longgf_agfusion    { path { name, agfusion_filtered, problematic_transcripts_report, missing_exons_report -> "${name}/agfusion" } }
    jaffal_pvacfuse_neoag      { path { name, jaffal_pvacfuse_neoag                           -> "${name}/${params.pvacfuse_outdir}/jaffal" } }
    longgf_pvacfuse_neoag      { path { name, longgf_pvacfuse_neoag                           -> "${name}/${params.pvacfuse_outdir}/longgf" } } 
}