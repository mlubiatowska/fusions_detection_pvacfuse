# Fusion Gene consensus calling and neoantigen prediction
## Pipeline for fusion calling in myeloma samples
This pipeline:
1. **Performs fusion calling**: Runs JAFFAL, LongGF, and CTAT-LR on long-read sequencing data 
2. **Performs consensus calling**: Requires a fusion between the same 2 genes to be called by at least 2 callers.
3. **Performs fusion gene annotation**: Parses filtered, consensus calls in format of JAFFAL and LongGF to AGFusion.
4. **Runs neoantigen prediction**: Parses AGFusion outputs to pVACfuse. 

Different fragments of this pipeline can be run:
| **Full run** | **Fusion calling** | **Annotation and neoantigen prediction** |
|---|---|---|
| Steps 1-4 | Steps 1-2 | Steps 3-4 |

The pipeline supports optional AGFusion/pVACfuse for the JAFFAL and LongGF filtered consensus outputs; CTAT-LR is used for consensus but is not sent to those tools.
This version does not output AGFusion annotation or pVACfuse results for CTAT-LR output format due to lack of compatibility between tools - this can be overcome later.

![Pipeline metro map](./fusion_metro_map.png)

### INPUTS: 
Input is a CSV file in which each row contains sample name and paths to required files.

For full run or fusion gene and consensus calling:
- Sample name,
- RNAseq BAM (this should be unfiltered, and secondary and supplementary alignemnts should be kept for LongGF), 
- RNAseq FASTQ,
- HLA-LA output (optional for fusion calling alone, required when full run)

For fusion gene annotation and neoantigen prediction run:
- Sample name,
- JAFFAL output,
- LongGF output,
- HLA-LA output (required)

### OUTPUTS: 
1. JAFFAL, LongGF, and CTAT-LR output files with fusion genes, 
2. consensus fusions in JAFFAL, LongGF (lines starting with ^GF for AGFUsion input) and CTAT-LR formats. Consensus required between mininimum 2 tools:
    - `(jaffal/longgf/ctat)_consensus_NOnonmalignant.csv`: after filtering out the recurrent nonmalingant fusions , JAFFAL calls clasified as 'PotentialTransSplicing' and 'PotentialReadThrough', fusions between 2 genes with the same names (includes IGH:IGH, IGL:IGL, IGK:IGK)
    - `(jaffal/longgf/ctat)__consensus_read_and_classification_filtered_NOnonmalignant.csv`: Additional quality filtering preceeds consensus calling as above. JAFFAL must meet the read threshold and be HighConfidence classification (fusion breakpoint must align to the exon boundary, fusion must be present in less than 20 GTEx tissues OR present in COSMIC, min 10kb distance, no mitochondrial genes); LongGF and CTAT-LR each have to meet the read-support threshold. Read-support threshold is defined by `--min_read_count`. 
    - `(jaffal/longgf/ctat)_breakpoint_consensus_NOnonmalignant.csv`: Same as above, but fusion gene calls with fusion breakpoint position agreement between any 2 callers, with both breakpoints within `--breakpoint_tolerance`
3. AGFusion annotations from `(jaffal/longgf)_consensus_read_and_classification_filtered_NOnonmalignant.csv` (JAFFAL and LongGF (NOT CTAT-LR) outputs after consensus and quality filtering)
4. pVAFfuse output from AGFusion

**NOTE**: JAFFAL, CTAT-LR, and LongGF formats will not include exactly the same fusions, since the breakpoint called by each tool will differ. This is why AGFusion and pVACfuse is run on outputs in both formats, attempting to preserve most of the possible fusion neoantigen configuarations.
**NOTE2**: all consensus calling outputs are saved, but only the 2nd one is passed further to AGFusion and pVACFuse. This is because adding breakpoint agreement of 3bp filters out few genes, and the ones that are filtered out were shown to be true fusions. 

## Running the pipeline 
### Command - example use
```
nextflow pull https://github.com/mlubiatowska/fusions_detection_pvacfuse.git -r main
nextflow run https://github.com/mlubiatowska/fusions_detection_pvacfuse.git -r main \
    --input sample_file_paths.csv \
    --outdir output \
    --min_read_count 3 \
    --breakpoint_tolerance 3 \
    --consensus_outdir consensus_ensembl115 \
    --nonmalignant_fusions_path fusions.csv \
    -c <path to custom config file>
```

### Parameters:
| Parameter | Version of run | Description |
|---|---|---|
| `--input` | Fusion calling, full run | CSV file with data for all sampes (no header). Each row should be 1 sample and must contain: name,unfiltered_rna_bam,rna_fastq[,hla_alleles]. hla_alleles is optional for fusion calling alone, but required for full run |
| `--consensus_input` | Annotation and neoantigen prediction (NOT fusion gene calling) | CSV file with data for all sampes (no header). Input in JAFFAL and LongGF format, bypassing fusion calling and consensus. Each row should be 1 sample and must contain: input name,jaffal_consensus,longgf_consensus,hla_alleles |
| `--outdir` | Always required | path to output directory. Sub-derectories for each sample_name will be created there |
| `--min_read_count` | Fusion calling, full run | minimum number of fusion gene supporting reads in JAFFAL and LongGF. Recommended: 3 |
| `--breakpoint_tolerance` | Fusion calling, full run | maximum distance between breakpoint in JAFFAL and LongGF. Recommended: 3 |
| `--consensus_outdir` | Fusion calling, full run | name of directories that contain consensus output (will be saved under directory with sample name) |
| `--nonmalignant_fusions_path` | Fusion calling, full run | path to recurrent non-malignant fusions to be filtered out (downloaded from Babiceanu et al Nucleic Acids Res 2016) |
| `--include_pvacfuse` | Full run, Annotation and neoantigen prediction | argument to run AGFusion (fusion annotation) and pVACfuse (neoantigen prediction). Can be added after fusion prediction has been run using nextflow parameter |
| `--pvacfuse_outdir` | Full run, Annotation and neoantigen prediction | name of directories that contain pvafuse output (will be saved under directory with sample name) |
| `-c` | Always required | path to nextflow.config. This should be build based on nexflow.config example in the pipeline. |

## Additional info about the pipeline 
### Tools 
Consensus called based on gene names and their order in fusion candidates. Fusion calling using:
- JAFFAL (long read version of JAFFA) v2.5 with GENCODE v49 database
- LongGF v0.1.2 with gencode.v49.chr_patch_hapl_scaff.annotation.gtf,
- CTAT-LR v1.6.1 - currently with gencode v44 - custom library for version 49 is in the making 
- AGFusion with Ensembl release 115 database (loaded with SciPy-bundle/2023.11-gfbf-2023b)
- pVACtools v6.0.5
- SAMtools/1.11 (for name-sorting the BAM files for LongGF input)
- R v4.5.2 with tidyverse v2.0.0