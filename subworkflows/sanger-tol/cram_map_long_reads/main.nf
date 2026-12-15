include { CRAMALIGN_MINIMAP2ALIGN    } from '../../../modules/sanger-tol/cramalign/minimap2align/main'
include { MINIMAP2_INDEX             } from '../../../modules/nf-core/minimap2/index/main'

include { BAM_SAMTOOLS_MERGE_MARKDUP } from '../bam_samtools_merge_markdup/main'
include { CRAM_MAPPINGPREP           } from '../cram_mappingprep'

workflow CRAM_MAP_LONG_READS {
    take:
    ch_assemblies_cram // Channel [meta, assembly]
    val_cram_chunk_size // integer: Number of CRAM slices per chunk for mapping

    main:
    //
    // Logic: rolling check of assembly meta objects to detect duplicates
    //
    def val_asm_meta_list = Collections.synchronizedSet(new HashSet())

    ch_assemblies_cram.subscribe { meta, _asm, _cram ->
        if (!val_asm_meta_list.add(meta)) {
            error("Error: Duplicate meta object found in `ch_assemblies` in CRAM_MAP_LONG_READS: ${meta}")
        }
    }

    //
    // Logic: split inputs
    //
    ch_inputs = ch_assemblies_cram.multiMap { meta, assembly, cram ->
        assembly: [meta, assembly]
        cram: [meta, cram instanceof List ? cram : [cram]]
    }

    //
    // Subworkflow: Prepare CRAM chunks and readgroups for mapping
    //
    CRAM_MAPPINGPREP(
        ch_inputs.cram,
        val_cram_chunk_size,
    )

    //
    // MODULE: generate minimap2 mmi file
    //
    MINIMAP2_INDEX(ch_inputs.assembly)

    ch_mapping_inputs = CRAM_MAPPINGPREP.out.prepared_cram
        .combine(ch_inputs.assembly, by: 0)
        .combine(MINIMAP2_INDEX.out.index, by: 0)
        .multiMap { meta, rg, cram, crai, chunkn, slices, assembly, index ->
            cram: [meta, cram, crai, rg]
            reference: [meta, index, assembly]
            slices: [chunkn, slices]
        }

    CRAMALIGN_MINIMAP2ALIGN(
        ch_mapping_inputs.cram,
        ch_mapping_inputs.reference,
        ch_mapping_inputs.slices,
    )

    //
    // Logic: Prepare input for merging bams.
    //        We use the ch_n_cram_chunks to set a groupKey so that
    //        we emit groups downstream ASAP once all bams have been made
    //
    ch_merge_input = CRAMALIGN_MINIMAP2ALIGN.out.bam
        .combine(CRAM_MAPPINGPREP.out.n_cram_chunks, by: 0)
        .map { meta, bam, n_chunks ->
            def key = groupKey(meta, n_chunks)
            [key, bam]
        }
        .groupTuple(by: 0)
        .map { key, bam -> [key.target, bam.sort { b -> b.getName() }] } // Get meta back out of groupKey

    //
    // Subworkflow: merge BAM files and mark duplicates
    //
    BAM_SAMTOOLS_MERGE_MARKDUP(
        ch_merge_input,
        ch_inputs.assembly,
        false,
    )

    emit:
    bam       = BAM_SAMTOOLS_MERGE_MARKDUP.out.bam
    bam_index = BAM_SAMTOOLS_MERGE_MARKDUP.out.bam_index
}
