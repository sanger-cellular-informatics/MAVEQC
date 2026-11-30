test_that("qcout_samqc_accepted sets threshold using qc_type", {

    # Shared set-up for plasmid and screen test
    out_dir <- withr::local_tempdir()

    sample <- methods::new(
        "SGE",
        sample = "sample1",
        libname = "test_library"
    )

    object <- methods::new(
        "sampleQC",
        cutoffs = data.frame(
            per_library_reads_screen = 0.4,
            per_library_reads_plasmid = 0.5
        ),
        samples = list(sample),
        samples_meta = data.frame(
            sample_info = "sample1_info",
            transcript_id = "ENST01",
            exon_num = "1"
        ),
        stats = data.frame( 
            per_library_reads = 0.45,
            per_ref_reads = 0.1,
            per_pam_reads = 0.1,
            per_unmapped_reads = 0.35,
            qcpass_library_per = TRUE,
            row.names = "sample1"
        )
    )

    # Screen test
    qcout_samqc_accepted(
        object,
        qc_type = "screen",
        out_dir = out_dir
    )
    screen_output <- read.delim(
        file.path(out_dir, "sample_qc_stats_accepted.tsv"),
        check.names = FALSE
    )
    expect_equal(screen_output[["Pass Threshold (%)"]], 40)

    # Plasmid test
    qcout_samqc_accepted(
        object,
        qc_type = "plasmid",
        out_dir = out_dir
    )
    plasmid_output <- read.delim(
        file.path(out_dir, "sample_qc_stats_accepted.tsv"),
        check.names = FALSE
    )
    expect_equal(plasmid_output[["Pass Threshold (%)"]], 50)
})

test_that("qcout_expqc_deseq writes the primary DESeq2 result table and summary", {
    out_dir <- withr::local_tempdir()
    comparison <- "condition_Day15_vs_Day4"
    primary_results <- data.table::data.table(
        oligo_name = c("variant_1", "variant_2", "variant_3"),
        position = c(101, 102, 103),
        consequence = rep("Missense_Variant", 3),
        log2FoldChange = c(-6.5, 0.2, 1.5),
        padj = c(0.001, 0.8, 0.002),
        stat = c("depleted", "no impact", "enriched"),
        sequence = c("AAAA", "CCCC", "GGGG")
    )
    expqc <- methods::new(
        "experimentQC",
        comparisons = list(comparison),
        lib_deseq_res_anno = list(primary_results)
    )

    qcout_expqc_deseq(expqc, out_dir = out_dir)

    result_path <- file.path(
        out_dir,
        paste0("experiment_qc_deseq_fc.", comparison, ".lib.tsv")
    )
    summary_path <- file.path(
        out_dir,
        paste0("experiment_qc_deseq_fc.", comparison, ".lib_sum.tsv")
    )
    expect_true(file.exists(result_path))
    expect_true(file.exists(summary_path))

    output_results <- read.delim(result_path, check.names = FALSE)
    expect_identical(names(output_results), names(primary_results))
    expect_identical(output_results$sequence, primary_results$sequence)
    expect_equal(output_results$log2FoldChange, primary_results$log2FoldChange)
    expect_equal(output_results$padj, primary_results$padj)
    expect_identical(output_results$stat, primary_results$stat)

    output_summary <- read.delim(summary_path, check.names = FALSE)
    expect_identical(output_summary$consequence, "Missense_Variant")
    expect_equal(output_summary$`number of depleted`, 1)
    expect_equal(output_summary$`number of no impact`, 1)
    expect_equal(output_summary$`number of enriched`, 1)
    expect_equal(output_summary$`total number`, 3)
    expect_equal(output_summary$`total number of outside range`, 1)
})
