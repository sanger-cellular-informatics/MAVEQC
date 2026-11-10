# MAVEQC: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

Note that this changelog starts with version 0.3.0.229, as no log was maintained prior to this.

## Unreleased

### Changed
* Primary screen DESeq2 significance calls, plots, summaries and reports now use library-dependent counts. DESeq2 size factors are estimated from synonymous-variant library-dependent counts and applied to the library-dependent count matrix; calls use DESeq2 adjusted p-values and shrunken log2 fold changes.
* Primary DESeq2 result TSVs retain their historical `.all` filenames, but their schema now reflects the library-dependent result (`log2FoldChange`, `padj`, and `stat`) and no longer includes the previous post-hoc adjusted fields. The HTML report explains the library-dependent count source and normalization.
* Removed the duplicate `all_*` result slots, `run_experiment_qc_all_lfc()`, and the `eqc_type` selectors from DESeq2 plot and export methods. These methods now use library-dependent results directly; primary output filenames keep the `.all` suffix for compatibility.

## 0.3.0.229 - [26th August 2026]

### Changed
* Library reads threshold for plasmid QC updated to 50% (screen QC library reads threshold unchanged)
* `sqc_library_per` in config.yaml replaced by separate screen (`screen_sqc_library_per`) and plasmid (`plasmid_sqc_library_per`) variables

### Fixed
* Fixed Docker-in-Docker settings to work with wider GitLab runner updates
