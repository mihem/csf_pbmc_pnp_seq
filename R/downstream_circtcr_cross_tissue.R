prepare_circtcr_cross_tissue <- function(localization, tcr_contigs, sc_tcr, enrichment_config) {
  mapping <- tibble::tibble(
    library = c("GM_SN", "SN05", "SN06", "SN16"),
    patient = c("P18", "P28", "P29", "P38")
  )
  patients <- mapping$patient
  # Use the accepted localization calls directly: do not reapply the historical
  # TRUST4 extractor's V-gene, CDR3-length or end-motif filters to CIRC-TCR.
  sural <- localization$calls |>
    dplyr::filter(.data$method == "CIRC / TRUST4", .data$lineage == "T",
                  !is.na(.data$cell_id), .data$called_gex) |>
    dplyr::inner_join(mapping, by = "library", relationship = "many-to-one") |>
    dplyr::mutate(
      tissue = "Sural", source = "CIRC-TCR / TRUST4",
      clonotype = .data$cdr3, immune_subcluster = as.character(.data$ic_cluster),
      support_count = .data$reads, support_unit = "UMI-aware TRUST4 count"
    ) |>
    dplyr::distinct(.data$patient, .data$cell_id, .data$chain, .data$clonotype, .keep_all = TRUE)
  expected <- localization$grid |>
    dplyr::filter(.data$method == "CIRC / TRUST4", .data$quality == "All productive",
                  .data$lineage == "T", .data$detected) |>
    dplyr::pull(cell_id)
  stopifnot(setequal(sural$cell_id, expected),
            setequal(unique(sural$library), mapping$library),
            all(sural$chain %in% c("TRA", "TRB")),
            !anyDuplicated(sural[c("patient", "cell_id", "chain", "clonotype")]))

  alpha_cells <- dplyr::bind_rows(
    extract_csf_pbmc_tra(tcr_contigs, patients),
    dplyr::filter(sural, .data$chain == "TRA")
  )
  beta_cells <- dplyr::bind_rows(
    extract_csf_pbmc_trb(tcr_contigs, patients) |>
      dplyr::rename(clonotype = TRB_CDR3aa),
    dplyr::filter(sural, .data$chain == "TRB")
  )
  alpha <- build_chain_tissue_tracking(alpha_cells, patients)
  beta_generic <- build_chain_tissue_tracking(beta_cells, patients)
  rename_beta <- function(x) dplyr::rename(x, TRB_CDR3aa = clonotype)
  beta <- list(
    patient_mapping = dplyr::rename(mapping, sural_library = library),
    cell_clones = rename_beta(beta_generic$cell_clones),
    clone_counts = rename_beta(beta_generic$tissue_counts),
    tracking = rename_beta(beta_generic$tracking),
    sural_shared = rename_beta(beta_generic$sural_shared),
    shared_cell_details = rename_beta(dplyr::semi_join(
      beta_cells, beta_generic$sural_shared, by = c("patient", "clonotype"))),
    intersection_summary = beta_generic$intersections
  )
  # The existing expansion summarizer accepts a paired component. Supply a
  # zero-row schema only; no paired receptors are inferred or counted here.
  chains <- list(alpha = alpha, paired = lapply(alpha, function(x) x[0, ]))
  sural_annotations <- sural |>
    dplyr::transmute(library_id = .data$sample,
      barcode = sub("^[^_]+_", "", .data$cell_id), seurat_cluster = .data$ic_cluster) |>
    dplyr::distinct()
  counts <- sural |>
    dplyr::group_by(.data$patient, .data$library) |>
    dplyr::summarise(
      TRA_cells = dplyr::n_distinct(.data$cell_id[.data$chain == "TRA"]),
      TRB_cells = dplyr::n_distinct(.data$cell_id[.data$chain == "TRB"]),
      either_cells = dplyr::n_distinct(.data$cell_id),
      TRA_clonotypes = dplyr::n_distinct(.data$clonotype[.data$chain == "TRA"]),
      TRB_clonotypes = dplyr::n_distinct(.data$clonotype[.data$chain == "TRB"]),
      .groups = "drop"
    )
  list(
    beta = beta, alpha = alpha, sural_calls = sural, sural_counts = counts,
    normalized = prepare_sural_tcr_normalized_intersections(beta, chains),
    expansion = prepare_sural_tcr_expansion(beta, chains),
    enrichment = prepare_sural_tcr_cluster_enrichment(
      beta, chains, sc_tcr, enrichment_config$permutations,
      enrichment_config$seed, enrichment_config$min_shared_clonotypes),
    trb_clusters = prepare_tcr_intersection_cluster_composition(
      beta, "TRB_CDR3aa", sc_tcr, sural_annotations),
    tra_clusters = prepare_tcr_intersection_cluster_composition(
      alpha, "clonotype", sc_tcr, sural_annotations)
  )
}

write_circtcr_cross_tissue <- function(analysis) {
  sural_label <- "Sural: CIRC-TCR / TRUST4 - filtered to annotated T cells"
  # Reuse the historical plot writers in an isolated staging directory, following
  # the existing v2 writer pattern. Only the CIRC-TCR destination is published.
  temporary_root <- tempfile("circtcr_cross_tissue_")
  dir.create(temporary_root, recursive = TRUE)
  on.exit(unlink(temporary_root, recursive = TRUE), add = TRUE)
  generated <- withr::with_dir(temporary_root, c(
    write_sural_tcr_comparison_workbook(analysis$beta),
    write_sural_tcr_intersection_plot(analysis$beta, sural_label),
    write_sural_tcr_tracking_plot(analysis$beta, sural_label),
    write_sural_chain_intersection_plot(analysis$alpha, "TRA", "tra_shared_tissue_intersections.pdf", sural_label),
    write_sural_chain_tracking_plot(analysis$alpha, "TRA", "sural_shared_tra_clonotype_tracking.pdf", sural_label),
    write_sural_tcr_normalized_intersection_outputs(analysis$normalized, sural_label),
    write_sural_tcr_expansion_workbook(analysis$expansion),
    write_sural_tcr_expansion_plot(analysis$expansion, sural_label),
    write_sural_tcr_cluster_enrichment_workbook(analysis$enrichment),
    write_sural_tcr_cluster_enrichment_plot(analysis$enrichment, sural_label),
    write_tcr_intersection_cluster_plot(analysis$trb_clusters, "TRB clonotype", "trb_shared_tissue_intersections_by_cluster.pdf", sural_label),
    write_tcr_intersection_cluster_plot(analysis$tra_clusters, "TRA clonotype", "tra_shared_tissue_intersections_by_cluster.pdf", sural_label)
  ))
  root <- "results/targets/circtcr/cross_tissue_tcr"
  paths <- file.path(root, basename(generated))
  stopifnot(!anyDuplicated(paths))
  purrr::walk(paths, ensure_parent_dir)
  stopifnot(all(file.copy(file.path(temporary_root, generated), paths, overwrite = TRUE)))
  workbook <- file.path(root, "circtcr_tra_trb_tracking.xlsx")
  writexl::write_xlsx(list(
    sural_input_counts = analysis$sural_counts,
    accepted_sural_calls = analysis$sural_calls,
    alpha_clone_counts = analysis$alpha$tissue_counts,
    alpha_tracking = analysis$alpha$tracking,
    alpha_sural_shared = analysis$alpha$sural_shared,
    alpha_shared_cell_details = dplyr::semi_join(analysis$alpha$cell_clones,
      analysis$alpha$sural_shared, by = c("patient", "clonotype")),
    alpha_intersections = analysis$alpha$intersections,
    trb_shared_cell_annotations = analysis$trb_clusters$cell_annotations,
    tra_shared_cell_annotations = analysis$tra_clusters$cell_annotations
  ), workbook)
  report <- file.path(root, "README.md")
  shared <- dplyr::bind_rows(
    dplyr::mutate(analysis$alpha$sural_shared, chain = "TRA"),
    dplyr::rename(analysis$beta$sural_shared, clonotype = TRB_CDR3aa) |>
      dplyr::mutate(chain = "TRB")
  )
  summary <- tidyr::crossing(patient = analysis$sural_counts$patient, chain = c("TRA", "TRB")) |>
    dplyr::left_join(shared |>
      dplyr::group_by(.data$patient, .data$chain) |>
      dplyr::summarise(shared_with_CSF = sum(.data$cell_count_CSF > 0),
        shared_with_PBMC = sum(.data$cell_count_PBMC > 0),
        all_three = sum(.data$cell_count_CSF > 0 & .data$cell_count_PBMC > 0), .groups = "drop"),
      by = c("patient", "chain")) |>
    dplyr::mutate(dplyr::across(where(is.numeric), ~tidyr::replace_na(.x, 0L)))
  rows <- vapply(seq_len(nrow(summary)), function(i) {
    paste0("| ", paste(unlist(lapply(summary[i, ], as.character)), collapse = " | "), " |")
  }, character(1))
  writeLines(c(
    "# CIRC-TCR / TRUST4: annotated-T-cell cross-tissue comparison", "",
    "Sural input: productive TRA or TRB calls on barcodes present in the matching 3prime GEX called-cell list and retained Seurat object, annotated CD4, Treg, MAIT, CD4_CD8 or CD8. Mixed/unresolved T/NK cells are excluded.", "",
    "Primary and secondary chains are included. No paired-chain, full-assembly, support>1 or Cell Ranger agreement requirement is imposed. Per-call completeness and UMI-aware support are retained in the workbook.", "",
    "CSF/PBMC inputs and their productive/high-confidence/cell-associated filters are unchanged. Matching uses exact CDR3 amino-acid identity separately for TRA and TRB; it does not establish identical paired receptors.", "",
    "Unlike historical sural extraction, accepted CIRC-TCR calls are not further restricted by 5–30-aa length, C...F/W motif, or V-gene-only assignment. This preserves the agreed candidate set from the localization analysis.", "",
    "Plots reuse the historical styles. Paired-receptor plots are omitted. Raw intersection bars are exclusive categories; normalized pairwise Jaccard overlaps include three-tissue matches. Expansion/enrichment use the existing methods and deterministic seed.", "",
    "Historical outputs remain under results/targets/trust4_v2_r2/cross_tissue_tcr. SN19 is not included pending verified matching annotations.", "",
    "## Shared CDR3 sequences involving sural nerve", "",
    "| Patient | Chain | Shared with CSF | Shared with PBMC | All three tissues |",
    "|---|---|---:|---:|---:|", rows, "",
    "Counts refer to distinct CDR3 amino-acid sequences, not cells. A three-tissue sequence contributes to both pairwise columns.", "",
    "See circtcr_tra_trb_tracking.xlsx for accepted sural cells, alpha-chain tracking and cell annotations; tcr_tracking_csf_blood_sural.xlsx contains beta-chain tracking."
  ), report)
  c(paths, workbook, report)
}
