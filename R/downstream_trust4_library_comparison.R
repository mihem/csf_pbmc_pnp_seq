prepare_trust4_library_comparison <- function(
  gm_3prime_file, cells, tcr_contigs, combined_tcr, historical
) {
  manifest <- tibble::tibble(library_id = "GM_SN", sample = "S01", file = gm_3prime_file)
  mapped <- map_sural_trust4_barcodes(manifest, gm_3prime_file, cells, "cluster")
  beta <- prepare_sural_tcr_comparison(tcr_contigs, mapped$records, c(GM_SN = "P18"))
  chains <- prepare_sural_tcr_chain_comparisons(
    tcr_contigs, combined_tcr, mapped$records, c(GM_SN = "P18"))
  normalized <- prepare_sural_tcr_normalized_intersections(beta, chains)
  design <- tibble::tribble(
    ~patient, ~sural_library, ~chemistry, ~panel,
    "P18", "GM_SN", "3prime", "P18 (CIDP)\n3prime GEX",
    "P18", "GM_SN_5", "5prime", "P18 (CIDP)\n5prime GEX",
    "P28", "SN5", "3prime", "P28 (CAN)\n3prime GEX",
    "P29", "SN6", "3prime", "P29 (CAN)\n3prime GEX",
    "P38", "SN16", "3prime", "P38 (CIAP)\n3prime GEX"
  )
  tag <- function(data, new_library) {
    mapping <- if (new_library) design[design$sural_library == "GM_SN", ] else design[design$sural_library != "GM_SN", ]
    data |>
      dplyr::mutate(patient = as.character(.data$patient)) |>
      dplyr::left_join(mapping, by = "patient", relationship = "many-to-one") |>
      dplyr::mutate(panel = factor(.data$panel, levels = design$panel))
  }
  flatten <- function(b, ch, new_library) {
    rename_beta <- function(x) dplyr::rename(x, clonotype = TRB_CDR3aa)
    list(
      intersections = tag(dplyr::bind_rows(
        dplyr::mutate(b$intersection_summary, chain = "TRB"),
        dplyr::mutate(ch$alpha$intersections, chain = "TRA"),
        dplyr::mutate(ch$paired$intersections, chain = "TRA + TRB")), new_library),
      tracking = tag(dplyr::bind_rows(
        dplyr::mutate(rename_beta(b$tracking), chain = "TRB"),
        dplyr::mutate(ch$alpha$tracking, chain = "TRA"),
        dplyr::mutate(ch$paired$tracking, chain = "TRA + TRB")), new_library),
      cells = tag(dplyr::bind_rows(
        dplyr::mutate(rename_beta(b$cell_clones), chain = "TRB"),
        dplyr::mutate(ch$alpha$cell_clones, chain = "TRA"),
        dplyr::mutate(ch$paired$cell_clones, chain = "TRA + TRB")), new_library)
    )
  }
  original <- flatten(historical$beta, historical$chains, FALSE)
  extra <- flatten(beta, chains, TRUE)
  result <- purrr::map2(original, extra, dplyr::bind_rows)
  result$normalized <- dplyr::bind_rows(
    tag(historical$normalized_intersections, FALSE), tag(normalized, TRUE))
  result$design <- design
  result$gm_3prime_mapping <- mapped$records
  result$shared <- dplyr::filter(result$tracking,
    .data$cell_count_Sural > 0, .data$cell_count_CSF > 0 | .data$cell_count_PBMC > 0)
  result$input_counts <- result$cells |>
    dplyr::group_by(.data$patient, .data$sural_library, .data$chemistry, .data$chain, .data$tissue) |>
    dplyr::summarise(cells = dplyr::n_distinct(.data$cell_id),
      clonotypes = dplyr::n_distinct(.data$clonotype), .groups = "drop")
  stopifnot(!anyNA(result$tracking$panel),
    !anyDuplicated(result$tracking[c("patient", "sural_library", "chain", "clonotype")]))
  # Both P18 panels must have exactly the same CSF/PBMC identities, not two cohorts.
  for (chain_name in c("TRA", "TRB", "TRA + TRB")) {
    blood_csf <- result$cells |>
      dplyr::filter(.data$patient == "P18", .data$chain == .env$chain_name, .data$tissue != "Sural")
    keys <- paste(blood_csf$tissue, blood_csf$cell_id, blood_csf$clonotype)
    stopifnot(setequal(keys[blood_csf$sural_library == "GM_SN"],
                      keys[blood_csf$sural_library == "GM_SN_5"]))
  }
  result
}

write_trust4_library_comparison <- function(comparison) {
  root <- "results/targets/trust4_v2_r2/cross_tissue_tcr_with_gm_sn_3prime"
  paths <- character()
  save <- function(plot, name, width = 16, height = 5) {
    path <- file.path(root, name)
    ensure_parent_dir(path)
    ggplot2::ggsave(path, plot, width = width, height = height, limitsize = FALSE)
    paths <<- c(paths, path)
  }
  colors <- c("CSF + blood" = "#6C5CE7", "CSF + sural" = "#D1495B",
              "blood + sural" = "#00798C", "CSF + blood + sural" = "#E09F3E")
  caption <- "P18 panels share the same CSF/PBMC repertoire; sural libraries are separate. No pooled patient statistics."
  for (chain_name in c("TRA", "TRB", "TRA + TRB")) {
    stem <- c(TRA = "tra", TRB = "trb", `TRA + TRB` = "paired_tra_trb")[[chain_name]]
    data <- comparison$intersections |>
      dplyr::filter(.data$chain == .env$chain_name, grepl("\\+", .data$presence))
    p <- ggplot2::ggplot(data, ggplot2::aes(presence, clonotype_count, fill = presence)) +
      ggplot2::geom_col(width = 0.75) +
      ggplot2::geom_text(ggplot2::aes(label = clonotype_count), vjust = -0.3, size = 3) +
      ggplot2::facet_wrap(~panel, nrow = 1, drop = FALSE) +
      ggplot2::scale_fill_manual(values = colors, guide = "none") +
      ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(), expand = ggplot2::expansion(mult = c(0, 0.12))) +
      ggplot2::labs(title = paste(chain_name, "exact tissue intersections: historical TRUST4 with GM_SN 3prime added"),
        x = NULL, y = "Clonotypes", caption = caption) +
      ggplot2::theme_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    save(p, paste0(stem, "_shared_tissue_intersections.pdf"))
    data <- comparison$shared |>
      dplyr::filter(.data$chain == .env$chain_name) |>
      tidyr::pivot_longer(dplyr::starts_with("cell_count_"), names_to = "tissue",
        values_to = "cell_count", names_prefix = "cell_count_") |>
      dplyr::mutate(tissue = factor(.data$tissue, levels = c("CSF", "PBMC", "Sural")))
    if (nrow(data) == 0L) {
      p <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
        label = paste("No sural-shared", chain_name, "clonotypes detected")) + ggplot2::theme_void()
    } else {
      p <- ggplot2::ggplot(data, ggplot2::aes(tissue, clonotype)) +
        ggplot2::geom_point(ggplot2::aes(size = cell_count, fill = tissue, alpha = cell_count > 0),
          shape = 21, color = "black", stroke = 0.25) +
        ggplot2::facet_wrap(~panel, scales = "free_y", ncol = 2, drop = FALSE) +
        ggplot2::scale_fill_manual(values = c(CSF = "#D1495B", PBMC = "#3264A8", Sural = "#E09F3E"), guide = "none") +
        ggplot2::scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.08), guide = "none") +
        ggplot2::scale_size_continuous(range = c(1.5, 7)) + ggplot2::theme_classic()
    }
    p <- p + ggplot2::labs(title = paste("Sural", chain_name, "clonotypes tracked across tissues"),
      x = NULL, y = paste(chain_name, "CDR3 amino-acid sequence"), size = "Cells", caption = caption)
    save(p, paste0("sural_shared_", stem, "_clonotype_tracking.pdf"), 12, if (nrow(data)) 11 else 4)
  }
  p <- ggplot2::ggplot(comparison$normalized, ggplot2::aes(intersection, jaccard_percent, fill = intersection)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = count_label), vjust = -0.3, size = 3) +
    ggplot2::facet_grid(chain ~ panel) + ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::scale_y_continuous(labels = scales::label_percent(scale = 1), expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = "Normalized exact TCR overlap: historical TRUST4 with GM_SN 3prime added",
      subtitle = paste(
        "Sural: 3'/5' GEX-derived TRUST4 - no GEX-called-cell or annotated-T-cell restriction",
        "Jaccard overlap; labels show shared/union clonotypes. Pairwise overlaps include three-tissue matches.",
        sep = "\n"
      ),
      x = NULL, y = "Jaccard overlap", caption = caption) + ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save(p, "normalized_tra_trb_tissue_intersections.pdf", 16, 8)
  path <- file.path(root, "historical_library_comparison.xlsx")
  writexl::write_xlsx(comparison[c("design", "input_counts", "intersections", "normalized",
    "tracking", "shared", "cells", "gm_3prime_mapping")], path)
  paths <- c(paths, path)
  path <- file.path(root, "README.md")
  writeLines(c(
    "# Historical TRUST4 comparison with GM_SN 3prime added", "",
    "This adds GM_SN 3prime as a separate P18 panel alongside GM_SN 5prime. P28/SN5, P29/SN6 and P38/SN16 are unchanged. The two P18 panels use identical CSF/PBMC repertoires, not independent patients.", "",
    "Historical extraction is unchanged: TRUST4 TCR classification; TRAV/TRBV assignment; 5–30-aa CDR3 beginning C and ending F/W, without X, stop or underscore. Primary/secondary chains are included for single-chain comparisons. Historical paired-chain extraction is reused unchanged.", "",
    "No matching GEX called-cell, retained Seurat-cell or annotated-T-cell requirement is added. Consequently this is not the CIRC-TCR annotated-T-cell analysis. Cell annotations, when available, are descriptive only.", "",
    "Raw tissue intersections are exclusive categories. Normalized Jaccard comparisons are inclusive pairwise/triple intersections divided by the relevant union. Library IDs and true patient IDs are retained separately throughout the workbook.", "",
    "Original results under cross_tissue_tcr and all CIRC-TCR results are preserved. No pooled expansion or enrichment is recalculated here: combining both P18 panels as patients would duplicate P18.", "",
    "Use normalized_tra_trb_tissue_intersections.pdf for the five-panel overview; historical_library_comparison.xlsx contains the inputs, all sharing categories and exact sequences."
  ), path)
  c(paths, path)
}
