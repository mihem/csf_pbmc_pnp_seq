# Comparison on the same retained 3' GEX cells, independent of the historical
# GM_SN_5 mapping used for cross-tissue clonotype analyses.
sural_receptor_localization_design <- function() {
  tibble::tibble(
    library = c("GM_SN", "SN05", "SN06", "SN16"),
    sample = c("S01", "S02", "S03", "S07"),
    historical = c("GM_SN", "SN5", "SN6", "SN16")
  )
}

discover_sural_receptor_localization <- function(design) {
  root <- "raw/sural/circtcr"
  purrr::pmap_dfr(design, function(library, sample, historical) {
    run <- paste0("SURAL_", library, "_CIRC_TCR")
    cr <- function(orientation, suffix, file) {
      file.path(root, "cellranger", orientation, paste0(run, suffix), "outs", file)
    }
    paths <- c(
        file.path(root, "trust4", "outputs", run, paste0(run, "_TRUST4_barcode_report.tsv")),
        file.path("raw/sural/trust4_v2_r2", paste0(historical, "_TRUST4_output_barcode_report.tsv")),
        cr("reverse_complemented", "", "all_contig_annotations.csv"),
        cr("reverse_complemented", "", "filtered_contig_annotations.csv"),
        cr("original_r2", "_ORIGINAL_R2", "all_contig_annotations.csv"),
        cr("original_r2", "_ORIGINAL_R2", "filtered_contig_annotations.csv"),
        file.path(root, "called_gex_barcodes", library, "outs", "filtered_feature_bc_matrix", "barcodes.tsv.gz")
      )
    absent <- c(FALSE, FALSE, FALSE, library != "SN05", FALSE, library != "SN05", FALSE)
    tibble::tibble(
      library = library, sample = sample,
      method = c("CIRC / TRUST4", "3prime GEX / TRUST4",
                 "CIRC / CR all", "CIRC / CR filtered",
                 "CIRC / CR original all", "CIRC / CR original filtered",
                 "GEX called cells"),
      kind = c("barcode", "barcode", rep("cellranger", 4), "barcodes"),
      path = paths,
      # Archive manifest explicitly documents zero filtered cells except SN05.
      expected_absent = absent
    )
  })
}

collect_sural_receptor_localization_files <- function(manifest) {
  stopifnot(all(file.exists(manifest$path) == !manifest$expected_absent))
  manifest$path[!manifest$expected_absent]
}

read_localization_receptors <- function(path, kind) {
  truth <- function(x) toupper(as.character(x)) %in% c("TRUE", "T", "1")
  if (kind == "cellranger") {
    x <- readr::read_csv(path, show_col_types = FALSE)
    stopifnot(all(c("barcode", "chain", "cdr3", "productive", "reads", "full_length") %in% names(x)))
    x <- x |>
      dplyr::transmute(barcode, chain, cdr3 = .data$cdr3,
                       productive = truth(.data$productive),
                       complete = truth(.data$full_length), reads = .data$reads)
  } else if (kind == "airr") {
    x <- readr::read_tsv(path, show_col_types = FALSE)
    stopifnot(all(c("cell_id", "locus", "junction_aa", "productive", "complete_vdj", "consensus_count") %in% names(x)))
    x <- x |>
      dplyr::transmute(barcode = .data$cell_id, chain = .data$locus,
                       cdr3 = .data$junction_aa, productive = truth(.data$productive),
                       complete = truth(.data$complete_vdj), reads = .data$consensus_count)
  } else {
    x <- readr::read_tsv(path, show_col_types = FALSE, name_repair = "minimal")
    names(x)[1] <- "barcode"
    x <- x |>
      tidyr::pivot_longer(dplyr::all_of(c("chain1", "chain2", "secondary_chain1", "secondary_chain2")),
                          names_to = "slot", values_to = "call") |>
      tidyr::separate_longer_delim("call", delim = ";") |>
      dplyr::filter(!is.na(.data$call), .data$call != "*") |>
      tidyr::separate_wider_delim("call", delim = ",",
        names = c("v", "d", "j", "c", "nt", "cdr3", "reads", "id", "similarity", "complete")) |>
      dplyr::transmute(barcode, chain = dplyr::case_when(
        grepl("^TRA", .data$v) ~ "TRA",
        grepl("^TRB", .data$v) ~ "TRB",
        grepl("^TRA", .data$c) ~ "TRA",
        grepl("^TRB", .data$c) ~ "TRB"),
        cdr3, productive = nchar(.data$nt) %% 3L == 0L,
        complete = truth(.data$complete), reads = as.numeric(.data$reads))
  }
  x |>
    dplyr::mutate(barcode = sub("-[0-9]+$", "", .data$barcode),
                  cdr3 = toupper(trimws(.data$cdr3))) |>
    dplyr::filter(.data$productive, .data$chain %in% c("TRA", "TRB"),
                  !is.na(.data$cdr3), grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", .data$cdr3)) |>
    dplyr::group_by(.data$barcode, .data$chain, .data$cdr3) |>
    dplyr::summarise(complete = any(.data$complete), reads = max(.data$reads), .groups = "drop")
}

prepare_sural_receptor_localization <- function(
  manifest, files, cells, immune_cells, historical_5prime_file
) {
  stopifnot(identical(files, manifest$path[!manifest$expected_absent]))
  design <- dplyr::distinct(manifest, .data$library, .data$sample)
  normalize <- function(x) sub("-[0-9]+$", "", sub("^[^_]+_", "", x))
  index <- cells |>
    dplyr::inner_join(design, by = "sample") |>
    dplyr::transmute(library, sample, cell_id, barcode = normalize(.data$cell_id),
                     cluster = as.character(.data$cluster), UMAP_1, UMAP_2) |>
    dplyr::left_join(dplyr::select(immune_cells, cell_id, ic_cluster), by = "cell_id") |>
    dplyr::mutate(lineage = dplyr::case_when(
      .data$ic_cluster %in% c("CD4", "Treg", "MAIT", "CD4_CD8", "CD8") ~ "T",
      .data$ic_cluster == "NK_CD8" ~ "Ambiguous",
      !is.na(.data$ic_cluster) ~ "Non-T",
      .data$cluster == "T_NK" | is.na(.data$cluster) ~ "Ambiguous",
      TRUE ~ "Non-T"))
  stopifnot(!anyDuplicated(index[c("library", "barcode")]),
            all(design$sample %in% index$sample))
  called <- purrr::pmap_dfr(dplyr::filter(manifest, .data$kind == "barcodes"),
    function(library, sample, method, kind, path, expected_absent) {
      tibble::tibble(library = library, barcode = sub("-[0-9]+$", "", readLines(gzfile(path))))
    }) |>
    dplyr::distinct() |>
    dplyr::mutate(called_gex = TRUE)
  index <- dplyr::left_join(index, called, by = c("library", "barcode"))
  # A high overlap guards against accidentally matching another 10x library.
  overlap <- index |>
    dplyr::group_by(.data$library) |>
    dplyr::summarise(n = dplyr::n(), called = sum(!is.na(.data$called_gex)), .groups = "drop")
  stopifnot(all(overlap$called / overlap$n > 0.9))
  index <- dplyr::filter(index, !is.na(.data$called_gex))
  available <- dplyr::filter(manifest, .data$kind != "barcodes")
  calls <- purrr::pmap_dfr(dplyr::filter(available, !.data$expected_absent),
    function(library, sample, method, kind, path, expected_absent) {
      read_localization_receptors(path, kind) |>
        dplyr::mutate(library = library, method = method)
    }) |>
    dplyr::left_join(called, by = c("library", "barcode")) |>
    dplyr::left_join(dplyr::select(index, -called_gex), by = c("library", "barcode"))
  funnel <- calls |>
    dplyr::group_by(.data$library, .data$method) |>
    dplyr::summarise(receptor_barcodes = dplyr::n_distinct(.data$barcode),
      called_gex = dplyr::n_distinct(.data$barcode[!is.na(.data$called_gex)]),
      retained_seurat = dplyr::n_distinct(.data$cell_id, na.rm = TRUE),
      immune = dplyr::n_distinct(.data$cell_id[!is.na(.data$ic_cluster)], na.rm = TRUE), .groups = "drop")
  funnel <- dplyr::select(available, library, method) |>
    dplyr::left_join(funnel, by = c("library", "method")) |>
    dplyr::mutate(dplyr::across(where(is.numeric), ~tidyr::replace_na(.x, 0L)))
  # Quality slices describe support, not tuned acceptance thresholds.
  slices <- dplyr::bind_rows(
    dplyr::mutate(calls, quality = "All productive"),
    dplyr::mutate(dplyr::filter(calls, .data$complete), quality = "Complete assembly"),
    dplyr::mutate(dplyr::filter(calls, .data$reads > 1), quality = "More than one supporting read"),
    dplyr::mutate(dplyr::filter(calls, .data$complete, .data$reads > 1), quality = "Complete and more than one read")
  )
  positive <- slices |>
    dplyr::filter(!is.na(.data$cell_id)) |>
    dplyr::group_by(.data$library, .data$method, .data$quality, .data$cell_id) |>
    dplyr::summarise(TRA = any(.data$chain == "TRA"), TRB = any(.data$chain == "TRB"), .groups = "drop")
  grid <- tidyr::crossing(index,
    method = unique(available$method),
    quality = c("All productive", "Complete assembly", "More than one supporting read",
                "Complete and more than one read")) |>
    dplyr::left_join(positive, by = c("library", "method", "quality", "cell_id")) |>
    dplyr::mutate(TRA = tidyr::replace_na(.data$TRA, FALSE),
      TRB = tidyr::replace_na(.data$TRB, FALSE),
      detected = .data$TRA | .data$TRB, paired = .data$TRA & .data$TRB,
      receptor = dplyr::case_when(.data$paired ~ "TRA + TRB", .data$TRA ~ "TRA only",
                                  .data$TRB ~ "TRB only", TRUE ~ "No call"))
  metrics <- grid |>
    dplyr::group_by(.data$library, .data$method, .data$quality) |>
    dplyr::summarise(t_cells = sum(.data$lineage == "T"),
      non_t_cells = sum(.data$lineage == "Non-T"),
      positive = sum(.data$detected),
      positive_t = sum(.data$detected & .data$lineage == "T"),
      positive_non_t = sum(.data$detected & .data$lineage == "Non-T"),
      positive_ambiguous = sum(.data$detected & .data$lineage == "Ambiguous"),
      paired_t = sum(.data$paired & .data$lineage == "T"), .groups = "drop") |>
    dplyr::mutate(t_recovery = .data$positive_t / dplyr::na_if(.data$t_cells, 0L),
      t_localization = .data$positive_t / dplyr::na_if(.data$positive, 0L),
      non_t_detection = .data$positive_non_t / dplyr::na_if(.data$non_t_cells, 0L),
      paired_t_recovery = .data$paired_t / dplyr::na_if(.data$t_cells, 0L))
  cluster_rates <- dplyr::bind_rows(
    dplyr::mutate(grid, scope = "Whole tissue", annotation = .data$cluster),
    dplyr::mutate(dplyr::filter(grid, !is.na(.data$ic_cluster)), scope = "Immune", annotation = as.character(.data$ic_cluster))
  ) |>
    dplyr::group_by(.data$library, .data$method, .data$quality, .data$scope, .data$annotation) |>
    dplyr::summarise(cells = dplyr::n(), positive = sum(.data$detected), paired = sum(.data$paired), .groups = "drop") |>
    dplyr::mutate(detection_rate = .data$positive / .data$cells)
  exact <- calls |>
    dplyr::filter(!is.na(.data$cell_id)) |>
    dplyr::distinct(library, method, cell_id, chain, cdr3)
  agreement <- dplyr::inner_join(exact, exact, by = c("library", "cell_id", "chain", "cdr3"), relationship = "many-to-many") |>
    dplyr::filter(.data$method.x < .data$method.y) |>
    dplyr::count(library, method.x, method.y, chain, name = "exact_cell_chain_cdr3_matches")
  # The prior cross-tissue analysis includes GM_SN_5, but matching patient
  # identity is insufficient for a cell-barcode join between separate libraries.
  five <- read_localization_receptors(historical_5prime_file, "barcode")
  s01 <- cells[cells$sample == "S01", ]
  historical_5prime <- tibble::tibble(
    library = "GM_SN_5", path = historical_5prime_file,
    productive_receptor_barcodes = dplyr::n_distinct(five$barcode),
    matching_S01_barcodes = sum(unique(five$barcode) %in% normalize(s01$cell_id)),
    assessment = "Requires the matching 5prime Seurat annotations; not comparable on the 3prime cell set"
  )
  list(calls = calls, cells = index, grid = grid, metrics = metrics,
       cluster_rates = cluster_rates, funnel = funnel, mapping_overlap = overlap,
       agreement = agreement, manifest = manifest, historical_5prime = historical_5prime)
}

summarize_sural_receptor_localization <- function(comparison) {
  variants <- tibble::tribble(
    ~method, ~quality, ~variant,
    "CIRC / TRUST4", "All productive", "CIRC-TCR / TRUST4",
    "CIRC / CR all", "All productive", "CIRC-TCR / Cell Ranger",
    "3prime GEX / TRUST4", "All productive", "3prime GEX / TRUST4"
  )
  counts <- c("t_cells", "non_t_cells", "positive", "positive_t",
              "positive_non_t", "positive_ambiguous", "TRA_cells", "TRB_cells",
              "TRA_T_cells", "TRB_T_cells")
  chain_counts <- localization_chain_counts(comparison$grid)
  sample <- comparison$metrics |>
    dplyr::inner_join(variants, by = c("method", "quality")) |>
    dplyr::left_join(chain_counts, by = c("library", "method", "quality")) |>
    dplyr::select(library, variant, dplyr::all_of(counts))
  pooled <- sample |>
    dplyr::group_by(.data$variant) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(counts), sum), .groups = "drop") |>
    dplyr::mutate(library = "Pooled four samples")
  rates <- function(x) {
    x |>
      dplyr::mutate(
        t_recovery = .data$positive_t / dplyr::na_if(.data$t_cells, 0L),
        t_localization = .data$positive_t / dplyr::na_if(.data$positive, 0L),
        non_t_detection = .data$positive_non_t / dplyr::na_if(.data$non_t_cells, 0L),
        t_vs_non_t_detection_ratio = .data$t_recovery / dplyr::na_if(.data$non_t_detection, 0),
        variant = factor(.data$variant, levels = variants$variant)
      ) |>
      dplyr::arrange(.data$library, .data$variant)
  }
  list(pooled = rates(pooled), per_sample = rates(sample))
}

localization_chain_counts <- function(grid) {
  grid |>
    dplyr::filter(.data$quality == "All productive") |>
    dplyr::group_by(.data$library, .data$method, .data$quality) |>
    dplyr::summarise(TRA_cells = sum(.data$TRA), TRB_cells = sum(.data$TRB),
      TRA_T_cells = sum(.data$TRA & .data$lineage == "T"),
      TRB_T_cells = sum(.data$TRB & .data$lineage == "T"), .groups = "drop")
}

write_sural_receptor_localization <- function(comparison, immune_cells) {
  root <- "results/targets/trust4_v2_r2/receptor_localization"
  paths <- character()
  summary <- summarize_sural_receptor_localization(comparison)
  panels <- tibble::tribble(
    ~method, ~quality, ~panel,
    "CIRC / TRUST4", "All productive", "CIRC-TCR / TRUST4",
    "CIRC / CR all", "All productive", "CIRC-TCR / Cell Ranger",
    "3prime GEX / TRUST4", "All productive", "3prime GEX / TRUST4"
  )
  colors <- c("TRA only" = "#00798C", "TRB only" = "#D1495B", "TRA + TRB" = "#6A3D9A")
  for (scope in c("whole_tissue", "immune")) {
    coordinates <- comparison$cells
    if (scope == "immune") {
      coordinates <- coordinates |>
        dplyr::select(-UMAP_1, -UMAP_2) |>
        dplyr::inner_join(dplyr::select(immune_cells, cell_id, UMAP_1, UMAP_2), by = "cell_id")
    }
    points <- comparison$grid |>
      dplyr::inner_join(panels, by = c("method", "quality")) |>
      dplyr::select(-UMAP_1, -UMAP_2) |>
      dplyr::inner_join(dplyr::select(coordinates, cell_id, UMAP_1, UMAP_2), by = "cell_id") |>
      dplyr::mutate(panel = factor(.data$panel, levels = panels$panel),
        library = factor(.data$library, levels = c("GM_SN", "SN05", "SN06", "SN16")))
    counts <- points |>
      dplyr::group_by(.data$library, .data$panel) |>
      dplyr::summarise(label = paste0("n = ", sum(.data$detected),
        "; T = ", sum(.data$detected & .data$lineage == "T")), .groups = "drop")
    p <- ggplot2::ggplot(points, ggplot2::aes(UMAP_1, UMAP_2)) +
      ggplot2::geom_point(color = "grey60", size = 0.1, alpha = 0.1) +
      ggplot2::geom_point(data = dplyr::filter(points, .data$detected),
                          ggplot2::aes(color = receptor), size = 0.5, alpha = 0.8) +
      ggplot2::geom_text(data = counts, ggplot2::aes(x = -Inf, y = Inf, label = label),
                         inherit.aes = FALSE, hjust = -0.1, vjust = 1.2, size = 3) +
      ggplot2::facet_grid(library ~ panel, drop = FALSE,
        labeller = ggplot2::labeller(library = c(GM_SN = "P18 / GM_SN", SN05 = "P28 / SN05",
          SN06 = "P29 / SN06", SN16 = "P38 / SN16"))) + ggplot2::coord_equal() +
      ggplot2::scale_color_manual(values = colors, drop = FALSE) + ggplot2::theme_classic() +
      scMisc::theme_rect() +
      ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(face = "bold", size = 10),
        panel.spacing = grid::unit(0.7, "lines"),
        plot.title = ggplot2::element_text(size = 13, face = "bold")) +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
      ggplot2::labs(color = NULL, title = paste("Receptor localization:", gsub("_", " ", scope)),
        x = "UMAP1", y = "UMAP2",
        subtitle = "Productive TRA/TRB calls; n = positive cells, T = annotated T cells among them.",
        caption = "Cell Ranger: all productive contigs, reverse-complemented run. Grey: matching retained GEX cells.")
    path <- file.path(root, paste0(scope, "_primary_umap.png"))
    ensure_parent_dir(path)
    ggplot2::ggsave(path, p, width = 11, height = 14, dpi = 300)
    paths <- c(paths, path)
  }
  tables <- list(
    summary = dplyr::bind_rows(summary$pooled, summary$per_sample) |>
      dplyr::rename(sample = library, method = variant),
    by_cluster = comparison$cluster_rates |>
      dplyr::inner_join(panels, by = c("method", "quality")) |>
      dplyr::transmute(sample = library, method = panel, scope, annotation,
        cells, positive, detection_rate),
    calls = comparison$calls |>
      dplyr::inner_join(dplyr::select(panels, method, panel), by = "method") |>
      dplyr::transmute(sample = library, method = panel, barcode, chain, cdr3,
        support_count = reads, complete, called_gex = !is.na(called_gex),
        retained_seurat = !is.na(cell_id), cell_id, cluster, ic_cluster, lineage)
  )
  path <- file.path(root, "receptor_localization.xlsx")
  writexl::write_xlsx(tables, path)
  paths <- c(paths, path)
  path <- file.path(root, "SUMMARY.md")
  writeLines(sural_receptor_localization_report(comparison, summary), path)
  paths <- c(paths, path)
  # User-requested consolidation: retire only the named outputs of the earlier
  # verbose report, after the replacement report and figures have been written.
  obsolete <- c("whole_tissue_reference", "immune_reference",
    "whole_tissue_cellranger_controls_umap", "immune_cellranger_controls_umap",
    "metrics_all_productive", "metrics_complete_assembly",
    "metrics_more_than_one_supporting_read", "cell_type_detection")
  retired <- c(as.vector(outer(obsolete, c("png", "pdf"), paste, sep = ".")),
    "whole_tissue_primary_umap.pdf", "immune_primary_umap.pdf", "README.txt")
  retired <- file.path(root, retired)
  if (any(file.exists(retired))) stopifnot(all(file.remove(retired[file.exists(retired)])))
  paths
}

sural_receptor_localization_report <- function(comparison, summary) {
  pct <- function(x) ifelse(is.na(x), "NA", sprintf("%.2f%%", 100 * x))
  p <- summary$pooled
  table_rows <- vapply(seq_len(nrow(p)), function(i) paste0("| ", paste(c(
    as.character(p$variant[i]), p$positive[i], p$positive_t[i], p$TRA_T_cells[i],
    p$TRB_T_cells[i], pct(p$t_recovery[i]), pct(p$t_localization[i]), pct(p$non_t_detection[i])
  ), collapse = " | "), " |"), character(1))
  per_sample <- summary$per_sample |>
    dplyr::select(library, variant, positive_t) |>
    tidyr::pivot_wider(names_from = library, values_from = positive_t)
  sample_rows <- vapply(seq_len(nrow(per_sample)), function(i) {
    paste0("| ", paste(unlist(lapply(per_sample[i, ], as.character)), collapse = " | "), " |")
  }, character(1))
  lookup <- function(variant) p[as.character(p$variant) == variant, ]
  raw <- lookup("CIRC-TCR / TRUST4")
  cr <- lookup("CIRC-TCR / Cell Ranger")
  gex <- lookup("3prime GEX / TRUST4")
  base_t <- sum(comparison$cells$lineage == "T") / nrow(comparison$cells)
  c(
    "# Three-method receptor localization comparison", "",
    "CIRC-TCR/TRUST4 versus CIRC-TCR/Cell Ranger versus 3prime GEX/TRUST4. All use productive TRA/TRB calls on the same retained, matching GEX cells. Cell Ranger means all productive contigs from the reverse-complemented run, not its filtered-cell output.", "",
    "## Bottom line", "",
    sprintf("- **Recovery:** productive CIRC-TCR/TRUST4 recovers %d annotated T cells, versus %d for CIRC-TCR/Cell Ranger (all productive contigs) and %d for 3prime GEX/TRUST4.", raw$positive_t, cr$positive_t, gex$positive_t),
    sprintf("- **Selectivity:** the same CIRC-TCR/TRUST4 calls detect %s of T cells and %s of non-T cells. Its larger yield is therefore not strongly T-cell-selective in this pooled comparison.", pct(raw$t_recovery), pct(raw$non_t_detection)),
    "- **Use:** the primary cross-tissue candidate analysis restricts CIRC-TCR/TRUST4 to independently annotated T cells. The UMAPs intentionally show calls in all retained cells to assess localization. Non-T localization alone does not establish a sequence-error mechanism.", "",
    "## Comparative summary", "",
    sprintf("Pooled across GM_SN/S01, SN05/S02, SN06/S03 and SN16/S07: **%d annotated T cells**, **%d non-T cells**, and **%d mixed/unresolved cells** on the common retained cell set. T cells are %s of that set; T-cell proportion alone must therefore be interpreted relative to this baseline.",
      p$t_cells[1], p$non_t_cells[1], sum(comparison$cells$lineage == "Ambiguous"), pct(base_t)), "",
    "| Method | Positive cells | T cells | TRA-positive T cells | TRB-positive T cells | T recovery | T / positive | Non-T detection |",
    "|---|---:|---:|---:|---:|---:|---:|---:|",
    table_rows, "",
    "A cell with both chains contributes to TRA and TRB but only once to total positive cells. No paired-receptor requirement is applied. Positive cells include mixed/unresolved cells. NA denotes an undefined fraction when its denominator is zero.", "",
    "**T recovery** = T cells with calls / all annotated T cells. **Non-T detection** = non-T cells with calls / all annotated non-T cells. **T / positive** = annotated T cells / all receptor-positive retained cells, including mixed/unresolved cells. These are cell counts, not chain counts or clonotype counts.", "",
    "The pooled table sums counts before calculating percentages; it is not an average of patient percentages. Per-sample denominators and rates are in the workbook's `summary` tab. Rates in Excel are fractions from 0 to 1.", "",
    "### Annotated T cells recovered, by sample", "",
    paste0("| ", paste(names(per_sample), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(per_sample)), collapse = "|"), "|"),
    sample_rows, "",
    "## Where the interpretation comes from", "",
    "1. Join each receptor call by the verified sample/library and normalized cellular barcode to matching historical 3prime GEX called cells and then to the retained Seurat metadata.",
    "2. Use existing full-tissue `cluster` and immune `ic_cluster` annotations; no clustering, label transfer, or expression-based reannotation is performed here.",
    "3. T cells: CD4, Treg, MAIT, CD4_CD8, CD8. NK_CD8 is mixed; full-tissue T_NK cells without an immune annotation are unresolved. Other annotated cells are counted as non-T.",
    "4. Count a cell once per method, regardless of the number of sequences. In the UMAPs, grey marks the matching retained GEX background; colors indicate TRA only, TRB only or both. n and T are calculated within the displayed whole-tissue or immune scope.",
    "5. The workbook has three tabs: `summary` (pooled and per-sample counts/rates), `by_cluster` (detection rates with denominators), and `calls` (individual sequences, support, mapping status and annotations, including unmatched calls for audit).", "",
    "## Filtering and scope", "",
    "- TRUST4 uses both primary and secondary chains from barcode reports: in-frame CDR3, canonical amino acids, and TRA/TRB assignment from V or C genes. Its called-GEX TRA/TRB identities were checked against the archived CIRC summary.",
    "- No complete-assembly or support-count threshold is applied. Those fields remain as audit annotations. CIRC-TCR/TRUST4 support is UMI-aware; Cell Ranger support is raw read count, so these fields are not directly interchangeable.",
    "- All files in this report contain only the three named methods; no 5prime, alternative-orientation, filtered-Cell-Ranger or quality-threshold comparison is included.",
    "- SN19 is deferred pending verified Seurat mapping and a local historical 3prime comparator.", "",
    "## Files", "",
    "- `whole_tissue_primary_umap.png`: whole-tissue comparison.",
    "- `immune_primary_umap.png`: immune-cell comparison.",
    "- `receptor_localization.xlsx`: summary, by_cluster and calls (three tabs)."
  )
}
