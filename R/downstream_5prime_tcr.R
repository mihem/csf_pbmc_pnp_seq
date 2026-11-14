fiveprime_tcr_input_files <- function() {
  root <- "raw/sural/trust4_5prime_tcr"
  paths <- c(
    GM_SN_report = file.path(root, "GM_SN/SURAL_GM_SN_5_TCR_CELLRANGER_BAM_TRUST4_barcode_report.tsv"),
    GM_SN_barcodes = file.path(root, "GM_SN/barcodes.tsv.gz"),
    GM_SN_provenance = file.path(root, "GM_SN/provenance.tsv"),
    SN19_report = file.path(root, "SN19/SURAL_SN19_5_TCR_CELLRANGER_BAM_TRUST4_barcode_report.tsv"),
    SN19_barcodes = file.path(root, "SN19/barcodes.tsv.gz"),
    SN19_provenance = file.path(root, "SN19/provenance.tsv"),
    SN19_CSF = file.path(root, "SN19/CSF_SN19/outs/per_sample_outs/CSF_SN19/vdj_t/filtered_contig_annotations.csv"),
    SN19_PBMC = file.path(root, "SN19/BLOOD_SN19/outs/per_sample_outs/BLOOD_SN19/vdj_t/filtered_contig_annotations.csv"),
    archive_calls = file.path(root, "trust4_bam_called_gex_productive.tsv")
  )
  stopifnot(all(file.exists(paths)))
  paths
}

read_sn19_tcr_contigs <- function(path, tissue) {
  x <- readr::read_csv(path, show_col_types = FALSE)
  stopifnot(all(c("sample", "barcode", "chain", "cdr3", "is_cell", "high_confidence", "productive") %in% names(x)),
    all(x$sample == if (tissue == "CSF") "CSF_SN19" else "BLOOD_SN19"))
  truth <- function(x) tolower(as.character(x)) == "true"
  x |>
    dplyr::filter(.data$chain %in% c("TRA", "TRB"), truth(.data$is_cell),
      truth(.data$high_confidence), truth(.data$productive)) |>
    dplyr::transmute(patient = "SN19", tissue = .env$tissue,
      cell_id = paste(.env$tissue, "SN19", .data$barcode, sep = "_"), chain,
      clonotype = toupper(trimws(.data$cdr3)), source = "Cell Ranger multi / 10x VDJ",
      V = .data$v_gene, J = .data$j_gene, umi_count = .data$umis, read_count = .data$reads) |>
    dplyr::filter(valid_trb_cdr3(.data$clonotype)) |>
    dplyr::distinct(.data$patient, .data$tissue, .data$cell_id, .data$chain, .data$clonotype, .keep_all = TRUE)
}

prepare_fiveprime_tcr_comparison <- function(files, tcr_contigs) {
  expected <- fiveprime_tcr_input_files()
  stopifnot(setequal(unname(files), unname(expected)))
  # File targets may discard vector names; recover roles from verified paths.
  files <- stats::setNames(files, names(expected)[match(files, expected)])
  mapping <- tibble::tibble(library = c("GM_SN", "SN19"), patient = c("P18", "SN19"),
    diagnosis = c("CIDP", "CIAP"), panel = c("P18 (CIDP)\nGM_SN 5prime TCR", "SN19 (CIAP)\n5prime TCR"))
  sural <- purrr::map_dfr(mapping$library, function(library) {
    called <- readr::read_lines(files[[paste0(library, "_barcodes")]])
    called <- unique(sub("-[0-9]+$", "", called))
    provenance <- readr::read_lines(files[[paste0(library, "_provenance")]])
    stopifnot(any(grepl("CELLRANGER_BAM", provenance, fixed = TRUE)))
    read_fiveprime_trust4_calls(files[[paste0(library, "_report")]]) |>
      dplyr::filter(.data$barcode %in% called) |>
      dplyr::mutate(library = .env$library, tissue = "Sural",
        cell_id = paste("Sural_5TCR_BAM", .env$library, .data$barcode, sep = "_"),
        source = "5prime TCR / TRUST4 / BAM-derived", clonotype = .data$cdr3,
        support_count = .data$reads, support_unit = "UMI-aware TRUST4 count") |>
      dplyr::select(-reads)
  }) |>
    dplyr::left_join(mapping, by = "library", relationship = "many-to-one")
  # Check identities, not just totals, against the archived 549-call validation.
  archive <- readr::read_tsv(files[["archive_calls"]], show_col_types = FALSE)
  for (library in mapping$library) {
    ours <- dplyr::filter(sural, .data$library == .env$library)
    reference <- dplyr::filter(archive,
      .data$run_id == paste0("SURAL_", .env$library, "_5_TCR_CELLRANGER_BAM"))
    key <- function(b, ch, aa) paste(sub("-[0-9]+$", "", b), ch, aa)
    stopifnot(setequal(key(ours$barcode, ours$chain, ours$clonotype),
      key(reference$barcode, reference$chain, reference$cdr3_aa)))
  }
  p18 <- dplyr::bind_rows(
    extract_csf_pbmc_tra(tcr_contigs, "P18") |> dplyr::mutate(chain = "TRA"),
    extract_csf_pbmc_trb(tcr_contigs, "P18") |>
      dplyr::rename(clonotype = TRB_CDR3aa) |> dplyr::mutate(chain = "TRB")
  )
  cell_calls <- dplyr::bind_rows(p18,
    read_sn19_tcr_contigs(files[["SN19_CSF"]], "CSF"),
    read_sn19_tcr_contigs(files[["SN19_PBMC"]], "PBMC"),
    dplyr::select(sural, -panel, -diagnosis))
  stopifnot(!anyDuplicated(cell_calls[c("patient", "tissue", "cell_id", "chain", "clonotype")]))
  alpha <- build_chain_tissue_tracking(dplyr::filter(cell_calls, .data$chain == "TRA"), mapping$patient)
  beta <- build_chain_tissue_tracking(dplyr::filter(cell_calls, .data$chain == "TRB"), mapping$patient)
  tag <- function(x) x |>
    dplyr::mutate(patient = as.character(.data$patient)) |>
    dplyr::left_join(dplyr::select(mapping, patient, panel), by = "patient") |>
    dplyr::mutate(panel = factor(.data$panel, levels = mapping$panel))
  bind_chains <- function(component) tag(dplyr::bind_rows(
    dplyr::mutate(alpha[[component]], chain = "TRA"),
    dplyr::mutate(beta[[component]], chain = "TRB")))
  normalized <- prepare_sural_tcr_normalized_intersections(beta, list(alpha = alpha)) |> tag()
  counts <- cell_calls |>
    dplyr::group_by(.data$patient, .data$tissue, .data$chain) |>
    dplyr::summarise(cells = dplyr::n_distinct(.data$cell_id), calls = dplyr::n(),
      unique_cdr3 = dplyr::n_distinct(.data$clonotype), .groups = "drop")
  shared <- bind_chains("sural_shared")
  shared_calls <- dplyr::semi_join(cell_calls, shared, by = c("patient", "chain", "clonotype"))
  list(design = mapping, input_counts = counts, sural_calls = sural,
    cell_calls = cell_calls, tracking = bind_chains("tracking"),
    intersections = bind_chains("intersections"), normalized = normalized,
    shared = shared, shared_calls = shared_calls,
    sources = tibble::tibble(input = names(files), path = unname(files)))
}

read_fiveprime_trust4_calls <- function(path) {
  # Match archive locus assignment: a recognized V locus takes precedence over
  # C, including TRD/TRG. Do not reclassify a TRDV call as TRA from its C gene.
  report <- readr::read_tsv(path, show_col_types = FALSE, name_repair = "minimal")
  names(report)[1] <- "barcode"
  report |>
    tidyr::pivot_longer(dplyr::all_of(c("chain1", "chain2", "secondary_chain1", "secondary_chain2")),
      names_to = "slot", values_to = "call") |>
    tidyr::separate_longer_delim("call", delim = ";") |>
    dplyr::filter(!is.na(.data$call), .data$call != "*") |>
    tidyr::separate_wider_delim("call", delim = ",",
      names = c("V", "D", "J", "C", "nt", "cdr3", "reads", "consensus", "similarity", "complete")) |>
    dplyr::mutate(chain = dplyr::if_else(
      substr(.data$V, 1, 3) %in% c("TRA", "TRB", "TRG", "TRD", "IGH", "IGK", "IGL"),
      substr(.data$V, 1, 3), substr(.data$C, 1, 3)),
      barcode = sub("-[0-9]+$", "", .data$barcode), cdr3 = toupper(trimws(.data$cdr3)),
      reads = as.numeric(.data$reads), complete = .data$complete == "1") |>
    dplyr::filter(.data$chain %in% c("TRA", "TRB"), nchar(.data$nt) %% 3L == 0L,
      !is.na(.data$cdr3), grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", .data$cdr3)) |>
    dplyr::group_by(.data$barcode, .data$chain, .data$cdr3) |>
    dplyr::summarise(reads = max(.data$reads), complete = any(.data$complete),
      V = paste(sort(unique(.data$V)), collapse = ";"),
      J = paste(sort(unique(.data$J)), collapse = ";"), .groups = "drop")
}

write_fiveprime_tcr_comparison <- function(comparison) {
  root <- "results/targets/trust4_5prime_tcr_bam/cross_tissue_tcr"
  paths <- character()
  save <- function(plot, name, width, height) {
    path <- file.path(root, name)
    ensure_parent_dir(path)
    ggplot2::ggsave(path, plot, width = width, height = height)
    paths <<- c(paths, path)
  }
  colors <- c("CSF + blood" = "#6C5CE7", "CSF + sural" = "#D1495B",
    "blood + sural" = "#00798C", "CSF + blood + sural" = "#E09F3E")
  caption <- "Sural: BAM-derived TRUST4 on 5prime TCR, restricted to matching GEX-called cells; no T-cell annotation requirement."
  for (chain_name in c("TRA", "TRB")) {
    data <- dplyr::filter(comparison$intersections, .data$chain == .env$chain_name,
      grepl("\\+", .data$presence))
    p <- ggplot2::ggplot(data, ggplot2::aes(presence, clonotype_count, fill = presence)) +
      ggplot2::geom_col(width = 0.75) +
      ggplot2::geom_text(ggplot2::aes(label = clonotype_count), vjust = -0.3, size = 3.5) +
      ggplot2::facet_wrap(~panel, nrow = 1, drop = FALSE) +
      ggplot2::scale_fill_manual(values = colors, guide = "none") +
      ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(), expand = ggplot2::expansion(mult = c(0, 0.12))) +
      ggplot2::labs(title = paste(chain_name, "exact tissue intersections"),
        subtitle = "5prime TCR / TRUST4 - BAM-derived in both samples", x = NULL, y = "Clonotypes",
        caption = caption) + ggplot2::theme_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    save(p, paste0(tolower(chain_name), "_shared_tissue_intersections.pdf"), 10, 5)
    data <- comparison$shared |>
      dplyr::filter(.data$chain == .env$chain_name) |>
      tidyr::pivot_longer(dplyr::starts_with("cell_count_"), names_to = "tissue",
        names_prefix = "cell_count_", values_to = "cell_count") |>
      dplyr::mutate(tissue = factor(.data$tissue, levels = c("CSF", "PBMC", "Sural")))
    if (nrow(data)) {
      p <- ggplot2::ggplot(data, ggplot2::aes(tissue, clonotype)) +
        ggplot2::geom_point(ggplot2::aes(size = cell_count, fill = tissue, alpha = cell_count > 0),
          shape = 21, color = "black", stroke = 0.25) +
        ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_y", drop = FALSE) +
        ggplot2::scale_fill_manual(values = c(CSF = "#D1495B", PBMC = "#3264A8", Sural = "#E09F3E"), guide = "none") +
        ggplot2::scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.08), guide = "none") +
        ggplot2::scale_size_continuous(range = c(1.5, 7)) + ggplot2::theme_classic()
    } else {
      p <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
        label = paste("No sural-shared", chain_name, "clonotypes detected")) + ggplot2::theme_void()
    }
    p <- p + ggplot2::labs(title = paste("Sural", chain_name, "clonotypes across tissues"),
      x = NULL, y = "CDR3 amino-acid sequence", size = "Cells", caption = caption)
    n_sequences <- max(c(0, table(dplyr::filter(comparison$shared, .data$chain == .env$chain_name)$patient)))
    save(p, paste0("sural_shared_", tolower(chain_name), "_clonotype_tracking.pdf"),
      12, max(5, 2 + 0.23 * n_sequences))
  }
  p <- ggplot2::ggplot(comparison$normalized, ggplot2::aes(intersection, jaccard_percent, fill = intersection)) +
    ggplot2::geom_col(width = 0.75) + ggplot2::geom_text(ggplot2::aes(label = count_label), vjust = -0.3, size = 3) +
    ggplot2::facet_grid(chain ~ panel) + ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::scale_y_continuous(labels = scales::label_percent(scale = 1), expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = "Normalized exact TCR overlap: 5prime TCR / TRUST4 BAM-derived",
      subtitle = paste(
        "Sural: filtered to matching 5prime GEX-called cells; no annotated-T-cell restriction",
        "Jaccard overlap; labels show shared/union clonotypes", sep = "\n"
      ), x = NULL, y = "Jaccard overlap",
      caption = "Pairwise overlaps include three-tissue matches.") + ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save(p, "normalized_tra_trb_tissue_intersections.pdf", 11, 8)
  workbook <- file.path(root, "fiveprime_tcr_comparison.xlsx")
  writexl::write_xlsx(comparison[c("input_counts", "tracking", "normalized", "shared_calls", "sural_calls")], workbook)
  report <- file.path(root, "README.md")
  summary <- tidyr::crossing(patient = comparison$design$patient, chain = c("TRA", "TRB")) |>
    dplyr::left_join(comparison$shared |>
      dplyr::group_by(.data$patient, .data$chain) |>
      dplyr::summarise(CSF_sural = sum(.data$cell_count_CSF > 0),
        PBMC_sural = sum(.data$cell_count_PBMC > 0),
        all_three = sum(.data$cell_count_CSF > 0 & .data$cell_count_PBMC > 0), .groups = "drop"),
      by = c("patient", "chain")) |>
    dplyr::mutate(dplyr::across(where(is.numeric), ~tidyr::replace_na(.x, 0L)))
  rows <- vapply(seq_len(nrow(summary)), function(i) paste0("| ",
    paste(unlist(lapply(summary[i, ], as.character)), collapse = " | "), " |"), character(1))
  writeLines(c(
    "# 5prime TCR / TRUST4 — BAM-derived cross-tissue comparison", "",
    "Patients: GM_SN / P18 (CIDP) and SN19 (CIAP). SN19 is retained as its library identifier; no unverified study patient number is assigned.", "",
    "Sural inputs in both samples are TRUST4 reconstructions from Cell Ranger BAM-derived reads and corrected CB/UB tags. Use only productive TRA/TRB calls whose barcodes are in the matching 5prime GEX called-cell list. Primary and secondary chains are included. No complete-assembly, support-count, paired-chain or independently annotated-T-cell requirement is imposed. These are candidate receptors in called cells, not validated T-cell assignments.", "",
    "GM_SN contributes 13 calls on 13 called cells; SN19 contributes 536 calls on 456 called cells. Exact barcode/chain/CDR3 identities are checked against the archived validated summary. SN19 raw-FASTQ TRUST4 is not mixed into this comparison.", "",
    "P18 CSF/PBMC uses the existing Vireo-assigned 10x VDJ inputs. SN19 CSF and blood use its directly named Cell Ranger multi filtered VDJ outputs. Both use cell-associated, high-confidence, productive contigs and the established CDR3 checks (5–30 aa, C...F/W, no X/stop). Sural calls instead use the archived productive-call definition (in-frame, canonical amino acids); their counts are preserved without adding the historical length/end-motif filters.", "",
    "Exact CDR3 amino-acid matching is separate for TRA and TRB. No paired receptors are inferred. Raw bars use exclusive tissue categories; Jaccard plots use inclusive intersections divided by the relevant tissue union. Frequencies in the workbook use cell-clonotype assignments, following the historical tracking function.", "",
    "The BAM input workflow is matched, but sample chemistry, depth and upstream Cell Ranger processing can differ. Existing historical and CIRC-TCR outputs are unchanged. Cell-subtype enrichment is not inferred for the unannotated 5prime sural cells.", "",
    "## Sural-shared CDR3s", "",
    "| Patient | Chain | Shared with CSF | Shared with PBMC | All three tissues |",
    "|---|---|---:|---:|---:|", rows, "",
    "These are distinct sequences, not cells. Pairwise columns include three-tissue matches.", "",
    "## Inputs", "",
    paste0("- `", comparison$sources$input, "`: `", comparison$sources$path, "`"), "",
    "Remote root: mzhlab:/home/ubuntu/mzhlab/Rawdata/project.x30.SEED_PNP/. Sural source archive: TRUST4/20261006_5prime_TCR_BAM/. SN19 CSF/PBMC: CellRanger/pbmc_csf/2026_Revision_Samples/{CSF_SN19,BLOOD_SN19}/. Run provenance and Cell Ranger invocations accompany the local inputs."
  ), report)
  c(paths, workbook, report)
}
