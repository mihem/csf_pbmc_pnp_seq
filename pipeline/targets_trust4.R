targets_trust4 <- list(
  tar_target(
    sural_5prime_tcr_files,
    fiveprime_tcr_input_files(),
    format = "file"
  ),
  tar_target(
    sural_5prime_tcr_comparison,
    prepare_fiveprime_tcr_comparison(sural_5prime_tcr_files, tcr_contigs)
  ),
  tar_target(
    sural_5prime_tcr_output_files,
    write_fiveprime_tcr_comparison(sural_5prime_tcr_comparison),
    format = "file"
  ),
  tar_target(
    sural_trust4_gm_3prime_file,
    "raw/sural/trust4_v2_r2/GM_SN_TRUST4_output_barcode_report.tsv",
    format = "file"
  ),
  tar_target(
    sural_trust4_library_comparison,
    prepare_trust4_library_comparison(
      sural_trust4_gm_3prime_file, sural_metadata_umap,
      sural_trust4_v2_tcr_contigs, sural_trust4_v2_combined_tcr,
      sural_trust4_v2_analysis
    )
  ),
  tar_target(
    sural_trust4_library_comparison_files,
    write_trust4_library_comparison(sural_trust4_library_comparison),
    format = "file"
  ),
  tar_target(
    sural_circtcr_cross_tissue,
    prepare_circtcr_cross_tissue(
      sural_receptor_localization, sural_trust4_v2_tcr_contigs,
      sc_tcr, sural_tcr_cluster_enrichment_config
    )
  ),
  tar_target(
    sural_circtcr_cross_tissue_files,
    write_circtcr_cross_tissue(sural_circtcr_cross_tissue),
    format = "file"
  ),
  tar_target(
    sural_receptor_localization_manifest,
    discover_sural_receptor_localization(sural_receptor_localization_design())
  ),
  tar_target(
    sural_receptor_localization_files,
    collect_sural_receptor_localization_files(sural_receptor_localization_manifest),
    format = "file"
  ),
  tar_target(
    sural_receptor_localization_5prime_file,
    "raw/sural/trust4_v2_r2/supplemental/GM_SN_5_TRUST4_output_barcode_report.tsv",
    format = "file"
  ),
  tar_target(
    sural_receptor_localization,
    prepare_sural_receptor_localization(
      sural_receptor_localization_manifest, sural_receptor_localization_files,
      sural_metadata_umap, sural_ic_metadata_umap,
      sural_receptor_localization_5prime_file
    )
  ),
  tar_target(
    sural_receptor_localization_outputs,
    write_sural_receptor_localization(sural_receptor_localization, sural_ic_metadata_umap),
    format = "file"
  ),
  tar_target(
    sural_trust4_5prime_maps,
    list(
      sample_map = replace_trust4_library(
        trust4_discovery_config$sample_map, "GM_SN", "GM_SN_5"
      ),
      patient_map = replace_trust4_library(
        trust4_patient_config$patient_map, "GM_SN", "GM_SN_5"
      )
    )
  ),
  tar_target(
    sural_trust4_v2_supplement,
    list(
      library_id = "SN16",
      sample = "S07",
      patient = "P38",
      pseudonym = "PNP52"
    )
  ),
  tar_target(
    sural_trust4_v2_maps,
    list(
      sample_map = c(
        sural_trust4_5prime_maps$sample_map,
        stats::setNames(
          sural_trust4_v2_supplement$sample,
          sural_trust4_v2_supplement$library_id
        )
      ),
      patient_map = c(
        sural_trust4_5prime_maps$patient_map,
        stats::setNames(
          sural_trust4_v2_supplement$patient,
          sural_trust4_v2_supplement$library_id
        )
      )
    )
  ),
  tar_target(
    sural_tcr_cluster_enrichment_config,
    list(
      permutations = 10000L,
      seed = 20260906L,
      min_shared_clonotypes = 3L
    )
  ),
  tar_target(
    sural_trust4_v2_manifest,
    discover_sural_trust4_inputs(
      file.path("raw", "sural", "trust4_v2_r2"),
      sural_trust4_v2_maps$sample_map
    )
  ),
  tar_target(
    sural_trust4_v2_files,
    sural_trust4_input_files(sural_trust4_v2_manifest),
    format = "file"
  ),
  tar_target(
    supplemental_tcr_contigs,
    import_supplemental_tcr_contigs(
      tcr_manifest,
      tcr_files,
      donor_assignments,
      sural_trust4_v2_maps$patient_map,
      stats::setNames(
        sural_trust4_v2_supplement$pseudonym,
        sural_trust4_v2_supplement$library_id
      )
    )
  ),
  tar_target(
    supplemental_combined_tcr,
    combine_tcr_contigs(supplemental_tcr_contigs)
  ),
  tar_target(
    sural_trust4_v2_tcr_contigs,
    extend_tcr_samples(tcr_contigs, supplemental_tcr_contigs)
  ),
  tar_target(
    sural_trust4_v2_combined_tcr,
    extend_tcr_samples(combined_tcr, supplemental_combined_tcr)
  ),
  tar_target(
    sural_metadata_umap_file,
    trust4_config$paths$sural_metadata_umap,
    format = "file"
  ),
  tar_target(
    sural_trust4_manifest,
    discover_sural_trust4_inputs(
      trust4_config$paths$sural_trust4,
      sural_trust4_5prime_maps$sample_map
    )
  ),
  tar_target(
    sural_trust4_files,
    sural_trust4_input_files(sural_trust4_manifest),
    format = "file"
  ),
  tar_target(
    sural_metadata_umap,
    read_sural_metadata_umap(
      sural_metadata_umap_file,
      trust4_main_config$reduction
    )
  ),
  tar_target(
    sural_trust4_mapped,
    map_sural_trust4_barcodes(
      sural_trust4_manifest,
      sural_trust4_files,
      sural_metadata_umap,
      trust4_main_config$cluster_column
    )
  ),
  tar_target(
    sural_trust4_table_file,
    write_sural_trust4_table(sural_trust4_mapped),
    format = "file"
  ),
  tar_target(
    sural_trust4_umap_file,
    write_sural_trust4_umap(
      sural_metadata_umap,
      sural_trust4_mapped
    ),
    format = "file"
  ),
  tar_target(
    sural_trust4_cluster_summary_file,
    write_sural_trust4_cluster_summary(sural_trust4_mapped),
    format = "file"
  ),
  tar_target(
    sural_ic_metadata_umap_file,
    trust4_config$paths$sural_ic_metadata_umap,
    format = "file"
  ),
  tar_target(
    sural_ic_metadata_umap,
    read_sural_metadata_umap(
      sural_ic_metadata_umap_file,
      trust4_ic_config$ic_reduction
    )
  ),
  tar_target(
    sural_ic_trust4_mapped,
    map_sural_trust4_barcodes(
      sural_trust4_manifest,
      sural_trust4_files,
      sural_ic_metadata_umap,
      trust4_ic_config$ic_cluster_column
    )
  ),
  tar_target(
    sural_trust4_v2_mapped,
    map_sural_trust4_barcodes(
      sural_trust4_v2_manifest,
      sural_trust4_v2_files,
      sural_metadata_umap,
      trust4_main_config$cluster_column
    )
  ),
  tar_target(
    sural_ic_trust4_v2_mapped,
    map_sural_trust4_barcodes(
      sural_trust4_v2_manifest,
      sural_trust4_v2_files,
      sural_ic_metadata_umap,
      trust4_ic_config$ic_cluster_column
    )
  ),
  tar_target(
    sural_ic_trust4_table_file,
    write_sural_trust4_table(
      sural_ic_trust4_mapped,
      "trust4_immune_cells_with_subclusters.xlsx"
    ),
    format = "file"
  ),
  tar_target(
    sural_ic_trust4_umap_file,
    write_sural_trust4_umap(
      sural_ic_metadata_umap,
      sural_ic_trust4_mapped,
      "trust4_immune_cells_umap.png",
      "Immune cells with TRUST4 receptor calls"
    ),
    format = "file"
  ),
  tar_target(
    sural_ic_trust4_cluster_summary_file,
    write_sural_trust4_cluster_summary(
      sural_ic_trust4_mapped,
      "trust4_receptor_cells_by_immune_subcluster.pdf",
      "TRUST4 receptor-positive cells by immune subcluster"
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_cross_tissue_comparison,
    prepare_sural_tcr_comparison(
      tcr_contigs,
      sural_trust4_mapped$records,
      sural_trust4_5prime_maps$patient_map
    )
  ),
  tar_target(
    sural_tcr_cross_tissue_workbook_file,
    write_sural_tcr_comparison_workbook(
      sural_tcr_cross_tissue_comparison
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_intersection_plot_file,
    write_sural_tcr_intersection_plot(
      sural_tcr_cross_tissue_comparison
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_tracking_plot_file,
    write_sural_tcr_tracking_plot(
      sural_tcr_cross_tissue_comparison
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_chain_comparisons,
    prepare_sural_tcr_chain_comparisons(
      tcr_contigs,
      combined_tcr,
      sural_trust4_mapped$records,
      sural_trust4_5prime_maps$patient_map
    )
  ),
  tar_target(
    sural_tcr_intersection_cluster_compositions,
    list(
      trb = prepare_tcr_intersection_cluster_composition(
        sural_tcr_cross_tissue_comparison,
        "TRB_CDR3aa",
        sc_tcr,
        sural_trust4_mapped$records
      ),
      tra = prepare_tcr_intersection_cluster_composition(
        sural_tcr_chain_comparisons$alpha,
        "clonotype",
        sc_tcr,
        sural_trust4_mapped$records
      )
    )
  ),
  tar_target(
    sural_tcr_cluster_enrichment,
    prepare_sural_tcr_cluster_enrichment(
      sural_tcr_cross_tissue_comparison,
      sural_tcr_chain_comparisons,
      sc_tcr,
      sural_tcr_cluster_enrichment_config$permutations,
      sural_tcr_cluster_enrichment_config$seed,
      sural_tcr_cluster_enrichment_config$min_shared_clonotypes
    )
  ),
  tar_target(
    sural_tcr_cluster_enrichment_workbook_file,
    write_sural_tcr_cluster_enrichment_workbook(
      sural_tcr_cluster_enrichment
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_cluster_enrichment_plot_file,
    write_sural_tcr_cluster_enrichment_plot(sural_tcr_cluster_enrichment),
    format = "file"
  ),
  tar_target(
    sural_trust4_v2_analysis,
    prepare_sural_trust4_v2_analysis(
      sural_trust4_v2_tcr_contigs,
      sural_trust4_v2_combined_tcr,
      sural_trust4_v2_mapped,
      sural_trust4_v2_maps$patient_map,
      sc_tcr,
      sural_tcr_cluster_enrichment_config$permutations,
      sural_tcr_cluster_enrichment_config$seed,
      sural_tcr_cluster_enrichment_config$min_shared_clonotypes
    )
  ),
  tar_target(
    sural_trust4_version_comparison,
    prepare_trust4_version_comparison(
      sural_trust4_mapped,
      sural_ic_trust4_mapped,
      sural_tcr_cross_tissue_comparison,
      sural_tcr_chain_comparisons,
      sural_trust4_v2_mapped,
      sural_ic_trust4_v2_mapped,
      sural_trust4_v2_analysis
    )
  ),
  tar_target(
    sural_trust4_version_comparison_file,
    write_trust4_version_comparison(sural_trust4_version_comparison),
    format = "file"
  ),
  tar_target(
    sural_trust4_v2_output_files,
    write_sural_trust4_v2_outputs(
      sural_trust4_v2_mapped,
      sural_ic_trust4_v2_mapped,
      sural_metadata_umap,
      sural_ic_metadata_umap,
      sural_trust4_v2_analysis
    ),
    format = "file"
  ),
  tar_target(
    sural_trb_intersection_cluster_plot_file,
    write_tcr_intersection_cluster_plot(
      sural_tcr_intersection_cluster_compositions$trb,
      "TRB clonotype",
      "trb_shared_tissue_intersections_by_cluster.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_tra_intersection_cluster_plot_file,
    write_tcr_intersection_cluster_plot(
      sural_tcr_intersection_cluster_compositions$tra,
      "TRA clonotype",
      "tra_shared_tissue_intersections_by_cluster.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_chain_comparison_workbook_file,
    write_sural_chain_comparison_workbook(sural_tcr_chain_comparisons),
    format = "file"
  ),
  tar_target(
    sural_tra_intersection_plot_file,
    write_sural_chain_intersection_plot(
      sural_tcr_chain_comparisons$alpha,
      "TRA",
      "tra_shared_tissue_intersections.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_tra_tracking_plot_file,
    write_sural_chain_tracking_plot(
      sural_tcr_chain_comparisons$alpha,
      "TRA",
      "sural_shared_tra_clonotype_tracking.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_paired_tcr_intersection_plot_file,
    write_sural_chain_intersection_plot(
      sural_tcr_chain_comparisons$paired,
      "paired TRA + TRB",
      "paired_tra_trb_shared_tissue_intersections.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_paired_tcr_tracking_plot_file,
    write_sural_chain_tracking_plot(
      sural_tcr_chain_comparisons$paired,
      "paired TRA + TRB",
      "sural_shared_paired_tra_trb_tracking.pdf"
    ),
    format = "file"
  ),
  tar_target(
    sural_tcr_expansion,
    prepare_sural_tcr_expansion(
      sural_tcr_cross_tissue_comparison,
      sural_tcr_chain_comparisons
    )
  ),
  tar_target(
    sural_tcr_expansion_workbook_file,
    write_sural_tcr_expansion_workbook(sural_tcr_expansion),
    format = "file"
  ),
  tar_target(
    sural_tcr_expansion_plot_file,
    write_sural_tcr_expansion_plot(sural_tcr_expansion),
    format = "file"
  )
)
