test_that("cruce espacial GFF (escala cromosómica) respeta hebra, armonización y deduplicación intra-locus", {
  ref_raw <- GenomicRanges::GRanges(
    seqnames = c("Storvum_Chr01", "Storvum_Chr01", "Storvum_Chr02"),
    ranges   = IRanges::IRanges(start = c(1000, 5000, 2000), end = c(2500, 6500, 3500)),
    strand   = c("+", "-", "+"),
    type     = c("gene", "gene", "gene"),
    ID       = c("gene:Sol01g0010", "gene:Sol01g0020", "gene:Sol02g0010")
  )
  ref_gr <- filter_gff_features(ref_raw, feature_type = "gene")

  captus_gr <- GenomicRanges::GRanges(
    seqnames = c("Chr01", "Chr01", "Chr01", "Chr02"),
    ranges   = IRanges::IRanges(start = c(1100, 1200, 5200, 8000), end = c(2000, 1900, 6100, 9000)),
    strand   = c("+", "+", "+", "+"),
    Name     = c("OG0001__00", "OG0001__01", "OG0002__00", "OG0003__00")
  )

  cruces <- find_spatial_overlaps(query_gff = captus_gr, subject_gff = ref_gr, ignore_strand = FALSE)

  # OG0002__00 está en hebra '+' mientras que Sol01g0020 está en '-', por lo que no debe cruzar
  # OG0003__00 cae en región intergénica distal (8000-9000), tampoco cruza
  expect_equal(nrow(cruces), 2L)
  expect_setequal(cruces$ID_Captus, c("OG0001__00", "OG0001__01"))
  expect_true(all(cruces$Locus_Ref_Limpio == "Sol01g0010"))

  dict_df <- data.frame(
    Locus_Benoit = c("Sol01g0010", "Sol01g0020"),
    OG_Benoit    = c("OG0001", "OG0002"),
    stringsAsFactors = FALSE
  )

  clasif <- classify_spatial_hits(
    df_cruces = cruces,
    dict_ref = dict_df,
    locus_col = "Locus_Ref_Limpio",
    dict_locus_col = "Locus_Benoit",
    dict_og_col = "OG_Benoit"
  )
  expect_true(all(clasif$Validacion_Espacial == "Homologo_Valido"))

  # Dos contigs sobre el mismo locus Sol01g0010: resolve_redundancies conserva solo el de mayor ref_len_matched y pct_recovered
  df_integrado <- data.frame(
    ID_GFF_Compatible       = c("OG0001__00", "OG0001__01", "OG0003__00"),
    Locus_Ref_Limpio        = c("Sol01g0010", "Sol01g0010", NA_character_),
    Validacion_Espacial     = c("Homologo_Valido", "Homologo_Valido", "Hit_Espurio"),
    Doble_Control_Biologico = c("1_Validado_Benoit_Exacto", "1_Validado_Benoit_Exacto", "4_Ruido_Intergenico_o_Intron"),
    pct_identity            = c(97.5, 89.2, 61.0),
    ref_len_matched         = c(450L, 210L, 120L),
    pct_recovered           = c(91.0, 42.0, 25.0),
    score                   = c(0.95, 0.72, 0.31),
    wscore                  = c(0.90, 0.58, 0.20),
    stringsAsFactors        = FALSE
  )

  dedup <- resolve_redundancies(df_integrado, locus_col = "Locus_Ref_Limpio", class_col = "Validacion_Espacial")
  expect_equal(sum(dedup$Validacion_Espacial == "Homologo_Valido"), 1L)
  expect_equal(dedup$ID_GFF_Compatible[dedup$Validacion_Espacial == "Homologo_Valido"], "OG0001__00")
  expect_equal(
    dedup$Doble_Control_Biologico[dedup$ID_GFF_Compatible == "OG0001__01"],
    "5_Homologo_Redundante_Degradado"
  )
  expect_false(any(grepl("^delta_", colnames(dedup))))
})

test_that("ruta genome_scale = 'contig' extrae Target multiexón y reconcilia puente 1:N OG<->HOG sin desempate arbitrario", {
  # Simular 5 registros multiexón en GFF de CAPTUS con formato real de contigs (gNNNN.t1-OG...):
  # - OG0001461__00 (2 exones) apunta al locus g1001.t1 (subclado hermano HOG_A, n_probes = 1)
  # - OG0001461__01 apunta al locus g1002.t1 (subclado hermano HOG_B, n_probes = 1) -> ambos deben validarse
  # - OG0001461__02 apunta a g1003.t1 (HOG extranjero HOG_Z) -> Hit_Espurio (3_Hit_Cruzado_OG_Vecino)
  # - OG0004244__00 apunta a g1004.t1 (sin anotación en diccionario) -> Hit_Espurio (4_Expansion_No_Anotada_o_Ruido)
  captus_contig_gr <- GenomicRanges::GRanges(
    seqnames = c("ctg_01", "ctg_01", "ctg_02", "ctg_03", "ctg_04"),
    ranges   = IRanges::IRanges(start = c(100, 450, 200, 300, 500), end = c(320, 700, 620, 750, 900)),
    strand   = c("+", "+", "-", "+", "+"),
    type     = rep("protein_match:NUC", 5),
    Name     = c("OG0001461__00", "OG0001461__00", "OG0001461__01", "OG0001461__02", "OG0004244__00"),
    Target   = c(
      "g1001.t1-OG0001461 1 120",
      "g1001.t1-OG0001461 121 250",
      "g1002.t1-OG0001461 1 240",
      "g1003.t1-OG0001461 1 180",
      "g1004.t1-OG0004244 1 200"
    )
  )

  cruces_ctg <- extract_target_loci_from_gff(captus_contig_gr)
  expect_equal(nrow(cruces_ctg), 4L)
  expect_setequal(cruces_ctg$ID_Captus, c("OG0001461__00", "OG0001461__01", "OG0001461__02", "OG0004244__00"))
  expect_equal(cruces_ctg$Locus_Ref_Limpio[cruces_ctg$ID_Captus == "OG0001461__00"], "g1001.t1")
  expect_equal(cruces_ctg$Locus_Ref_Limpio[cruces_ctg$ID_Captus == "OG0001461__01"], "g1002.t1")
  expect_equal(cruces_ctg$Num_Gen[cruces_ctg$ID_Captus == "OG0001461__00"], 1001)

  dict_contig <- data.frame(
    Locus_Benoit = c("g1001.t1", "g1002.t1", "g1003.t1"),
    OG_Benoit    = c("N0.HOG0000101", "N0.HOG0000102", "N0.HOG9999999"),
    stringsAsFactors = FALSE
  )
  # Puente 1:N con empate exacto n_probes = 1 entre dos subclados hermanos de OG0001461
  puente_1n <- data.frame(
    OG_ID           = c("OG0001461", "OG0001461", "OG0004244", "OG0004244"),
    HOG_ID          = c("N0.HOG0000101", "N0.HOG0000102", "N0.HOG0000201", "N0.HOG0000202"),
    n_probes        = c(1L, 1L, 2L, 1L),
    n_hogs_por_og   = c(2L, 2L, 2L, 2L),
    relacion_og_hog = rep("1:N_subclados", 4),
    stringsAsFactors = FALSE
  )
  attr(dict_contig, "puente_og_hog") <- puente_1n
  attr(dict_contig, "genome_scale")  <- "contig"

  clasif_ctg <- classify_spatial_hits(
    df_cruces = cruces_ctg,
    dict_ref = dict_contig,
    locus_col = "Locus_Ref_Limpio",
    dict_locus_col = "Locus_Benoit",
    dict_og_col = "OG_Benoit"
  )

  # Ambos subclados hermanos (HOG0000101 y HOG0000102) se validan sin desempate arbitrario
  expect_equal(clasif_ctg$Validacion_Espacial[clasif_ctg$ID_Captus == "OG0001461__00"], "Homologo_Valido")
  expect_equal(clasif_ctg$Validacion_Espacial[clasif_ctg$ID_Captus == "OG0001461__01"], "Homologo_Valido")
  expect_equal(clasif_ctg$Doble_Control_Biologico[clasif_ctg$ID_Captus == "OG0001461__00"], "1_Validado_Exacto")
  expect_equal(clasif_ctg$Doble_Control_Biologico[clasif_ctg$ID_Captus == "OG0001461__01"], "1_Validado_Exacto")

  # HOG extranjero y locus no anotado quedan como Hit_Espurio
  expect_equal(clasif_ctg$Validacion_Espacial[clasif_ctg$ID_Captus == "OG0001461__02"], "Hit_Espurio")
  expect_equal(clasif_ctg$Doble_Control_Biologico[clasif_ctg$ID_Captus == "OG0001461__02"], "3_Hit_Cruzado_OG_Vecino")
  expect_equal(clasif_ctg$Validacion_Espacial[clasif_ctg$ID_Captus == "OG0004244__00"], "Hit_Espurio")
  expect_equal(clasif_ctg$Doble_Control_Biologico[clasif_ctg$ID_Captus == "OG0004244__00"], "4_Expansion_No_Anotada_o_Ruido")
})

test_that("extract_cnv_matrix resuelve exactamente los casos borde de conteo de copias", {
  # Caso A: 0 secuencias válidas
  df_empty <- data.frame(
    Sample             = c("S1", "S1"),
    Locus_Ortogrupo    = c("OG1", "OG2"),
    pct_recovered      = c(85.0, 90.0),
    Veredicto_Consenso = c("Hit_Espurio", "Hit_Espurio"),
    stringsAsFactors   = FALSE
  )
  res_empty <- extract_cnv_matrix(df_empty, cov_threshold = 50.0)
  expect_equal(nrow(res_empty$cnv_matrix), 0L)
  expect_equal(nrow(res_empty$functional_genes), 0L)

  # Casos B, C y D combinados
  df_edges <- data.frame(
    Sample             = c("S1", "S1", "S1", "S1", "S2"),
    Locus_Ortogrupo    = c("OG_LowPrimary", "OG_Boundary", "OG_Boundary", "OG_Boundary", "OG_LowPrimary"),
    ID_Secuencia       = c("seq1", "seq2", "seq3", "seq4", "seq5"),
    pct_recovered      = c(28.0, 92.0, 50.0, 49.99, 88.0),
    Veredicto_Consenso = rep("Homologo_Valido", 5),
    stringsAsFactors   = FALSE
  )

  res_edges <- extract_cnv_matrix(df_edges, cov_threshold = 50.0)
  mat <- res_edges$cnv_matrix

  row_low <- mat[mat$Locus_Ortogrupo == "OG_LowPrimary", , drop = FALSE]
  row_bnd <- mat[mat$Locus_Ortogrupo == "OG_Boundary", , drop = FALSE]

  expect_equal(as.integer(row_low$S1), 1L)
  expect_equal(as.integer(row_low$S2), 1L)
  expect_equal(as.integer(row_bnd$S1), 2L)
  expect_equal(as.integer(row_bnd$S2), 0L)

  ann_bnd <- res_edges$cnv_annotated %>%
    dplyr::filter(Sample == "S1", Locus_Ortogrupo == "OG_Boundary") %>%
    dplyr::arrange(dplyr::desc(pct_recovered))
  expect_equal(
    ann_bnd$Clasificacion_Copia,
    c("Copia_Principal", "Homologo_Confirmado", "No_Contado")
  )
})

test_that("concordancia CNV por ortogrupo y curva 30%-95% con contraste Sin_Filtro_ML cumplen invariantes", {
  df_sim <- data.frame(
    Sample              = c("S1", "S1", "S1", "S1", "S1"),
    Locus_Ortogrupo     = c("OG1", "OG2", "OG2", "OG3", "OG4"),
    pct_recovered       = c(94.0, 91.0, 82.0, 35.0, 88.0),
    Veredicto_Consenso  = c("Homologo_Valido", "Homologo_Valido", "Homologo_Valido", "Hit_Espurio", "Homologo_Valido"),
    Validacion_Espacial = c("Homologo_Valido", "Homologo_Valido", "Homologo_Valido", "Hit_Espurio", "Homologo_Valido"),
    stringsAsFactors    = FALSE
  )

  conc <- evaluate_cnv_concordance(df_sim, cov_threshold = 50.0)
  expect_equal(conc$summary$N_Ortogrupos, 4L)
  expect_equal(conc$summary$Concordancia_Exacta, 1.0)
  expect_equal(conc$summary$Spearman_Rho, 1.0, tolerance = 1e-12)
  expect_equal(conc$summary$Kappa_Cuadratico, 1.0, tolerance = 1e-12)
  expect_equal(conc$summary$RMSE, 0.0, tolerance = 1e-12)

  sens_dual <- evaluate_cnv_threshold_sensitivity(
    df_sim,
    thresholds = seq(30, 95, by = 5),
    include_unfiltered = TRUE
  )
  expect_equal(nrow(sens_dual), 28L)
  expect_setequal(unique(sens_dual$Regimen), c("Consenso_7_Modelos", "Sin_Filtro_ML"))

  sens_cons <- sens_dual[sens_dual$Regimen == "Consenso_7_Modelos", , drop = FALSE]
  expect_true(all(diff(sens_cons$Copias_Totales_Estimadas) <= 0))
  # A 85% (> 82%), la copia secundaria de OG2 cae a No_Contado, demostrando sensibilidad en el codo >80%
  expect_lt(
    sens_cons$Copias_Totales_Estimadas[sens_cons$Umbral_Cobertura == 85],
    sens_cons$Copias_Totales_Estimadas[sens_cons$Umbral_Cobertura == 80]
  )
})
