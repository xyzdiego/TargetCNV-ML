# Funciones de cruce espacial GFF, diccionario de homología 1:N (OG/HOG) y conteo de copias (CNV)

clean_captus_ids <- function(df, ref_col = "ref_name", hit_col = "hit") {
  stopifnot(is.data.frame(df))
  stopifnot(ref_col %in% colnames(df))
  stopifnot(hit_col %in% colnames(df))

  df %>%
    dplyr::mutate(
      OG_Limpio = dplyr::coalesce(
        stringr::str_extract(as.character(.data[[ref_col]]), "OG[0-9]+"),
        as.character(.data[[ref_col]])
      ),
      ID_GFF_Compatible = sprintf("%s__%02d", OG_Limpio, as.numeric(.data[[hit_col]]))
    )
}

filter_gff_features <- function(gff, feature_type = "gene") {
  stopifnot(inherits(gff, "GRanges"))

  filtrado <- gff[gff$type == feature_type]
  if ("ID" %in% colnames(GenomicRanges::mcols(filtrado))) {
    filtrado$Locus_Ref_Limpio <- stringr::str_remove_all(
      as.character(filtrado$ID), "^gene:|\\.[0-9]+$"
    )
  }
  filtrado
}

harmonize_gff_seqlevels <- function(query_gff,
                                    subject_gff,
                                    prefix_regex = "^[Ss]citrullifolium_|^[Ss]torvum_|^contig_") {
  tryCatch({
    q_levels <- unique(as.character(GenomicRanges::seqnames(query_gff)))
    s_levels <- unique(as.character(GenomicRanges::seqnames(subject_gff)))
    if (length(base::intersect(q_levels, s_levels)) == 0) {
      Seqinfo::seqlevels(query_gff) <- stringr::str_remove_all(
        Seqinfo::seqlevels(query_gff), prefix_regex
      )
      Seqinfo::seqlevels(subject_gff) <- stringr::str_remove_all(
        Seqinfo::seqlevels(subject_gff), prefix_regex
      )
    }
  }, error = function(e) {
    warning(
      sprintf("No se pudieron armonizar los seqlevels (%s); se usar\u00e1n los nombres originales.", conditionMessage(e)),
      call. = FALSE
    )
  })
  list(query_gff = query_gff, subject_gff = subject_gff)
}

find_spatial_overlaps <- function(query_gff, subject_gff, ignore_strand = FALSE) {
  stopifnot(inherits(query_gff, "GRanges"))
  stopifnot(inherits(subject_gff, "GRanges"))

  prefix_regex <- "^[Ss]citrullifolium_|^[Ss]torvum_|^contig_"
  harmonized <- harmonize_gff_seqlevels(query_gff, subject_gff, prefix_regex = prefix_regex)
  query_gff <- harmonized$query_gff
  subject_gff <- harmonized$subject_gff

  df_cruces <- tryCatch({
    hits <- GenomicRanges::findOverlaps(
      query = query_gff,
      subject = subject_gff,
      type = "any",
      ignore.strand = ignore_strand
    )
    if (length(hits) == 0) {
      data.frame(Captus_Row = integer(0), Ref_Row = integer(0), stringsAsFactors = FALSE)
    } else {
      data.frame(
        Captus_Row = S4Vectors::queryHits(hits),
        Ref_Row    = S4Vectors::subjectHits(hits),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) {
    warning(
      sprintf("findOverlaps fall\u00f3 (%s); usando comparaci\u00f3n directa de intervalos.", conditionMessage(e)),
      call. = FALSE
    )
    q_seq <- as.character(GenomicRanges::seqnames(query_gff))
    s_seq <- as.character(GenomicRanges::seqnames(subject_gff))
    if (length(base::intersect(unique(q_seq), unique(s_seq))) == 0) {
      q_seq <- stringr::str_remove_all(q_seq, prefix_regex)
      s_seq <- stringr::str_remove_all(s_seq, prefix_regex)
    }
    q_start  <- as.integer(IRanges::start(query_gff))
    q_end    <- as.integer(IRanges::end(query_gff))
    q_strand <- as.character(GenomicRanges::strand(query_gff))

    s_start  <- as.integer(IRanges::start(subject_gff))
    s_end    <- as.integer(IRanges::end(subject_gff))
    s_strand <- as.character(GenomicRanges::strand(subject_gff))

    s_by_seq <- split(seq_along(s_seq), s_seq)
    q_hits_list <- vector("list", length(q_seq))

    for (i in seq_along(q_seq)) {
      cand <- s_by_seq[[q_seq[i]]]
      if (is.null(cand) || length(cand) == 0) next
      ov <- cand[q_start[i] <= s_end[cand] & q_end[i] >= s_start[cand]]
      if (length(ov) == 0) next
      if (!ignore_strand && q_strand[i] != "*") {
        ov <- ov[s_strand[ov] == "*" | s_strand[ov] == q_strand[i]]
      }
      if (length(ov) > 0) {
        q_hits_list[[i]] <- data.frame(Captus_Row = rep.int(i, length(ov)), Ref_Row = ov, stringsAsFactors = FALSE)
      }
    }
    res_df <- dplyr::bind_rows(q_hits_list)
    if (nrow(res_df) == 0) {
      data.frame(Captus_Row = integer(0), Ref_Row = integer(0), stringsAsFactors = FALSE)
    } else {
      res_df
    }
  })

  if (nrow(df_cruces) == 0) {
    return(data.frame(
      Captus_Row = integer(0),
      Ref_Row = integer(0),
      ID_Captus = character(0),
      OG_Captus = character(0),
      Locus_Ref_Limpio = character(0),
      stringsAsFactors = FALSE
    ))
  }

  df_cruces$ID_Captus <- as.character(query_gff$Name[df_cruces$Captus_Row])
  df_cruces$OG_Captus <- dplyr::coalesce(
    stringr::str_extract(df_cruces$ID_Captus, "OG[0-9]+"),
    stringr::str_remove(df_cruces$ID_Captus, "__[0-9]+$")
  )
  df_cruces$Locus_Ref_Limpio <- as.character(subject_gff$Locus_Ref_Limpio[df_cruces$Ref_Row])

  df_cruces
}

extract_target_loci_from_gff <- function(query_gff) {
  stopifnot(inherits(query_gff, "GRanges"))
  if (!"Target" %in% colnames(GenomicRanges::mcols(query_gff))) {
    stop("El GFF de CAPTUS no tiene el atributo 'Target' requerido para escala de contigs.", call. = FALSE)
  }

  data.frame(
    ID_Captus = as.character(query_gff$Name),
    OG_Captus = dplyr::coalesce(
      stringr::str_extract(as.character(query_gff$Name), "OG[0-9]+"),
      stringr::str_remove(as.character(query_gff$Name), "__[0-9]+$")
    ),
    Locus_Ref_Limpio = stringr::str_remove(
      stringr::str_extract(as.character(query_gff$Target), "^\\S+"),
      "-OG[0-9]+$"
    ),
    Contig_Name = as.character(GenomicRanges::seqnames(query_gff)),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      Num_Gen = suppressWarnings(as.numeric(stringr::str_extract(Locus_Ref_Limpio, "(?<=^g)[0-9]+")))
    ) %>%
    dplyr::distinct()
}

load_reference_dictionary <- function(dict_path, species = NULL) {
  stopifnot(file.exists(dict_path))

  pathways_filtro <- c(
    "Phenylpropanoid", "SGAs", "Anthocyanin", "Flavonoid", "Terpenoids",
    "ASs", "UGT", "Metabolites", "Trichome structure",
    "Glandular Trichome, Leaf development",
    "Trichome structure: Trichome differentiation",
    "Trichome structure: Glandular",
    "Trichome structure: Glandular type VI", "Trichome_structure"
  )

  if (grepl("\\.xlsx$", dict_path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Se requiere el paquete 'readxl' para leer diccionarios .xlsx.", call. = FALSE)
    }
    sheets <- readxl::excel_sheets(dict_path)

    # Caso 1: S. stellatiglandulosum (escala de contigs, reconciliación 1:N OG_ID <-> HOG_ID)
    if (!is.null(species) && grepl("stella", species, ignore.case = TRUE) &&
        all(c("CNV_Perez", "Contigs_probe_design", "Sequences_Torva") %in% sheets)) {
      columna_ste <- "S._stellatiglandulosum"
      cnv_ste_raw <- readxl::read_excel(dict_path, sheet = "CNV_Perez") %>%
        dplyr::select(HOG_ID, Probe_ID, dplyr::all_of(columna_ste)) %>%
        dplyr::filter(!is.na(.data[[columna_ste]]) & trimws(.data[[columna_ste]]) != "")
      probes_validos_ste <- cnv_ste_raw$Probe_ID

      contigs_probe_ste <- readxl::read_excel(dict_path, sheet = "Contigs_probe_design") %>%
        dplyr::select(Probe_ID, Contig_name, HOG_ID_Solanum, OG_ID_Pangenomes,
                      Correcte_Contig_Name, Short_name, Pathway, Refseq_RNA, DAVID_Annotation) %>%
        dplyr::filter(Probe_ID %in% probes_validos_ste)

      cnv_ste <- cnv_ste_raw %>%
        dplyr::left_join(
          contigs_probe_ste %>% dplyr::select(Probe_ID, OG_ID = OG_ID_Pangenomes),
          by = "Probe_ID",
          relationship = "many-to-many"
        ) %>%
        dplyr::select(OG_ID, Probe_ID, dplyr::all_of(columna_ste))

      sequences_ste <- readxl::read_excel(dict_path, sheet = "Sequences_Torva") %>%
        dplyr::filter(stringr::str_detect(Assembly, "stellati")) %>%
        dplyr::filter(Probe_ID %in% probes_validos_ste)

      datos_unificados_ste <- cnv_ste %>%
        dplyr::select(-OG_ID) %>%
        dplyr::left_join(contigs_probe_ste, by = "Probe_ID", relationship = "many-to-many") %>%
        dplyr::left_join(
          sequences_ste %>% dplyr::select(-Orthogroup_ID),
          by = "Probe_ID",
          relationship = "many-to-many"
        )

      dict_ste <- datos_unificados_ste %>%
        dplyr::filter(trimws(Pathway) %in% pathways_filtro) %>%
        dplyr::select(-dplyr::all_of(columna_ste)) %>%
        dplyr::left_join(
          sequences_ste %>% dplyr::select(Seq, Orthogroup_ID),
          by = "Seq",
          relationship = "many-to-many"
        ) %>%
        dplyr::filter(!is.na(Contig_ID)) %>%
        dplyr::select(Locus_Benoit = Contig_ID, OG_Benoit = Orthogroup_ID) %>%
        dplyr::mutate(Locus_Benoit = stringr::str_remove(Locus_Benoit, "\\.[0-9]+$")) %>%
        dplyr::distinct()

      # Relación filogenómica completa 1:N entre ortogrupos pangenómicos (OG_ID) y
      # ortogrupos jerárquicos hermanos (HOG_ID en Solanum), ponderada por soporte de sondas
      # (contando pares antes de deduplicar para evitar empates arbitrarios por orden de fila).
      puente_og_hog <- readxl::read_excel(dict_path, sheet = "Contigs_probe_design") %>%
        dplyr::transmute(
          OG_ID  = trimws(as.character(OG_ID_Pangenomes)),
          HOG_ID = trimws(as.character(HOG_ID_Solanum))
        ) %>%
        dplyr::filter(!is.na(OG_ID), nzchar(OG_ID), !is.na(HOG_ID), nzchar(HOG_ID)) %>%
        dplyr::count(OG_ID, HOG_ID, name = "n_probes") %>%
        dplyr::group_by(OG_ID) %>%
        dplyr::mutate(
          n_hogs_por_og = dplyr::n(),
          relacion_og_hog = dplyr::if_else(n_hogs_por_og == 1L, "1:1", "1:N_subclados")
        ) %>%
        dplyr::arrange(OG_ID, dplyr::desc(n_probes), HOG_ID) %>%
        dplyr::ungroup()

      attr(dict_ste, "puente_og_hog") <- puente_og_hog
      attr(dict_ste, "genome_scale")  <- "contig"
      attr(dict_ste, "db_sheets")     <- c("CNV_Perez", "Contigs_probe_design", "Sequences_Torva (Assembly: stellati)")
      return(dict_ste)
    }

    # Caso 2: S. citrullifolium (escala cromosómica)
    if (!is.null(species) && grepl("citr", species, ignore.case = TRUE) &&
        all(c("CNV_Benoit", "Contigs_probe_design", "S._citr") %in% sheets)) {
      cnv_cit <- readxl::read_excel(dict_path, sheet = "CNV_Benoit") %>%
        dplyr::select(OG_ID, Probe_ID, `S._citrullifolium`) %>%
        dplyr::filter(!is.na(`S._citrullifolium`) & trimws(`S._citrullifolium`) != "")
      probes_validos <- cnv_cit$Probe_ID

      contigs_probe <- readxl::read_excel(dict_path, sheet = "Contigs_probe_design") %>%
        dplyr::select(Probe_ID, Contig_name, HOG_ID_Solanum, OG_ID_Pangenomes,
                      Correcte_Contig_Name, Short_name, Pathway, Refseq_RNA, DAVID_Annotation) %>%
        dplyr::filter(Probe_ID %in% probes_validos)

      sequences_cit <- readxl::read_excel(dict_path, sheet = "S._citr") %>%
        dplyr::filter(Probe_ID %in% probes_validos)

      dict_cit <- cnv_cit %>%
        dplyr::select(-OG_ID) %>%
        dplyr::left_join(contigs_probe, by = "Probe_ID", relationship = "many-to-many") %>%
        dplyr::left_join(
          sequences_cit %>% dplyr::select(-Orthogroup_ID),
          by = "Probe_ID",
          relationship = "many-to-many"
        ) %>%
        dplyr::filter(trimws(Pathway) %in% pathways_filtro) %>%
        dplyr::select(-`S._citrullifolium`) %>%
        dplyr::left_join(
          sequences_cit %>% dplyr::select(Seq, Orthogroup_ID),
          by = "Seq",
          relationship = "many-to-many"
        ) %>%
        dplyr::filter(!is.na(Contig_ID)) %>%
        dplyr::select(Locus_Benoit = Contig_ID, OG_Benoit = Orthogroup_ID) %>%
        dplyr::mutate(Locus_Benoit = stringr::str_remove(Locus_Benoit, "\\.[0-9]+$")) %>%
        dplyr::distinct()

      attr(dict_cit, "genome_scale") <- "chromosome"
      attr(dict_cit, "db_sheets")    <- c("CNV_Benoit", "Contigs_probe_design", "S._citr")
      return(dict_cit)
    }

    # Caso 3: S. torvum (especie donante a escala cromosómica)
    if (all(c("CNV_Benoit", "Contigs_probe_design", "Sequences_Torva") %in% sheets)) {
      cnv_benoit <- readxl::read_excel(dict_path, sheet = "CNV_Benoit") %>%
        dplyr::select(OG_ID, Probe_ID, dplyr::any_of(c("S._torvum", "S_torvum")))
      col_torvum <- intersect(c("S._torvum", "S_torvum"), colnames(cnv_benoit))[1]
      if (!is.null(col_torvum) && !is.na(col_torvum)) {
        cnv_benoit <- cnv_benoit %>%
          dplyr::filter(!is.na(.data[[col_torvum]]) & trimws(as.character(.data[[col_torvum]])) != "")
      }
      probes_validos <- cnv_benoit$Probe_ID

      contigs_probe <- readxl::read_excel(dict_path, sheet = "Contigs_probe_design") %>%
        dplyr::select(Probe_ID, Contig_name, HOG_ID_Solanum, OG_ID_Pangenomes,
                      Correcte_Contig_Name, Short_name, Pathway, Refseq_RNA, DAVID_Annotation) %>%
        dplyr::filter(Probe_ID %in% probes_validos)

      sequences_torva <- readxl::read_excel(dict_path, sheet = "Sequences_Torva") %>%
        dplyr::filter(Probe_ID %in% probes_validos)

      datos_unificados <- cnv_benoit %>%
        dplyr::select(-OG_ID) %>%
        dplyr::left_join(contigs_probe, by = "Probe_ID", relationship = "many-to-many") %>%
        dplyr::left_join(
          sequences_torva %>% dplyr::select(-Orthogroup_ID),
          by = "Probe_ID",
          relationship = "many-to-many"
        )

      dict_benoit <- datos_unificados %>%
        dplyr::filter(trimws(Pathway) %in% pathways_filtro,
                      Assembly == "S. torvum Benoit et al") %>%
        dplyr::select(-dplyr::any_of(c("S._torvum", "S_torvum"))) %>%
        dplyr::left_join(
          sequences_torva %>% dplyr::select(Seq, Orthogroup_ID),
          by = "Seq",
          relationship = "many-to-many"
        ) %>%
        dplyr::filter(!is.na(Contig_ID)) %>%
        dplyr::select(Locus_Benoit = Contig_ID, OG_Benoit = Orthogroup_ID) %>%
        dplyr::mutate(Locus_Benoit = stringr::str_remove(Locus_Benoit, "\\.[0-9]+$")) %>%
        dplyr::distinct()

      attr(dict_benoit, "genome_scale") <- "chromosome"
      attr(dict_benoit, "db_sheets")    <- c("CNV_Benoit", "Contigs_probe_design", "Sequences_Torva (Assembly: S. torvum Benoit et al)")
      return(dict_benoit)
    }

    if (all(c("CNV_Benoit", "Sequences_Torva") %in% sheets)) {
      cnv_b <- readxl::read_excel(dict_path, sheet = "CNV_Benoit") %>%
        dplyr::select(OG_ID, Probe_ID, dplyr::any_of(c("S._torvum", "S_torvum")))
      seq_t <- readxl::read_excel(dict_path, sheet = "Sequences_Torva")
      dict_ref <- cnv_b %>%
        dplyr::left_join(seq_t, by = "Probe_ID", relationship = "many-to-many") %>%
        dplyr::filter(!is.na(Contig_ID)) %>%
        dplyr::select(Locus_Benoit = Contig_ID, OG_Benoit = Orthogroup_ID) %>%
        dplyr::mutate(Locus_Benoit = stringr::str_remove(Locus_Benoit, "\\.[0-9]+$")) %>%
        dplyr::distinct()
      return(dict_ref)
    }

    return(as.data.frame(readxl::read_excel(dict_path)))
  }

  sep_char <- if (grepl("\\.csv$", dict_path, ignore.case = TRUE)) "," else "\t"
  utils::read.delim(dict_path, sep = sep_char, stringsAsFactors = FALSE)
}

# Contrasta hits espaciales contra el diccionario de homología y asigna etiquetas
# biológicas ('Homologo_Valido' vs. 'Hit_Espurio'). En escala de contigs evalúa
# pertenencia 1:N (OG_ID, HOG_ID) con soporte de sondas n_probes sin empates arbitrarios.
classify_spatial_hits <- function(df_cruces,
                                  dict_ref,
                                  locus_col = "Locus_Ref_Limpio",
                                  dict_locus_col = "Locus_Benoit",
                                  dict_og_col = "OG_Benoit") {
  stopifnot(is.data.frame(df_cruces))
  stopifnot(is.data.frame(dict_ref))

  if (nrow(df_cruces) == 0) {
    return(data.frame(
      ID_Captus = character(0),
      Validacion_Espacial = character(0),
      Doble_Control_Biologico = character(0),
      Locus_Ref_Limpio = character(0),
      stringsAsFactors = FALSE
    ))
  }

  puente_og_hog <- attr(dict_ref, "puente_og_hog")

  if (!is.null(puente_og_hog)) {
    puente_norm <- puente_og_hog %>%
      dplyr::mutate(
        OG_ID  = trimws(as.character(OG_ID)),
        HOG_ID = trimws(as.character(HOG_ID))
      )
    if (!"n_probes" %in% colnames(puente_norm)) {
      puente_norm <- puente_norm %>% dplyr::count(OG_ID, HOG_ID, name = "n_probes")
    } else {
      puente_norm <- puente_norm %>%
        dplyr::group_by(OG_ID, HOG_ID) %>%
        dplyr::summarise(n_probes = sum(as.integer(n_probes), na.rm = TRUE), .groups = "drop")
    }
    puente_norm <- puente_norm %>%
      dplyr::mutate(match_puente = TRUE)

    by_pair <- stats::setNames(c("OG_ID", "HOG_ID"), c("OG_Captus", dict_og_col))

    df_clasificacion <- df_cruces %>%
      dplyr::left_join(dict_ref, by = stats::setNames(dict_locus_col, locus_col), relationship = "many-to-many") %>%
      dplyr::left_join(puente_norm, by = by_pair, relationship = "many-to-many") %>%
      dplyr::mutate(
        ID_Captus = dplyr::if_else(
          stringr::str_detect(ID_Captus, "__[0-9]+$"),
          ID_Captus,
          paste0(ID_Captus, "__00")
        ),
        n_probes = tidyr::replace_na(as.integer(n_probes), 0L),
        es_valido = !is.na(.data[[dict_og_col]]) & !is.na(match_puente) & as.logical(match_puente),
        Validacion_Espacial = dplyr::if_else(es_valido, "Homologo_Valido", "Hit_Espurio"),
        Doble_Control_Biologico = dplyr::case_when(
          es_valido ~ "1_Validado_Exacto",
          !is.na(.data[[dict_og_col]]) & !es_valido ~ "3_Hit_Cruzado_OG_Vecino",
          TRUE ~ "4_Expansion_No_Anotada_o_Ruido"
        ),
        prioridad = dplyr::if_else(es_valido, 0L, 1L),
        hog_ord   = tidyr::replace_na(as.character(.data[[dict_og_col]]), "~")
      ) %>%
      dplyr::arrange(prioridad, dplyr::desc(n_probes), hog_ord) %>%
      dplyr::distinct(ID_Captus, .keep_all = TRUE) %>%
      dplyr::select(
        ID_Captus,
        Validacion_Espacial,
        Doble_Control_Biologico,
        dplyr::all_of(locus_col)
      )
    return(df_clasificacion)
  }

  # Correspondencia directa OG_ID == OG_ID para ensamblajes a escala cromosómica
  df_cruces %>%
    dplyr::mutate(
      ID_Captus = dplyr::if_else(
        stringr::str_detect(ID_Captus, "__[0-9]+$"),
        ID_Captus,
        paste0(ID_Captus, "__00")
      )
    ) %>%
    dplyr::left_join(dict_ref, by = stats::setNames(dict_locus_col, locus_col), relationship = "many-to-many") %>%
    dplyr::mutate(
      Validacion_Espacial = dplyr::case_when(
        !is.na(.data[[dict_og_col]]) & OG_Captus == .data[[dict_og_col]] ~ "Homologo_Valido",
        TRUE ~ "Hit_Espurio"
      ),
      Doble_Control_Biologico = dplyr::case_when(
        Validacion_Espacial == "Homologo_Valido" ~ "1_Validado_Benoit_Exacto",
        !is.na(.data[[dict_og_col]]) & OG_Captus != .data[[dict_og_col]] ~ "2_Hit_Cruzado_OG_Vecino",
        is.na(.data[[dict_og_col]]) ~ "3_Expansion_Nueva_Genoma"
      ),
      prioridad = dplyr::if_else(Validacion_Espacial == "Homologo_Valido", 0L, 1L)
    ) %>%
    dplyr::arrange(prioridad) %>%
    dplyr::distinct(ID_Captus, .keep_all = TRUE) %>%
    dplyr::select(
      ID_Captus,
      Validacion_Espacial,
      Doble_Control_Biologico,
      dplyr::all_of(locus_col)
    )
}

# Deduplicación intra-locus: conserva como Homologo_Valido solo el contig de mayor
# longitud alineada (ref_len_matched) y cobertura (pct_recovered) por gen de referencia.
resolve_redundancies <- function(df,
                                 locus_col = "Locus_Ref_Limpio",
                                 class_col = "Validacion_Espacial",
                                 sample_col = if ("sample_name" %in% colnames(df)) "sample_name" else NULL) {
  stopifnot(is.data.frame(df))

  group_vars <- c(sample_col, locus_col, class_col)

  out <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::arrange(
      dplyr::desc(as.numeric(ref_len_matched)),
      dplyr::desc(as.numeric(pct_recovered)),
      .by_group = TRUE
    ) %>%
    dplyr::mutate(
      Es_Redundante = dplyr::if_else(
        .data[[class_col]] %in% c("Homologo_Valido", "TRUE_POSITIVE") &
          !is.na(.data[[locus_col]]) &
          dplyr::row_number() > 1,
        TRUE,
        FALSE
      ),
      Validacion_Espacial = dplyr::case_when(
        Es_Redundante ~ "Hit_Espurio",
        .data[[class_col]] %in% c("Homologo_Valido", "TRUE_POSITIVE") ~ "Homologo_Valido",
        TRUE ~ "Hit_Espurio"
      ),
      Doble_Control_Biologico = dplyr::if_else(
        Es_Redundante,
        "5_Homologo_Redundante_Degradado",
        dplyr::coalesce(.data[["Doble_Control_Biologico"]], "4_Ruido_Intergenico_o_Intron")
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(-dplyr::any_of("Es_Redundante"))

  if (all(c("locus", "score") %in% colnames(out))) {
    order_groups <- intersect(c(sample_col, "locus"), colnames(out))
    out <- out %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(order_groups))) %>%
      dplyr::arrange(dplyr::desc(as.numeric(.data[["score"]])), .by_group = TRUE) %>%
      dplyr::ungroup()
  }

  out
}

prepare_transfer_species_data <- function(sample_name,
                                          genome_scale = c("chromosome", "contig"),
                                          captus_gff,
                                          captus_stats,
                                          dict_ref,
                                          gff_ref = NULL,
                                          save_rds = NULL) {
  genome_scale <- match.arg(genome_scale)
  stopifnot(file.exists(captus_gff), file.exists(captus_stats), file.exists(dict_ref))
  if (genome_scale == "chromosome" && (is.null(gff_ref) || !file.exists(gff_ref))) {
    stop(sprintf("Para escala cromos\u00f3mica (%s) hace falta un archivo gff_ref v\u00e1lido.", sample_name), call. = FALSE)
  }

  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    stop("Se requiere el paquete 'rtracklayer' para importar archivos GFF/GFF3.", call. = FALSE)
  }
  gff_captus_raw <- rtracklayer::import(captus_gff)
  gff_captus <- filter_gff_features(gff_captus_raw, feature_type = "protein_match:NUC")

  n_genes_ref <- NA_integer_
  if (genome_scale == "chromosome") {
    gff_ref_raw <- rtracklayer::import(gff_ref)
    genes_ref <- filter_gff_features(gff_ref_raw, feature_type = "gene")
    n_genes_ref <- length(genes_ref)
    df_cruces <- find_spatial_overlaps(query_gff = gff_captus, subject_gff = genes_ref, ignore_strand = FALSE)
  } else {
    df_cruces <- extract_target_loci_from_gff(gff_captus)
  }

  dict_df <- load_reference_dictionary(dict_ref, species = sample_name)
  puente_og_hog <- attr(dict_df, "puente_og_hog")
  db_sheets     <- attr(dict_df, "db_sheets")

  n_ogs_captus <- length(unique(df_cruces$OG_Captus))
  n_ogs_bridge <- if (!is.null(puente_og_hog)) sum(unique(df_cruces$OG_Captus) %in% puente_og_hog$OG_ID) else n_ogs_captus

  col_locus <- intersect(c("Locus_Benoit", "Locus_Ref_Limpio", "Locus", "gene_id"), colnames(dict_df))[1]
  col_og    <- intersect(c("OG_Benoit", "OG_ID", "Orthogroup_ID", "OG"), colnames(dict_df))[1]

  df_clasificacion <- classify_spatial_hits(
    df_cruces = df_cruces,
    dict_ref = dict_df,
    locus_col = "Locus_Ref_Limpio",
    dict_locus_col = col_locus,
    dict_og_col = col_og
  )

  stats_crudo <- utils::read.delim(captus_stats, header = TRUE, stringsAsFactors = FALSE) %>%
    dplyr::filter(sample_name == !!sample_name)
  stats_limpio <- clean_captus_ids(stats_crudo, ref_col = "ref_name", hit_col = "hit")

  stats_integrado <- stats_limpio %>%
    dplyr::left_join(df_clasificacion, by = c("ID_GFF_Compatible" = "ID_Captus")) %>%
    dplyr::filter(marker_type == "NUC") %>%
    dplyr::mutate(
      Validacion_Espacial = tidyr::replace_na(Validacion_Espacial, "Hit_Espurio"),
      Doble_Control_Biologico = tidyr::replace_na(Doble_Control_Biologico, "4_Ruido_Intergenico_o_Intron"),
      ref_len_matched = as.numeric(ref_len_matched),
      pct_recovered = as.numeric(pct_recovered),
      pct_identity = as.numeric(pct_identity),
      score = as.numeric(score),
      wscore = as.numeric(wscore)
    )

  stats_preparado <- resolve_redundancies(
    df = stats_integrado,
    locus_col = "Locus_Ref_Limpio",
    class_col = "Validacion_Espacial"
  )

  attr(stats_preparado, "genome_scale") <- genome_scale
  attr(stats_preparado, "target_mode")  <- if (genome_scale == "chromosome") "overlap" else "target_attr"
  attr(stats_preparado, "db_sheets")    <- db_sheets
  attr(stats_preparado, "n_ogs_captus") <- n_ogs_captus
  attr(stats_preparado, "n_ogs_bridge") <- n_ogs_bridge
  attr(stats_preparado, "n_genes_ref")  <- n_genes_ref
  attr(stats_preparado, "n_hits_gff")   <- nrow(df_cruces)

  if (!is.null(save_rds)) {
    dir.create(dirname(save_rds), recursive = TRUE, showWarnings = FALSE)
    saveRDS(stats_preparado, file = save_rds)
    tsv_out <- sub("\\.rds$", ".tsv", save_rds)
    if (tsv_out != save_rds) {
      utils::write.table(stats_preparado, file = tsv_out, sep = "\t", row.names = FALSE, quote = FALSE)
    }
  }

  stats_preparado
}

extract_cnv_matrix <- function(df,
                               sample_col = "Sample",
                               locus_col = "Locus_Ortogrupo",
                               cov_threshold = 50.0,
                               verdict_col = "Veredicto_Consenso",
                               ...) {
  stopifnot(is.data.frame(df))
  stopifnot(sample_col %in% colnames(df))
  stopifnot(locus_col %in% colnames(df))
  stopifnot("pct_recovered" %in% colnames(df))

  df_filtrado <- df
  if (!is.null(verdict_col) && nzchar(verdict_col) && verdict_col %in% colnames(df)) {
    df_filtrado <- df_filtrado %>%
      dplyr::filter(.data[[verdict_col]] %in% c("Homologo_Valido", "Ortologo_Valido"))
  }

  df_cnv_bruto <- df_filtrado %>%
    dplyr::group_by(.data[[sample_col]], .data[[locus_col]]) %>%
    dplyr::arrange(dplyr::desc(as.numeric(pct_recovered)), .by_group = TRUE) %>%
    dplyr::mutate(
      Clasificacion_Copia = dplyr::case_when(
        dplyr::row_number() == 1 ~ "Copia_Principal",
        dplyr::row_number() > 1 & as.numeric(pct_recovered) >= cov_threshold ~ "Homologo_Confirmado",
        TRUE ~ "No_Contado"
      )
    ) %>%
    dplyr::ungroup()

  df_funcionales <- df_cnv_bruto %>%
    dplyr::filter(Clasificacion_Copia %in% c("Copia_Principal", "Homologo_Confirmado")) %>%
    dplyr::arrange(.data[[locus_col]])

  if (nrow(df_funcionales) == 0) {
    df_matriz_cnv <- data.frame(Locus_Ortogrupo = character(0), stringsAsFactors = FALSE)
    colnames(df_matriz_cnv)[1] <- locus_col
  } else {
    df_matriz_cnv <- df_funcionales %>%
      dplyr::group_by(.data[[sample_col]], .data[[locus_col]]) %>%
      dplyr::summarise(CNV_Detectado = dplyr::n(), .groups = "drop") %>%
      tidyr::pivot_wider(
        names_from = dplyr::all_of(sample_col),
        values_from = CNV_Detectado,
        values_fill = 0
      )
  }

  list(
    cnv_matrix = df_matriz_cnv,
    cnv_annotated = df_cnv_bruto,
    functional_genes = df_funcionales
  )
}
