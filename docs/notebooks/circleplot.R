#!/usr/bin/env Rscript

#.libPaths("/home/xiem6/0Virtual_Environment/R4.3_lib") 
conda_lib <- "/home/huy21/anaconda3/envs/cellchat/lib/R/library"
.libPaths(c(conda_lib, .libPaths()))
.libPaths()

suppressPackageStartupMessages({
  library(CellChat)
  library(dplyr)
  library(stringr)
  library(data.table)
  library(tidyr)
})

# # =========================
# # CONFIG
# # =========================
# dataname <- "BRCA_5"
# dataname <- "painControl75"
# # dataname <- "DLPFC"
# # dataname <- "GC"
# # dataname <- "GC_CNV"
# # # dataname <- "lymph"
# # dataname <- "BRCA_5_3D"
# # dataname <- "BRCA_5_3D_GT"
# # dataname <- "DLPFC_3D"
dataname <- "FEAST"
inp <- "/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/raw_output/"
outp <- "/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/output/cellchat_circle_plots/"

# dataname <- "Kidney"
# inp <- "/maiziezhou_lab3/manfeifei/0Projects/st_kidney/CCC_output/raw_output/"
# outp <- "/maiziezhou_lab3/manfeifei/0Projects/st_kidney/CCC_output/output/cellchat_circle_plots/"

scaleFont <- 2
# Label sizes
# VERTEX_LABEL_CEX <- 0.9 * scaleFont
# VERTEX_LABEL_CEX <- 0.6 * scaleFont  # for lymph node
VERTEX_LABEL_CEX <- 0.5 * scaleFont  # for Kidney 

BENCH_ROOT <- paste0(
  inp,
  dataname
)
BENCH_ROOT2 <- paste0(inp,dataname,"_score") # save circle plot score results

OUT_DIR <- paste0(
  outp,
  dataname
)

OUT_DIR2 <- paste0(
  outp,
  dataname,
  "_png"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR2, recursive = TRUE, showWarnings = FALSE)
dir.create(BENCH_ROOT2, recursive = TRUE, showWarnings = FALSE)

MAX_TOOLS <- 12

alpha <- 0.05
TOP_SCORE_FRAC <- 0.25

PVAL_USABLE_MIN_NONNA_FRAC <- 0.05
PVAL_USABLE_MIN_N <- 10

if (dataname == "painControl75") {
  # for mouse spinal cord
  LR_WHITELIST_CSV <- "/maiziezhou_lab2/yunfei/Projects/st_ccc_benchmarking/benchmarking_results/CSV_files_for_CCC/20250910_Validated_Interactions_Meltzer.csv"

} else if (dataname %in% c("V1_Mouse_Brain_Sagittal_Posterior", "FEAST")) {

  LR_WHITELIST_CSV <- "/maiziezhou_lab/manfeifei/0Softwares/ComFlow/comflow/preprocessing/_data/LRdatabase/merged/CellChat_DeepTalk_SpaTalk_lr_mouse.csv"

} else {

  LR_WHITELIST_CSV <- "/maiziezhou_lab/manfeifei/0Softwares/ComFlow/comflow/preprocessing/_data/LRdatabase/merged/merged_lrpairs_human.csv"

}

if (dataname == "painControl75") {
  # for mouse spinal cord
  USE_WHITELIST <- TRUE
} else {
  USE_WHITELIST <- FALSE
}

PDF_WIDTH_IN <- 12
PDF_HEIGHT_IN <- 8

# Node alignment options:
# "alpha" = alphabetical fixed order
# "total_weight" = order by total (in+out) weight aggregated across tools
ALIGN_ORDER_MODE <- "total_weight"

TITLE_CEX <- 1.4 * scaleFont

# =========================
# HELPERS
# =========================

norm_dash <- function(x) {
  gsub("[–—−-]", "—", x)
}

norm_mouse_gene <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x)] <- NA_character_
  x[x == ""] <- ""

  out <- x

  is_all_upper <- !is.na(x) & str_detect(x, "^[A-Z0-9\\-]+$")
  is_all_lower <- !is.na(x) & str_detect(x, "^[a-z0-9\\-]+$")

  idx <- which(is_all_upper | is_all_lower)

  if (length(idx) > 0) {
    tmp <- tolower(x[idx])
    out[idx] <- paste0(
      toupper(substr(tmp, 1, 1)),
      substr(tmp, 2, nchar(tmp))
    )
  }

  out
}

make_lr_key <- function(ligand, receptor) {
  lig <- norm_mouse_gene(ligand)
  rec <- norm_mouse_gene(receptor)

  tolower(
    paste0(
      norm_dash(lig),
      "—",
      norm_dash(rec)
    )
  )
}

sanitize_label <- function(x) {
  x <- as.character(x)
  x <- enc2utf8(x)
  x <- iconv(x, from = "UTF-8", to = "UTF-8", sub = "")
  x <- gsub("[[:cntrl:]]", "", x)
  trimws(x)
}

norm_lr_show <- function(interaction) {
  s <- norm_dash(as.character(interaction))
  parts <- str_split_fixed(s, "—", 2)

  if (ncol(parts) < 2) {
    return(s)
  }

  paste0(
    norm_mouse_gene(parts[, 1]),
    "—",
    norm_mouse_gene(parts[, 2])
  )
}

# =========================
# READ LR WHITELIST
# =========================

if (dataname == "painControl75") {

  # for mouse spinal cord
  read_lr_whitelist_csv <- function(csv_path) {
    lr <- read.csv(csv_path, stringsAsFactors = FALSE)
    names(lr) <- tolower(trimws(names(lr)))

    if ("interaction" %in% names(lr)) {

      out <- lr %>%
        transmute(
          LR_show = norm_lr_show(interaction),
          LR_key = tolower(LR_show)
        )

    } else if (all(c("source_genesymbol", "target_genesymbol") %in% names(lr))) {

      out <- lr %>%
        transmute(
          LR_show = paste0(
            norm_mouse_gene(source_genesymbol),
            "—",
            norm_mouse_gene(target_genesymbol)
          ),
          LR_key = tolower(LR_show)
        )

    } else {

      stop(
        "Whitelist CSV must contain 'interaction' OR 'source_genesymbol' + 'target_genesymbol'."
      )
    }

    distinct(out, LR_key, .keep_all = TRUE)
  }

} else {

  # for other data
  read_lr_whitelist_csv <- function(csv_path) {
    df <- read.csv(
      csv_path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    names(df) <- tolower(trimws(names(df)))

    if (!all(c("ligand", "receptor") %in% names(df))) {
      stop("CSV must contain columns named 'ligand' and 'receptor'.")
    }

    out <- data.frame(
      LR_show = paste0(
        norm_mouse_gene(df$ligand),
        "—",
        norm_mouse_gene(df$receptor)
      ),
      stringsAsFactors = FALSE
    )

    out$LR_key <- tolower(out$LR_show)

    out <- out[
      !is.na(out$LR_show) & nzchar(out$LR_show),
      ,
      drop = FALSE
    ]

    out <- out[
      !duplicated(out$LR_key),
      ,
      drop = FALSE
    ]

    rownames(out) <- NULL

    out
  }
}

allow_tbl <- read_lr_whitelist_csv(LR_WHITELIST_CSV)
allow_keys <- allow_tbl$LR_key

is_pval_usable <- function(p_raw) {
  if (length(p_raw) == 0) return(FALSE)
  if (all(is.na(p_raw))) return(FALSE)

  n_non_na <- sum(!is.na(p_raw))
  frac_non_na <- n_non_na / length(p_raw)

  (n_non_na >= PVAL_USABLE_MIN_N) ||
    (frac_non_na >= PVAL_USABLE_MIN_NONNA_FRAC)
}

read_tool_csv <- function(fp) {
  dt <- data.table::fread(fp, showProgress = FALSE)
  df <- as.data.frame(dt)
  names(df) <- tolower(str_trim(names(df)))
  df
}

# =========================
# PREPROCESS TO WEIGHT MATRIX
# =========================

preprocess_for_weight_mat <- function(df0, tool_name) {
  needed <- c(
    "ligand",
    "receptor",
    "sender_celltype",
    "receiver_celltype",
    "score"
  )

  if (!all(needed %in% names(df0))) {
    return(NULL)
  }

  has_p_col <- "pvalue" %in% names(df0)
  tool_lc <- tolower(tool_name)

  df <- df0 %>%
    mutate(
      ligand = norm_mouse_gene(ligand),
      receptor = norm_mouse_gene(receptor),
      sender = sanitize_label(sender_celltype),
      receiver = sanitize_label(receiver_celltype),
      score = suppressWarnings(as.numeric(score)),
      p_raw = if (has_p_col) {
        suppressWarnings(as.numeric(pvalue))
      } else {
        NA_real_
      },
      LR_key = make_lr_key(ligand, receptor)
    ) %>%
    filter(
      !is.na(sender),
      !is.na(receiver),
      sender != "",
      receiver != "",
      !is.na(score)
    )

  if (nrow(df) == 0) {
    return(NULL)
  }

  p_usable <- has_p_col && is_pval_usable(df$p_raw)

  if (p_usable) {

    if (str_detect(tool_lc, "deeptalk")) {

      df <- df %>%
        filter(
          !is.na(p_raw) &
            (p_raw == 0 | p_raw < alpha)
        )

    } else {

      df <- df %>%
        filter(
          !is.na(p_raw) &
            p_raw < alpha
        )
    }

  } else {

    df <- df %>%
      mutate(SR = paste0(sender, "→", receiver)) %>%
      group_by(SR) %>%
      mutate(
        q = quantile(
          score,
          probs = 1 - TOP_SCORE_FRAC,
          na.rm = TRUE,
          names = FALSE
        )
      ) %>%
      ungroup() %>%
      filter(score >= q) %>%
      select(-q, -SR)
  }

  if (nrow(df) == 0) {
    return(NULL)
  }

  if (USE_WHITELIST) {
    df <- df %>%
      filter(LR_key %in% allow_keys)

    if (nrow(df) == 0) {
      return(NULL)
    }
  }

  ag <- df %>%
    group_by(sender, receiver) %>%
    summarise(
      strength = sum(score, na.rm = TRUE),
      .groups = "drop"
    )

  cells <- sort(unique(c(ag$sender, ag$receiver)))
  cells <- sanitize_label(cells)

  mat_weight <- matrix(
    0,
    nrow = length(cells),
    ncol = length(cells),
    dimnames = list(cells, cells)
  )

  i <- match(ag$sender, cells)
  j <- match(ag$receiver, cells)

  ok <- !is.na(i) & !is.na(j)

  mat_weight[cbind(i[ok], j[ok])] <- ag$strength[ok]

  mat_weight
}

# =========================
# PLOT FUNCTION
# =========================

plot_one_score_circle <- function(mat_weight, title_text) {
  vw_weight <- rowSums(mat_weight) * 3

  CellChat::netVisual_circle(
    mat_weight,
    vertex.weight = vw_weight,
    weight.scale = TRUE,
    edge.width.max = 20, ## control the thickness of the edges for FEAST
    label.edge = FALSE,
    vertex.label.cex = VERTEX_LABEL_CEX,
    margin = 0.12,
    title.name = NULL
  )

  mtext(
    title_text,
    side = 3,
    line = 1,
    cex = TITLE_CEX
  )
}

# Expand/reorder a tool matrix into a global fixed order
expand_to_order <- function(mat, order_vec) {
  out <- matrix(
    0,
    nrow = length(order_vec),
    ncol = length(order_vec),
    dimnames = list(order_vec, order_vec)
  )

  common <- intersect(rownames(mat), order_vec)

  if (length(common) > 0) {
    out[common, common] <- mat[common, common, drop = FALSE]
  }

  out
}

# Compute a stable global node order across tools
compute_global_order <- function(mats, mode = c("total_weight", "alpha")) {
  mode <- match.arg(mode)

  all_cells <- unique(unlist(lapply(mats, rownames)))
  all_cells <- sanitize_label(all_cells)

  if (mode == "alpha") {
    return(sort(all_cells))
  }

  totals <- setNames(rep(0, length(all_cells)), all_cells)

  for (nm in names(mats)) {
    m <- mats[[nm]]

    rn <- rownames(m)
    cn <- colnames(m)

    if (is.null(rn) || is.null(cn)) {
      next
    }

    out_sum <- rowSums(m, na.rm = TRUE)
    in_sum <- colSums(m, na.rm = TRUE)

    w <- out_sum + in_sum

    totals[names(w)] <- totals[names(w)] + w
  }

  names(sort(totals, decreasing = TRUE))
}

# =========================
# SAVE ONE CSV PER METHOD
# =========================

save_method_strength_csv <- function(
    mat_weight,
    section_id,
    tool_name,
    p_usable,
    safe_tool,
    bench_root
) {
  result_df <- as.data.frame(
    as.table(mat_weight),
    stringsAsFactors = FALSE
  )

  colnames(result_df) <- c(
    "sender_celltype",
    "receiver_celltype",
    "strength"
  )

  result_df <- result_df %>%
    mutate(
      section = section_id,
      tool = tool_name,
      p_usable = p_usable
    ) %>%
    filter(strength > 0) %>%
    select(
      section,
      tool,
      sender_celltype,
      receiver_celltype,
      strength,
      p_usable
    ) %>%
    arrange(desc(strength))

  out_csv <- file.path(
    bench_root,
    paste0(safe_tool,
      "_",
      section_id,
      "_",
      "score_strength_descending.csv"
    )
  )

  data.table::fwrite(result_df, out_csv)

  message("Saved CSV: ", out_csv)
}

# =========================
# MAIN
# =========================

section_dirs <- list.dirs(
  BENCH_ROOT,
  recursive = FALSE,
  full.names = TRUE
)

if (length(section_dirs) == 0) {
  stop(paste("No section folders under:", BENCH_ROOT))
}

for (sec_dir in section_dirs) {
  section_id <- basename(sec_dir)

  message("\n=== ", section_id, " ===")

  csvs <- list.files(
    sec_dir,
    pattern = "\\.csv$",
    full.names = TRUE
  )

  if (length(csvs) == 0) {
    next
  }

  csvs <- csvs[1:min(MAX_TOOLS, length(csvs))]

  # Preprocess all tools first
  mats <- list()

  pinfo <- data.frame(
    tool = character(),
    p_usable = logical(),
    stringsAsFactors = FALSE
  )

  for (fp in csvs) {
    tool_name <- basename(fp) |>
      str_remove(paste0("^", section_id, "__")) |>
      str_remove("\\.csv$")

    df0 <- read_tool_csv(fp)

    pu <- ("pvalue" %in% names(df0)) &&
      is_pval_usable(
        suppressWarnings(as.numeric(df0$pvalue))
      )

    matw <- preprocess_for_weight_mat(df0, tool_name)

    if (is.null(matw) || length(matw) == 0) {
      message("[", tool_name, "] empty after filtering -> skip")
      next
    }

    mats[[tool_name]] <- matw

    pinfo <- rbind(
      pinfo,
      data.frame(
        tool = tool_name,
        p_usable = pu,
        stringsAsFactors = FALSE
      )
    )
  }

  if (length(mats) == 0) {
    next
  }

  # Compute global order and align all matrices
  tool_names <- names(mats)

  global_order <- compute_global_order(
    mats,
    mode = ALIGN_ORDER_MODE
  )

  mats_aligned <- lapply(
    mats,
    expand_to_order,
    order_vec = global_order
  )

  BASE_CEX <- 0.6 * scaleFont

  # =========================
  # ONE PDF, PNG, AND CSV PER METHOD
  # =========================

  for (tool_name in tool_names) {
    matw <- mats_aligned[[tool_name]]

    pu <- pinfo$p_usable[
      match(tool_name, pinfo$tool)
    ]

    ttl <- sprintf(
      "%s | %s\nsum(score) | p-usable=%s%s",
      section_id,
      tool_name,
      pu,
      if (USE_WHITELIST) " | whitelist" else ""
    )

    # Sanitize tool name for filenames
    safe_tool <- gsub(
      "[^A-Za-z0-9._-]+",
      "_",
      tool_name
    )

    # -------------------------
    # Save CSV for this method
    # -------------------------
    save_method_strength_csv(
      mat_weight = matw,
      section_id = section_id,
      tool_name = tool_name,
      p_usable = pu,
      safe_tool = safe_tool,
      bench_root = BENCH_ROOT2
    )

    # -------------------------
    # Output paths for plots
    # -------------------------
    out_pdf <- file.path(
      OUT_DIR,
      paste0(
        section_id,
        "__",
        safe_tool,
        "__score_only_aligned.pdf"
      )
    )

    out_png <- file.path(
      OUT_DIR2,
      paste0(
        section_id,
        "__",
        safe_tool,
        "__score_only_aligned.png"
      )
    )

    # -------------------------
    # Save PDF
    # -------------------------
    pdf(
      out_pdf,
      width = PDF_WIDTH_IN,
      height = PDF_HEIGHT_IN,
      useDingbats = FALSE
    )

    par(
      mfrow = c(1, 1),
      mar = c(1, 1, 7, 1),
      xpd = TRUE,
      cex = BASE_CEX,
      cex.main = BASE_CEX,
      cex.lab = BASE_CEX,
      cex.axis = BASE_CEX
    )

    plot_one_score_circle(matw, ttl)

    dev.off()

    message("Saved PDF: ", out_pdf)

    # -------------------------
    # Convert PDF to PNG
    # -------------------------
    cmd <- sprintf(
      "pdftoppm -png -r 300 -singlefile %s %s",
      shQuote(out_pdf),
      shQuote(sub("\\.png$", "", out_png))
    )

    status <- system(cmd)

    if (status == 0) {
      message("Saved PNG: ", out_png)
    } else {
      warning(
        "PDF saved, but PNG conversion failed. Try checking whether pdftoppm is installed."
      )
    }
  }
}