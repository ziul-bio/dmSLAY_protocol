args <- commandArgs(trailingOnly = TRUE)

if (any(args %in% c("--help", "-h"))) {
  cat(
    "Usage: pixi run deseq2 --count-file FILE [options]\n\n",
    "Required inputs:\n",
    "  --count-file, --counts, --count FILE\n",
    "      Peptide count table. Must contain ID and peptide columns, plus sample counts.\n",
    "  --coldata-file, --coldata, --samples FILE\n",
    "      Metadata file with a sample column and a group/condition column.\n",
    "      Required.\n\n",
    "Analysis options:\n",
    "  --reference, --ref GROUP\n",
    "      Reference group. Defaults to the first group in the sample metadata.\n",
    "  --treatment, --contrast GROUP[,GROUP...]\n",
    "      Treatment group(s) to compare against the reference. Defaults to all\n",
    "      non-reference groups; entries may be comma- or semicolon-separated.\n",
    "  --output-dir, --output DIR\n",
    "      Output directory for per-comparison results, plots, and (when a wild-type\n",
    "      peptide is provided) the combined deseq2_res_full.csv file.\n",
    "      Defaults to dirname(dirname(FILE))/deseq2.\n",
    "  --alpha NUMBER\n",
    "      Adjusted p-value significance threshold, between 0 and 1 (default: 0.05).\n",
    "  --lfc-threshold NUMBER\n",
    "      Minimum absolute log2 fold-change for calling differential expression\n",
    "      (default: 0.5).\n",
    "  --wild-type-peptide, --wt SEQUENCE\n",
    "      Include comparison columns in the combined results only when this peptide's\n",
    "      log2 fold-change is at most the negative of --lfc-threshold; the combined\n",
    "      results also include diff_seq and changes for equal-length peptides.\n",
    "      Merged comparisons get Active/Inactive status and scores (-1 active,\n",
    "      1 inactive), plus Final_Score, using --alpha and --lfc-threshold.\n",
    "      Without it, no comparisons are merged and no combined results file is written.\n",
    "  --minimum-count INTEGER\n",
    "      Minimum count in the reference group required to retain a peptide (default: 30).\n",
    "  -h, --help\n",
    "      Show this help and exit.\n\n",
    "Options may be written as --option VALUE or --option=VALUE.\n",
    "Metadata files may be TSV or CSV and must contain sample and group columns.\n",
    sep = ""
  )
  quit(save = "no", status = 0, runLast = FALSE)
}

cat(
  "\n************************************************\n",
  "             Starting DESeq2 analysis...          \n",
  "************************************************\n",
  sep = ""
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

get_arg <- function(name, aliases = character(), default = NULL) {
  names <- c(name, aliases)
  for (argument in names) {
    prefix <- paste0("--", argument, "=")
    match <- grepl(paste0("^", prefix), args)
    if (any(match)) {
      return(sub(prefix, "", args[which(match)[1]], fixed = TRUE))
    }
    index <- which(args == paste0("--", argument))
    if (length(index) == 1 && index < length(args)) {
      return(args[index + 1])
    }
  }
  default
}

count_file <- get_arg("count-file", c("counts", "count"))
coldata_file <- get_arg("coldata-file", c("coldata", "samples"))
reference <- get_arg("reference", c("ref"))
treatment <- get_arg("treatment", c("contrast"))
output_dir <- get_arg("output-dir", c("output"))
alpha <- as.numeric(get_arg("alpha", default = "0.05"))
lfc_threshold <- as.numeric(get_arg("lfc-threshold", default = "0.5"))
wild_type_peptide <- get_arg("wild-type-peptide", c("wild-type", "wt"))
minimum_count <- as.integer(get_arg("minimum-count", default = "30"))

if ("--groups" %in% args || any(startsWith(args, "--groups="))) {
  stop("--groups is no longer supported; provide sample groups in --coldata-file")
}
if (is.null(count_file) || !nzchar(count_file)) {
  stop("Missing required --count-file")
}
if (is.null(coldata_file) || !nzchar(coldata_file)) {
  stop("Missing required --coldata-file")
}
if (is.null(output_dir)) {
  output_dir <- file.path(dirname(dirname(count_file)), "deseq2")
}
if (is.na(alpha) || alpha <= 0 || alpha >= 1) {
  stop("--alpha must be a number greater than 0 and less than 1")
}
if (is.na(lfc_threshold) || lfc_threshold < 0) {
  stop("--lfc-threshold must be zero or greater")
}
if (!is.null(wild_type_peptide) && !nzchar(wild_type_peptide)) {
  stop("--wild-type-peptide must not be empty")
}
if (is.na(minimum_count) || minimum_count <= 0) {
  stop("--minimum-count must be greater than 0")
}
if (!file.exists(count_file)) {
  stop("Count table not found: ", count_file)
}

count_matrix <- readr::read_tsv(
  count_file,
  col_types = cols(ID = col_character(), .default = col_guess()),
  name_repair = "minimal",
  trim_ws = FALSE,
  show_col_types = FALSE
)
metadata_columns <- intersect(
  c("ID", "peptide", "row_sum", "peptide_length"),
  names(count_matrix)
)
if (!"ID" %in% names(count_matrix) || !"peptide" %in% names(count_matrix)) {
  stop("Count table must contain ID and peptide columns")
}
wild_type_id <- NULL
if (!is.null(wild_type_peptide)) {
  wild_type_ids <- count_matrix %>%
    filter(peptide == .env$wild_type_peptide) %>%
    pull(ID)
  if (length(wild_type_ids) == 0) {
    stop("Wild-type peptide not found in count table: ", wild_type_peptide)
  }
  if (length(wild_type_ids) > 1) {
    stop("Wild-type peptide matches multiple count-table rows: ", wild_type_peptide)
  }
  wild_type_id <- first(wild_type_ids)
}

sample_columns <- count_matrix %>%
  select(-any_of(metadata_columns)) %>%
  names()
if (length(sample_columns) == 0) {
  stop("Count table contains no sample columns")
}

counts <- count_matrix %>%
  select(all_of(sample_columns)) %>%
  as.matrix()
storage.mode(counts) <- "integer"
if (any(is.na(counts)) || any(counts < 0)) {
  stop("Sample count columns must contain non-negative integers")
}
rownames(counts) <- count_matrix$ID


if (!file.exists(coldata_file)) {
  stop("Coldata file not found: ", coldata_file)
}
separator <- if (str_detect(str_to_lower(coldata_file), "\\.csv$")) "," else "\t"

# Building the coldate data frame from the supplied file. We try to guess which columns are the sample and group columns.
supplied_coldata <- readr::read_delim(
  coldata_file,
  delim = separator,
  name_repair = "minimal",
  trim_ws = FALSE,
  show_col_types = FALSE
)

sample_column <- intersect(
  c("sample", "sample_id", "sample_name", "Sample", "SampleID", "name"),
  names(supplied_coldata)
)[1]
group_column <- intersect(
  c("group", "condition", "treatment", "phenotype"),
  names(supplied_coldata)
)[1]
if (is.na(sample_column) || is.na(group_column)) {
  stop("Coldata must contain a sample column and a group/condition column")
}

duplicate_samples <- supplied_coldata %>%
  count(.data[[sample_column]], name = "n") %>%
  filter(n > 1) %>%
  pull(1)
if (length(duplicate_samples) > 0) {
  stop("Duplicate sample in coldata: ", duplicate_samples[1])
}

# Match metadata to the count-table sample order and reject missing or extra samples.
coldata <- supplied_coldata %>%
  transmute(
    sample = as.character(.data[[sample_column]]),
    group = as.character(.data[[group_column]])
  )
sample_names <- tibble(sample = sample_columns)
available_samples <- coldata %>% distinct(sample)
missing_samples <- sample_names %>%
  anti_join(available_samples, by = "sample") %>%
  pull(sample)
extra_samples <- available_samples %>%
  anti_join(sample_names, by = "sample") %>%
  pull(sample)
if (length(missing_samples) > 0) {
  stop("Samples missing from coldata: ", str_c(missing_samples, collapse = ", "))
}
if (length(extra_samples) > 0) {
  stop("Coldata contains samples absent from the count table: ",
       str_c(extra_samples, collapse = ", "))
}
coldata <- coldata %>%
  slice(match(sample_columns, sample)) %>%
  column_to_rownames("sample")

if (anyNA(coldata$group) || any(str_trim(coldata$group) == "")) {
  stop("Every sample must have a group")
}
coldata <- coldata %>% mutate(group = str_trim(group))

groups <- coldata %>% distinct(group) %>% pull(group)
if (length(groups) < 2) {
  stop("At least two groups are required for DESeq2")
}
if (is.null(reference) || !nzchar(reference)) {
  reference <- groups[1]
}
if (!reference %in% groups) {
  stop("Reference group '", reference, "' was not found in the sample groups")
}
coldata <- coldata %>%
  mutate(group = factor(group, levels = c(reference, setdiff(groups, reference))))



######################################################
#      Create DESeq2 dataset and run the analysis
######################################################
counts <- counts[, rownames(coldata), drop = FALSE]
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~group
)
reference_samples <- colData(dds)$group == reference
keep <- rowSums(counts(dds)[, reference_samples, drop = FALSE]) >= minimum_count
dds <- dds[keep, , drop = FALSE]
if (nrow(dds) == 0) {
  stop("No peptides remain after the minimum-count filter")
}
if (!is.null(wild_type_id) && !wild_type_id %in% rownames(counts(dds))) {
  stop("Wild-type peptide was removed by the minimum-count filter: ", wild_type_peptide)
}

# Main DESeq2 analysis: relevel the group factor to set the reference group, then run DESeq.
print(paste("Running DESeq2 with reference group:", reference))
dds$group <- droplevels(relevel(dds$group, ref = reference))
dds <- DESeq(dds)


# By default, analyze every non-reference group; otherwise parse the requested groups.
if (is.null(treatment) || !nzchar(treatment)) {
  treatments <- setdiff(levels(coldata$group), reference)
} else {
  treatments <- str_split(treatment, "[,;]") %>%
    first() %>%
    str_trim() %>%
    discard(~ .x == "")
}

# Create the output directory and choose groups to compare against the reference.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
res_full <- count_matrix %>%
  filter(ID %in% rownames(counts(dds)))


#################################################################################
#                  Deseq2 results extraction and plotting
#################################################################################
# Loop through each treatment group and perform DESeq2 analysis against the reference group.
for (treatment_group in treatments) {
  if (!treatment_group %in% levels(coldata$group)) {
    stop("Treatment group '", treatment_group, "' was not found")
  }
  if (treatment_group == reference) {
    next
  }
  # Perform DESeq2 results extraction for the current treatment group compared to the reference group.
  cat("\nAnalyzing ", treatment_group, " vs ", reference, "\n", sep = "")
  result <- results(dds, alpha = alpha,
                    contrast = c("group", treatment_group, reference))

  comparison <- paste0(treatment_group, "_vs_", reference)
  safe_comparison <- str_replace_all(comparison, "[^A-Za-z0-9._-]", "_")
  result_table <- as_tibble(result, rownames = "ID") %>%
    mutate(
      significant = !is.na(padj) & padj < alpha &
        abs(log2FoldChange) >= lfc_threshold,
      DE = case_when(
        significant & log2FoldChange > 0 ~ "Upregulated",
        significant & log2FoldChange <= 0 ~ "Downregulated",
        TRUE ~ "Not significant"
      ),
      DE = factor(
        DE,
        levels = c("Upregulated", "Downregulated", "Not significant")
      )
    ) %>%
    select(-significant)

  # Selecting which comparisons to include in the combined results based on the wild-type peptide's log2 fold-change.
  include_in_full <- FALSE
  if (is.null(wild_type_id)) {
    cat(
      "Omitting ", safe_comparison,
      " from combined results: no wild-type peptide was supplied\n",
      sep = ""
    )
  } else {
    wild_type_lfc <- result_table %>%
      filter(as.character(ID) == as.character(wild_type_id)) %>%
      pull(log2FoldChange)
    include_in_full <- length(wild_type_lfc) == 1 &&
      !is.na(wild_type_lfc) &&
      wild_type_lfc <= -lfc_threshold
    if (!include_in_full) {
      cat(
        "Omitting ", safe_comparison,
        " from combined results: wild-type log2 fold-change ",
        if (length(wild_type_lfc) == 0 || is.na(wild_type_lfc)) {
          "is unavailable"
        } else {
          paste0(wild_type_lfc, " is greater than ", -lfc_threshold)
        },
        "\n",
        sep = ""
      )
    }
  }
  if (include_in_full) {
    comparison_results <- result_table %>%
      rename_with(~ paste0(.x, "_", safe_comparison), -ID)
    res_full <- left_join(res_full, comparison_results, by = "ID")
  }

  #################### Merge comparison groups and save results as individual tables ####################
  result_table <- inner_join(count_matrix, result_table, by = "ID")
  # Save the result table to a csv file in the output directory, with a filename that includes the treatment and reference group names.
  write_csv(
    result_table,
    file.path(output_dir, paste0("deseq2_", safe_comparison, ".csv")),
    na = "NA"
  )

  #################### Plot Results - Volcano Plot ####################
  expression_counts <- result_table %>%
    summarise(
      up = sum(DE == "Upregulated"),
      down = sum(DE == "Downregulated")
    )
  up <- expression_counts$up
  down <- expression_counts$down

  x_range <- range(result_table$log2FoldChange, finite = TRUE)
  y_range <- range(-log10(result_table$pvalue), finite = TRUE)
  annotation_x <- x_range[1] + c(0.2, 0.8) * diff(x_range)
  annotation_y <- y_range[1] + c(0.8, 0.75) * diff(y_range)

  # create a volcano plot for the current comparison
  volcano <- ggplot(
    result_table,
    aes(x = log2FoldChange, y = -log10(pvalue))
  ) +
    geom_point(aes(color = DE), alpha = 0.5, size = 1.5) +
    scale_color_manual(
      values = c(
        "Upregulated" = "blue",
        "Downregulated" = "red",
        "Not significant" = "gray70"
      )
    ) +
    labs(
      title = "DESeq2 volcano plot",
      subtitle = paste(treatment_group, "vs", reference),
      x = "log2 fold change",
      y = expression(-log[10](p-value)),
      color = "Differential expression"
    ) +
    annotate(
      geom = "text", x = annotation_x, y = rep(annotation_y[1], 2),
      label = c("Down", "Up"), size = 5
    ) +
    annotate(
      geom = "text", x = annotation_x, y = rep(annotation_y[2], 2),
      label = c(down, up), size = 5
    ) +
    theme_bw()

  ggsave(
    filename = file.path(output_dir, paste0("volcano_", safe_comparison, ".jpeg")),
    plot = volcano,
    height = 5,
    width = 8,
    dpi = 300
  )

  summary(result)
  cat("Wrote", safe_comparison, "results to", output_dir, "\n")
}


##########################################################################
#      Post DeSeq2 analysis: combine results and generate heatmap
##########################################################################
# Final results table: filter to wild-type length and add diff_seq and changes columns.


if (!is.null(wild_type_peptide)) {
  res_full <- res_full %>%
    select(-matches("^(diff_seq|changes)(\\.\\d+)?$"))
  wild_type_residues <- str_split(wild_type_peptide, "") %>% first()
  res_full <- res_full %>%
    filter(!is.na(peptide), str_length(peptide) == str_length(wild_type_peptide)) %>%
    mutate(
      diff_seq = map_chr(peptide, function(sequence) {
        residues <- str_split(sequence, "") %>% first()
        str_c(if_else(residues == wild_type_residues, "-", residues), collapse = "")
      }),
      changes = str_count(diff_seq, "[^-]")
    ) %>%
    relocate(diff_seq, .after = peptide) %>%
    relocate(changes, .after = diff_seq) %>%
    relocate(ID, .before = peptide)
}


# Adding Activity column and saving the combined table only when a wild-type peptide is provided.
if (!is.null(wild_type_peptide)) {
  res_full <- res_full %>%
    mutate(
      Activity = rowSums(
        across(starts_with("DE_"), ~ case_when(
          .x == "Upregulated" ~ 1,
          .x == "Downregulated" ~ -1,
          TRUE ~ 0
        )),
        na.rm = TRUE
      )
    )

  write_csv(
    res_full,
    file.path(output_dir, "deseq2_res_full.csv")
  )
  cat("Wrote combined DESeq2 results to", output_dir, "\n")



#################### Plot Results - heatmap Plot ####################
aa_list <- c("H","K","R","D","E","N","Q","S","T","A",
             "I","L","V","M","F","W","Y","G","C","P","μ")

change_cutoffs <- res_full %>%
  filter(between(changes, 1, 4)) %>%
  distinct(changes) %>%
  arrange(changes) %>%
  pull(changes)

if (length(change_cutoffs) == 0) {
  cat("No heatmaps generated: no peptides have 1 to 4 changes\n")
} else {
  walk(change_cutoffs, function(change_cutoff) {
    heatmap_data <- res_full %>%
      filter(changes <= change_cutoff, !is.na(Activity)) %>%
      transmute(Activity, AA = str_split(diff_seq, "")) %>%
      unnest_longer(AA, indices_to = "position") %>%
      filter(AA %in% aa_list) %>%
      group_by(position, AA) %>%
      summarise(Activity = sum(Activity), .groups = "drop") %>%
      complete(position, AA = aa_list)

    mu <- heatmap_data %>%
      filter(AA != "μ") %>%
      group_by(position) %>%
      summarise(Activity = mean(Activity, na.rm = TRUE), .groups = "drop") %>%
      mutate(AA = "μ")

    heatmap_data <- heatmap_data %>%
      filter(AA != "μ") %>%
      bind_rows(mu) %>%
      mutate(AA = factor(AA, levels = aa_list))


    # plotting the heatmap with ggplot2
    heatmap <- ggplot(heatmap_data, aes(AA, position, fill = Activity)) +
      geom_tile(color = "white", linewidth = 0.5) +
      scale_fill_gradient2(
        low = "#aa0d1f",
        mid = "#F7F7F7",
        high = "#2166AC",
        midpoint = 0,
        na.value = "#7c7b7b"
      ) +
      scale_y_reverse(
        breaks = seq_len(str_length(wild_type_peptide)),
        labels = str_split(wild_type_peptide, "") %>% first(),
        expand = c(0, 0)
      ) +
      scale_x_discrete(expand = expansion(add = 0.5)) +
      labs(title = paste("Positional importance and flexibility charts - Changes ≤", change_cutoff), x = NULL, y = NULL) +
      theme_classic()
      

    ggsave(
      filename = file.path(
        output_dir,
        paste0("flexbility_chart_changes_le_", change_cutoff, ".jpeg")
      ),
      plot = heatmap,
      height = 5,
      width = 8,
      dpi = 600
    )
    cat("Wrote flexbility chart for up to", change_cutoff, "changes to", output_dir, "\n")
  })
}
}
