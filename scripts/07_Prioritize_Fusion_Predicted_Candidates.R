# In R or RStudio, set the working directory to the project root, then source
# this script. Input settings below use filenames relative to seq_pred_dir.

peptide_dir <- file.path("processed_data", "C_Peptides")
seq_pred_dir <- file.path("processed_data", "D_Sequence_Based_Prediction")
metadata_file <- file.path(peptide_dir, "fusion_peptide_metadata.csv")

# NULL auto-detects a standard IEDB export. Set the exact filename if multiple
# BA runs are present. Use "-" to skip a class or omit its sequence table.
class_I_peptide_file <- NULL
class_I_sequence_file <- NULL
class_II_peptide_file <- NULL
class_II_sequence_file <- NULL

read_table <- function(path, nrows = -1L) {
  tbl <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, nrows = nrows)
  names(tbl) <- gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(trimws(names(tbl)))))
  if (anyDuplicated(names(tbl))) stop("Duplicate normalized column names in ", path)
  tbl
}
column <- function(tbl, choices, required = TRUE) {
  matches <- intersect(choices, names(tbl))
  if (length(matches)) return(tbl[[matches[1L]]])
  if (required) stop("Missing column: ", paste(choices, collapse = " or "))
  rep(NA, nrow(tbl))
}
find_iedb_exports <- function(peptide_file, sequence_file, ba_column) {
  if (is.null(peptide_file)) {
    candidates <- list.files(seq_pred_dir, pattern = "^peptide_table.*[.]csv$",
                             full.names = TRUE)
    contains_ba <- vapply(candidates, function(path) {
      ba_column %in% names(read_table(path, nrows = 0L))
    }, logical(1))
    candidates <- candidates[contains_ba]
    if (length(candidates) > 1L) {
      stop("Multiple exports contain ", ba_column, ": ",
           paste(basename(candidates), collapse = ", "),
           ". Set the corresponding peptide filename at the top of the script.")
    }
    peptide_path <- if (length(candidates)) candidates[1L] else "-"
  } else {
    peptide_path <- if (peptide_file == "-") "-" else file.path(seq_pred_dir, peptide_file)
  }
  if (peptide_path == "-") return(c(peptide = "-", sequence = "-"))
  if (is.null(sequence_file)) {
    sequence_name <- sub("^peptide_table", "sequence_table", basename(peptide_path))
    candidate <- file.path(seq_pred_dir, sequence_name)
    sequence_path <- if (candidate != peptide_path && file.exists(candidate)) candidate else "-"
  } else {
    sequence_path <- if (sequence_file == "-") "-" else file.path(seq_pred_dir, sequence_file)
  }
  c(peptide = peptide_path, sequence = sequence_path)
}

class_I_files <- find_iedb_exports(class_I_peptide_file, class_I_sequence_file,
                                   "netmhcpan_ba_percentile")
class_II_files <- find_iedb_exports(class_II_peptide_file, class_II_sequence_file,
                                    "netmhciipan_ba_percentile")
if (all(c(class_I_files[["peptide"]], class_II_files[["peptide"]]) == "-")) {
  stop("No BA peptide table found in ", seq_pred_dir,
       ". Export the IEDB BA peptide table or set its filename above.")
}

class_alleles <- list(
  MHC_I = "HLA-A*02:01",
  MHC_II = paste0("HLA-", c("DRB1*03:01", "DRB1*07:01", "DRB1*15:01",
                          "DRB3*01:01", "DRB3*02:02", "DRB4*01:01", "DRB5*01:01"))
)
# Class I follows the practicum BA filter. The same numeric cutoff is an
# exploratory Class II BA filter and does not reuse Class II EL results.
rank_cutoff <- c(MHC_I = 2, MHC_II = 2)

meta <- read_table(metadata_file)
required <- c("peptide_id", "mhc_class", "peptide_sequence", "peptide_length",
              "peptide_type", "fusion_peptide_id", "reference_parent", "reference_status",
              "source_table_row", "reported_count", "trim")
if (!all(required %in% names(meta))) stop("Metadata is missing required columns.")
if (anyDuplicated(meta$peptide_id)) stop("Duplicate peptide IDs in metadata.")
if (!all(meta$mhc_class %in% names(class_alleles))) stop("Unknown MHC class.")
if (!all(meta$peptide_type %in% c("fusion", "wild_type"))) stop("Unknown peptide type.")
if (!all(nchar(meta$peptide_sequence) == meta$peptide_length)) stop("Metadata peptide length mismatch.")
fusion_meta <- meta[meta$peptide_type == "fusion", ]
parent <- match(meta$fusion_peptide_id, fusion_meta$peptide_id)
if (anyNA(parent) || !all(meta$mhc_class == fusion_meta$mhc_class[parent]) ||
    !all(meta$peptide_length == fusion_meta$peptide_length[parent])) {
  stop("A record lacks a same-class, same-length fusion pairing.")
}

qc <- list()
add_qc <- function(cls, check, n_fail, level, note = "") {
  qc[[length(qc) + 1L]] <<- data.frame(mhc_class = cls, check = check,
    n_fail = n_fail, level = level, note = note)
}
allele_key <- function(x) sub("^HLA-", "", toupper(trimws(x)))
prediction_key <- function(sequence, allele) paste(sequence, allele_key(allele), sep = "|")

link_class <- function(cls, pred_file, seq_file) {
  m <- meta[meta$mhc_class == cls, ]
  alleles <- class_alleles[[cls]]
  linked <- m[rep(seq_len(nrow(m)), each = length(alleles)), , drop = FALSE]
  linked$allele <- rep(alleles, times = nrow(m))
  linked$binding_submitted_id <- NA_character_
  linked$binding_link_method <- "not_found"
  linked$ba_core <- NA_character_
  linked$ba_ic50 <- NA_real_
  linked$ba_percentile <- NA_real_
  if (pred_file == "-") {
    add_qc(cls, "BA prediction table supplied", 1L, "warning", "No BA input supplied.")
  } else {
    p <- read_table(pred_file)
    model <- if (cls == "MHC_I") "netmhcpan_ba" else "netmhciipan_ba"
    scores <- data.frame(
      seq_num = as.character(column(p, c("seq", "seq_num", "sequence_number"), FALSE)),
      peptide = toupper(trimws(column(p, c("peptide", "pred_peptide")))),
      allele = allele_key(column(p, "allele")),
      ba_core = as.character(column(p, c(paste0(model, "_core"), "ba_core"), FALSE)),
      ba_ic50 = as.numeric(column(p, c(paste0(model, "_ic50"), "ba_ic50", "ic50_nm"), FALSE)),
      ba_percentile = as.numeric(column(p, c(paste0(model, "_percentile"), "ba_percentile")))
    )
    scores <- scores[scores$allele %in% allele_key(alleles), ]
    scores$submitted_id <- rep(NA_character_, nrow(scores))
    add_qc(cls, "Expected HLA alleles present", sum(!allele_key(alleles) %in% scores$allele),
           "warning", paste(alleles, collapse = ", "))
    if (seq_file != "-") {
      q <- read_table(seq_file)
      seq_num <- as.character(column(q, c("seq", "seq_num", "sequence_number")))
      if (anyDuplicated(seq_num)) stop("Duplicate sequence numbers in ", seq_file)
      idx <- match(scores$seq_num, seq_num)
      scores$submitted_id <- sub("[[:space:]].*$", "", column(q, c("sequence_name", "submitted_id"))[idx])
      submitted <- toupper(trimws(column(q, c("sequence", "peptide_sequence"))[idx]))
      metadata_idx <- match(scores$submitted_id, m$peptide_id)
      bad <- is.na(idx) | is.na(submitted) | submitted != scores$peptide |
        (!is.na(metadata_idx) & m$peptide_sequence[metadata_idx] != scores$peptide)
      add_qc(cls, "IEDB peptide and submitted sequence agree", sum(bad), "error",
             "Mismatched rows excluded. Submit pre-cut FASTA peptides as-is.")
      scores <- scores[!bad, ]
    } else {
      add_qc(cls, "IEDB sequence table supplied", 1L, "warning", "Exact-sequence linkage only.")
    }
    add_qc(cls, "Scored peptides occur in FASTA metadata",
           sum(!scores$peptide %in% m$peptide_sequence), "warning")
    invalid <- !is.finite(scores$ba_percentile) | scores$ba_percentile < 0 | scores$ba_percentile > 100
    add_qc(cls, "BA percentiles are numeric and between 0 and 100", sum(invalid), "error")
    scores <- scores[!invalid, ]
    score_keys <- prediction_key(scores$peptide, scores$allele)
    groups <- split(seq_len(nrow(scores)), score_keys)
    conflicts <- vapply(groups, function(ids) {
      length(unique(scores$ba_percentile[ids])) > 1L ||
        length(unique(na.omit(scores$ba_ic50[ids]))) > 1L
    }, logical(1))
    add_qc(cls, "Identical sequences have consistent BA scores", sum(conflicts), "error",
           "Conflicting peptide–allele keys excluded.")
    groups <- groups[!conflicts]
    keys <- prediction_key(linked$peptide_sequence, linked$allele)
    for (i in which(keys %in% names(groups))) {
      ids <- groups[[keys[i]]]
      exact <- ids[which(scores$submitted_id[ids] == linked$peptide_id[i])]
      k <- if (length(exact)) exact[1L] else ids[1L]
      linked$binding_submitted_id[i] <- scores$submitted_id[k]
      linked$binding_link_method[i] <- if (length(exact)) "exact_id" else "identical_sequence"
      linked$ba_core[i] <- scores$ba_core[k]
      linked$ba_ic50[i] <- scores$ba_ic50[k]
      linked$ba_percentile[i] <- scores$ba_percentile[k]
    }
  }
  add_qc(cls, "Expected peptide–allele BA scores present", sum(is.na(linked$ba_percentile)),
         "warning", paste(nrow(linked), "expected FASTA record–allele combinations."))
  linked
}
linked <- rbind(link_class("MHC_I", class_I_files[["peptide"]], class_I_files[["sequence"]]),
                link_class("MHC_II", class_II_files[["peptide"]], class_II_files[["sequence"]]))

mutant <- linked[linked$peptide_type == "fusion", ]
wt <- linked[linked$peptide_type == "wild_type", ]
pair_keys <- c("fusion_peptide_id", "mhc_class", "allele")
mutant <- mutant[c(pair_keys, "source_table_row", "reported_count", "trim", "peptide_length",
                   "peptide_sequence", "ba_core", "ba_ic50", "ba_percentile")]
wt <- wt[c(pair_keys, "peptide_id", "reference_parent", "reference_status",
           "peptide_sequence", "ba_core", "ba_ic50", "ba_percentile")]
names(mutant)[match(c("peptide_sequence", "ba_core", "ba_ic50", "ba_percentile"), names(mutant))] <-
  c("mutant_peptide", "mut_ba_core", "mut_ba_ic50", "mut_ba_percentile")
names(wt)[match(c("peptide_id", "peptide_sequence", "ba_core", "ba_ic50", "ba_percentile"), names(wt))] <-
  c("wt_peptide_id", "wt_peptide", "wt_ba_core", "wt_ba_ic50", "wt_ba_percentile")
paired <- merge(mutant, wt, by = pair_keys, all.x = TRUE, sort = FALSE)
paired <- paired[order(match(paired$fusion_peptide_id, meta$peptide_id),
                       paired$allele, match(paired$reference_parent, c("EWSR1", "FLI1"))), ]
paired$ba_percentile_gain <- paired$wt_ba_percentile - paired$mut_ba_percentile
paired$comparison_status <- ifelse(is.na(paired$wt_peptide_id), "reference_unavailable",
  ifelse(is.na(paired$mut_ba_percentile) | is.na(paired$wt_ba_percentile),
         "score_missing", "paired_scores_available"))

# Rank the fusion–allele record once, independently of parental reference scores.
ranked <- mutant[which(mutant$mut_ba_percentile < rank_cutoff[mutant$mhc_class]), ]
ranked <- ranked[order(ranked$mhc_class, ranked$mut_ba_percentile, ranked$mut_ba_ic50,
                       ranked$source_table_row, ranked$trim, ranked$allele), ]
ranked$rank <- if (nrow(ranked)) {
  as.integer(ave(seq_len(nrow(ranked)), ranked$mhc_class, FUN = seq_along))
} else {
  integer(0)
}
ranked <- ranked[c("rank", setdiff(names(ranked), "rank"))]

# Add each parent separately, keeping one ranked row per fusion–allele.
reference_cols <- c("wt_peptide_id", "reference_status", "wt_peptide",
                    "wt_ba_core", "wt_ba_ic50", "wt_ba_percentile",
                    "ba_percentile_gain", "comparison_status")
rank_group <- do.call(paste, c(ranked[pair_keys], sep = "|"))
for (parent_name in c("EWSR1", "FLI1")) {
  parent_rows <- paired[which(paired$reference_parent == parent_name), ]
  parent_group <- do.call(paste, c(parent_rows[pair_keys], sep = "|"))
  if (anyDuplicated(parent_group)) {
    stop("Multiple references for a fusion–allele pair and parent: ", parent_name)
  }
  reference_idx <- match(rank_group, parent_group)
  references <- parent_rows[reference_idx, reference_cols, drop = FALSE]
  references$comparison_status[is.na(reference_idx)] <- "reference_unavailable"
  names(references) <- paste0(tolower(parent_name), "_", names(references))
  ranked <- cbind(ranked, references)
}

dir.create(seq_pred_dir, recursive = TRUE, showWarnings = FALSE)
outputs <- list(linkage_qc_ba = do.call(rbind, qc),
  linked_predictions_all_peptides_ba = linked,
  paired_mutant_wt_predictions_ba = paired,
  ranked_candidates_ba = ranked)
for (name in names(outputs)) {
  write.csv(outputs[[name]], file.path(seq_pred_dir, paste0(name, ".csv")),
            row.names = FALSE, na = "")
}
