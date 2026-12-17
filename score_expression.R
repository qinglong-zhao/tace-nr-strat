# Single-sample research projection using a frozen discovery-cohort reference.
# Input: a named numeric vector, or a named gene-by-sample numeric matrix.
# Supply the same gene-level log2 expression scale and assay as the reference.
score_expression <- function(expression, model) {
  if (is.numeric(expression) && is.null(dim(expression))) {
    expression <- matrix(expression, ncol = 1L, dimnames = list(names(expression), "Query"))
  }
  stopifnot(is.matrix(expression), is.numeric(expression), !is.null(rownames(expression)),
            !anyDuplicated(rownames(expression)), ncol(expression) > 0L)
  missing <- setdiff(model$universe, rownames(expression))
  if (length(missing)) stop(sprintf("Input lacks %d of %d frozen genes; no score returned.", length(missing), length(model$universe)))
  x <- expression[model$universe, , drop = FALSE]
  if (any(!is.finite(x))) stop("Frozen gene inputs must be finite; no imputation is used.")
  if (is.null(colnames(x))) colnames(x) <- paste0("Query_", seq_len(ncol(x)))
  xc <- sweep(x[names(model$center), , drop = FALSE], 1, model$center)
  r2 <- cor(xc, model$centroids2)
  r3 <- cor(xc, model$centroids3)
  if (any(!is.finite(c(r2, r3)))) stop("Subtype projection is undefined for a constant centered profile.")
  select <- function(r) {
    gap <- apply(r, 1, function(v) { v <- sort(v, decreasing = TRUE); v[1] - v[2] })
    label <- colnames(r)[max.col(r, ties.method = "first")]
    label[gap <= 1e-8] <- NA_character_
    list(label = label, gap = unname(gap))
  }
  k2 <- select(r2); k3 <- select(r3)
  nested <- ifelse(k2$label == "C2" & k3$label %in% c("C2a", "C2b"), k3$label, k2$label)
  agreement <- ifelse(is.na(k2$label) | is.na(k3$label), "Unresolved",
                      ifelse((k2$label == "C1") == (k3$label == "C1"), "Compatible", "Discordant"))
  lens <- colMeans(x[model$len_genes,,drop=FALSE]) - colMeans(x[model$len_reference,,drop=FALSE])
  z <- sweep(sweep(x[names(model$ici_mean), , drop = FALSE], 1, model$ici_mean), 1, model$ici_sd, "/")
  icis <- colMeans(z[model$ici_sets$up, , drop = FALSE]) - colMeans(z[model$ici_sets$down, , drop = FALSE])
  len_high <- lens > model$thresholds[["LEN"]]
  ici_high <- icis >= model$thresholds[["ICI"]]
  category <- ifelse(len_high & ici_high, "LEN high / ICI high", ifelse(len_high, "LEN high / ICI low", ifelse(ici_high, "LEN low / ICI high", "LEN low / ICI low")))
  data.frame(sample = colnames(x), primary_template = k2$label,
             exploratory_k3_template = k3$label, template_compatibility = agreement,
             displayed_subtype = nested, k2_margin = k2$gap, k3_margin = k3$gap,
             k2_best_correlation = apply(r2,1,max), k3_best_correlation = apply(r3,1,max),
             LEN_resistance_expression_score = lens, ICI_expression_score = unname(icis),
             LEN_reference_median = model$thresholds[["LEN"]], ICI_reference_median = model$thresholds[["ICI"]],
             expression_quadrant = category, scope = "Research only; no estimated treatment benefit", row.names = NULL)
}
