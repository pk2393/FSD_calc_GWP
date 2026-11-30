## MERS posterior predictive check and probability mass contours.

code_dir <- "code"
results_dir <- "results"
source(file.path(code_dir, "load_data.R"))
source(file.path(code_dir, "funcs_util.R"))
source(file.path(code_dir, "funcs_solveH.R"))

library(ggplot2)
library(patchwork)

mass_levels   <- c(0.50, 0.80, 0.95)
out_plot_pdf    <- file.path(results_dir, "Fig2_ppc_mass_contour.pdf")
out_summary_csv <- file.path(results_dir, "ppc_panel_summary.csv")

draws <- read.csv(file.path(results_dir, "posterior_draws.csv"), check.names = FALSE)

# Rows are offspring types and columns are parent types (child, adult).
M <- matrix(c(5.5, 1.3,
              3.9, 4.6), nrow = 2, byrow = TRUE)
M <- M / max(eigen(M)$values)

dmax <- max(df_summ$n_reports, na.rm = TRUE)
N <- pick_fft_N(dmax)

n_all <- nrow(draws)

## Accumulate posterior mean probabilities for each index category.
pmf1_sum <- matrix(0, nrow = dmax + 1, ncol = dmax + 1)  # index = child
pmf2_sum <- matrix(0, nrow = dmax + 1, ncol = dmax + 1)  # index = adult
pmfM_sum <- matrix(0, nrow = dmax + 1, ncol = dmax + 1)  # mixture (for index unknown)

ok_count <- 0L

for (i in seq_len(n_all)) {
  r     <- exp(draws$log_r[i])
  k     <- exp(draws$log_k[i])
  S     <- 1 / (1 + exp(-draws$logit_S[i]))
  fracC <- 1 / (1 + exp(-draws$logit_fracC[i]))

  MM <- diag(c(1, S)) %*% M / max(eigen(diag(c(1, S)) %*% M)$values)
  ngm <- r * MM

  pars <- offspring_params(ngm)
  R <- pars$R
  p_list <- pars$p_list

  if (r <= 1) {
    Q <- c(1, 1)
  } else {
    Q <- extinction_prob(R, p_list, k)
  }

  rad <- choose_rad_solveH(Q, R, p_list, k,
                           rad_cap = 0.95,
                           target_rho = 0.975)

  tables <- tryCatch(
    precompute_tables(N, R, p_list, k, rad),
    error = function(e) NULL
  )
  if (is.null(tables)) next

  # Mix the unconditional probabilities separately for each posterior draw.
  pmf1 <- final_size_table_uncond(dmax, index = 1, tables = tables)
  pmf2 <- final_size_table_uncond(dmax, index = 2, tables = tables)

  pmfM <- fracC * pmf1 + (1 - fracC) * pmf2

  pmf1_sum <- pmf1_sum + pmf1
  pmf2_sum <- pmf2_sum + pmf2
  pmfM_sum <- pmfM_sum + pmfM

  ok_count <- ok_count + 1L

  if (i %% 50 == 0) {
    cat("processed", i, "/", n_all, " draws (ok =", ok_count, ")\n")
  }
}

if (ok_count == 0) stop("No posterior draw produced a finite-size probability table.")

pmf1_mean <- pmf1_sum / ok_count
pmf2_mean <- pmf2_sum / ok_count
pmfM_mean <- pmfM_sum / ok_count

# Threshold calculation for HPD (mass) regions
hpd_thresh_unnormalized <- function(pmf, alpha = 0.95) {
  v <- as.vector(pmf)
  v <- v[is.finite(v) & v > 0]
  if (length(v) == 0) return(NA_real_)

  v <- sort(v, decreasing = TRUE)
  target <- alpha * sum(v)  # Mass relative to the finite grid shown.
  v[which(cumsum(v) >= target)[1]]
}

get_contour_thresholds <- function(pmf, mass_levels) {
  sapply(mass_levels, function(a) hpd_thresh_unnormalized(pmf, a))
}

panel_summary_df <- data.frame(
  panel = c("child_index", "adult_index", "index_unknown"),
  pmf_sum = c(sum(pmf1_mean), sum(pmf2_mean), sum(pmfM_mean)),
  mass50 = c(
    hpd_thresh_unnormalized(pmf1_mean, 0.50),
    hpd_thresh_unnormalized(pmf2_mean, 0.50),
    hpd_thresh_unnormalized(pmfM_mean, 0.50)
  ),
  mass80 = c(
    hpd_thresh_unnormalized(pmf1_mean, 0.80),
    hpd_thresh_unnormalized(pmf2_mean, 0.80),
    hpd_thresh_unnormalized(pmfM_mean, 0.80)
  ),
  mass95 = c(
    hpd_thresh_unnormalized(pmf1_mean, 0.95),
    hpd_thresh_unnormalized(pmf2_mean, 0.95),
    hpd_thresh_unnormalized(pmfM_mean, 0.95)
  ),
  ok_draws = ok_count,
  total_draws = n_all,
  stringsAsFactors = FALSE
)

write.csv(panel_summary_df, out_summary_csv, row.names = FALSE)

df_obs <- df_summ
df_obs$idx_unknown <- df_obs$n_reports - df_obs$n_child - df_obs$n_adult

complete_child <- subset(df_obs, index_category == "child" & idx_unknown == 0)
complete_adult <- subset(df_obs, index_category == "adult" & idx_unknown == 0)

partial_child  <- subset(df_obs, index_category == "child" & idx_unknown > 0)
partial_adult  <- subset(df_obs, index_category == "adult" & idx_unknown > 0)

noindex_all    <- subset(df_obs, index_category == "NR")

eps <- 1e-30

pmf_to_df <- function(pmf, min_C = 0, min_A = 0) {
  dmax <- nrow(pmf) - 1
  df <- expand.grid(n_child = 0:dmax, n_adult = 0:dmax)
  df$p <- as.vector(pmf)

  df$logp_true <- log10(df$p + eps)

  # Clip the fill scale only. Contours use logp_true.
  min_p <- 1e-6
  df$p_plot <- pmax(df$p, min_p)

  is_impossible <- (df$n_child < min_C) | (df$n_adult < min_A) | (df$n_child == 0 & df$n_adult == 0)
  df$p_plot[is_impossible] <- NA

  df
}

make_pts_df <- function(df, min_C = 0, min_A = 0) {
  if (is.null(df) || nrow(df) == 0) return(NULL)

  res <- data.frame(
    x = df$n_child,
    y = df$n_adult
  )
  keep <- res$x >= min_C & res$y >= min_A & !(res$x == 0 & res$y == 0)
  res <- res[keep, , drop = FALSE]

  if (nrow(res) == 0) return(NULL)
  return(res)
}

make_seg_df <- function(df, min_C = 0, min_A = 0) {
  if (is.null(df) || nrow(df) == 0) return(NULL)

  res <- data.frame(
    x0 = df$n_child,
    y0 = df$n_adult + df$idx_unknown,
    x1 = df$n_child + df$idx_unknown,
    y1 = df$n_adult
  )

  # Clip each endpoint to the feasible age counts at fixed total cluster size.
  total <- res$x0 + res$y0

  res$x0 <- pmax(res$x0, min_C)
  res$y0 <- total - res$x0

  res$y1 <- pmax(res$y1, min_A)
  res$x1 <- total - res$y1

  keep_valid <- res$x0 <= res$x1 & total > 0
  res <- res[keep_valid, , drop = FALSE]

  if (nrow(res) == 0) return(NULL)
  return(res)
}

plot_pmf_gg <- function(pmf, title,
                        pts_complete = NULL,
                        seg_partial  = NULL,
                        seg_noindex  = NULL,
                        min_C = 0,
                        min_A = 0) {

  dfp <- pmf_to_df(pmf, min_C, min_A)

  thr <- get_contour_thresholds(pmf, mass_levels)
  thr <- pmax(thr, eps)
  thr_log <- log10(thr)

  g <- ggplot(dfp, aes(x = n_child, y = n_adult)) +
    geom_raster(aes(fill = p_plot), interpolate = FALSE) +
    geom_contour(
      aes(z = logp_true),
      breaks = thr_log,
      colour = "black",
      linewidth = 0.5
    ) +
    coord_equal(expand = FALSE) +
    scale_fill_gradient(
      trans = "log10",
      low  = "#9ecae1",
      high = "#081d58",
      name = "Probability",
      limits = c(1e-6, 1),
      breaks = c(1e-6, 1e-4, 1e-2, 1),
      labels = expression(10^{-6}, 10^{-4}, 10^{-2}, 1),
      na.value = "white"
    ) +
    labs(
      title = title,
      x = "C (child)",
      y = "A (adult)"
    ) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank())

  obs_color <- "red"

  add_segments_and_points <- function(gg, seg_df, line_type = "solid") {
    if (is.null(seg_df) || nrow(seg_df) == 0) return(gg)

    is_pt <- seg_df$x0 == seg_df$x1 & seg_df$y0 == seg_df$y1

    if (any(is_pt)) {
      gg <- gg + geom_point(
        data = seg_df[is_pt, ],
        aes(x = x0, y = y0),
        colour = obs_color,
        shape = 16,
        size = 2.0,
        inherit.aes = FALSE
      )
    }

    if (any(!is_pt)) {
      gg <- gg + geom_segment(
        data = seg_df[!is_pt, ],
        aes(x = x0, y = y0, xend = x1, yend = y1),
        colour = obs_color,
        linewidth = 0.7,
        linetype = line_type,
        lineend = "round",
        inherit.aes = FALSE
      )
    }

    gg
  }

  pts <- make_pts_df(pts_complete, min_C, min_A)
  if (!is.null(pts) && nrow(pts) > 0) {
    g <- g + geom_point(
      data = pts,
      aes(x = x, y = y),
      colour = obs_color,
      shape = 16,
      size = 2.0,
      inherit.aes = FALSE
    )
  }

  seg1 <- make_seg_df(seg_partial, min_C, min_A)
  g <- add_segments_and_points(g, seg1, line_type = "solid")

  seg2 <- make_seg_df(seg_noindex, min_C, min_A)
  g <- add_segments_and_points(g, seg2, line_type = "dashed")

  g
}

p_child <- plot_pmf_gg(
  pmf1_mean,
  title = "Index = child",
  pts_complete = complete_child,
  seg_partial  = partial_child,
  seg_noindex  = noindex_all,
  min_C = 1,
  min_A = 0
)

p_adult <- plot_pmf_gg(
  pmf2_mean,
  title = "Index = adult",
  pts_complete = complete_adult,
  seg_partial  = partial_adult,
  seg_noindex  = noindex_all,
  min_C = 0,
  min_A = 1
)

p_mix <- plot_pmf_gg(
  pmfM_mean,
  title = "Index unknown",
  pts_complete = NULL,
  seg_partial  = NULL,
  seg_noindex  = noindex_all,
  min_C = 0,
  min_A = 0
)

p_all <- p_child + p_adult + p_mix + patchwork::plot_layout(ncol = 3)
ggsave(out_plot_pdf, p_all, width = 16, height = 5)
