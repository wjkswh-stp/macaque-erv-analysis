df <- read.csv("C:/Users/12913/Desktop/chromosome_erv_table.csv", stringsAsFactors = FALSE)
required_cols <- c("chr", "len_i", "obs_i")
required_cols <- c("chr", "len_i", "obs_i")
if (!all(required_cols %in% names(df))) {
  stop("Input table must contain columns: chr, len_i, obs_i")
}

if (any(is.na(df$len_i)) || any(is.na(df$obs_i))) {
  stop("Missing values found in len_i or obs_i columns.")
}

if (any(df$len_i <= 0)) {
  stop("All chromosome lengths must be positive.")
}

if (any(df$obs_i < 0)) {
  stop("ERV counts must be non-negative.")
}
obs <- as.integer(df$obs_i)
len <- as.numeric(df$len_i)
N <- sum(obs)
p <- len / sum(len)
exp_counts <- N * p
T_obs <- sum((obs - exp_counts)^2 / exp_counts)
B <- 10000
T_sim <- numeric(B)
sim_counts_mat <- matrix(0L, nrow = B, ncol = length(obs))

for (b in 1:B) {
  sim_counts <- as.vector(rmultinom(1, size = N, prob = p))
  sim_counts_mat[b, ] <- sim_counts
  T_sim[b] <- sum((sim_counts - exp_counts)^2 / exp_counts)
}

p_global <- (1 + sum(T_sim >= T_obs)) / (B + 1)
p_over <- numeric(length(obs))
p_under <- numeric(length(obs))
p_two_sided <- numeric(length(obs))

for (i in seq_along(obs)) {
  p_over[i] <- (1 + sum(sim_counts_mat[, i] >= obs[i])) / (B + 1)
  p_under[i] <- (1 + sum(sim_counts_mat[, i] <= obs[i])) / (B + 1)
  p_two_sided[i] <- min(1, 2 * min(p_over[i], p_under[i]))
}

p_fdr <- p.adjust(p_two_sided, method = "fdr")
result <- data.frame(
  chr = df$chr,
  len_i = df$len_i,
  obs_i = obs,
  expected = exp_counts,
  residual = obs - exp_counts,
  p_over = p_over,
  p_under = p_under,
  p_two_sided = p_two_sided,
  p_fdr = p_fdr,
  stringsAsFactors = FALSE
)

print(result)
cat("\nGlobal Monte Carlo p-value =", p_global, "\n")
write.csv(result, "erv_monte_carlo_results.csv", row.names = FALSE)
global_summary <- data.frame(
  N_total = N,
  T_observed = T_obs,
  global_p_value = p_global,
  B = B
)

write.csv(global_summary, "erv_monte_carlo_global_summary.csv", row.names = FALSE)

hist(T_sim, breaks = 50, main = "Null distribution of test statistic",
     xlab = "Simulated T")
abline(v = T_obs, col = "red", lwd = 2)
