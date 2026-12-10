## G.O. et al. - Epiphyte bromeliads in Caatinga: Niche Overlap, Climatic Breadth, and Specialization in Epiphyte-Phorophyte Network. - Austral Ecology

library(bipartite)


# Plot the bipartite network
plotweb(netforofito)

# Simulation settings
N <- 10000
set.seed(1987)

# Helper function to compute network-level metrics and modularity
calc_metrics <- function(web) {
  # 1. Network-level indices (connectance, niche overlap, weighted NODF, and H2')
  nl <- unlist(networklevel(
    web,
    index = c("connectance", "niche overlap", "weighted NODF", "H2"),
    level = "both",
    weighted = TRUE,
    dist = "horn",
    normalise = TRUE,
    empty.web = TRUE,
    H2_integer = TRUE
  ))
  
  # 2. Quantitative modularity (Beckett's algorithm)
  mod <- computeModules(web, method = "Beckett")@likelihood
  names(mod) <- "modularity"
  
  return(c(nl, mod))
}

# 1. Compute observed values
obs_net <- calc_metrics(netforofito)

# 2. Generate null models using vaznull
null_nets <- nullmodel(
  netforofito,
  N = N,
  method = "vaznull"
)

# 3. Compute metrics across all 10,000 null networks (sequential)
null_net <- sapply(null_nets, calc_metrics)

# 4. Calculate p-values and null model summary statistics
network_results <- data.frame(
  index = names(obs_net),
  observed = as.numeric(obs_net),
  null_mean = NA_real_,
  null_sd = NA_real_,
  z_score = NA_real_,
  p_two_tailed = NA_real_
)

for (i in seq_along(obs_net)) {
  values <- null_net[i, ]
  values <- values[is.finite(values)]
  observed <- obs_net[i]
  
  p_lower <- (sum(values <= observed) + 1) / (length(values) + 1)
  p_upper <- (sum(values >= observed) + 1) / (length(values) + 1)
  
  network_results$null_mean[i] <- mean(values)
  network_results$null_sd[i] <- sd(values)
  network_results$z_score[i] <- (observed - mean(values)) / sd(values)
  network_results$p_two_tailed[i] <- min(1, 2 * min(p_lower, p_upper))
}


  "nullmodel_networklevel_vaznull.csv",
  row.names = FALSE
)
