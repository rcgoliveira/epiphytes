## Epiphytic bromeliads in the Caatinga: niche overlap, climatic breadth,
## and specialization in an epiphyte-phorophyte network - Austral Ecology

library(bipartite)

# Aggregated interaction matrix (Table 1: rows = phorophytes, columns = epiphytes)
netforofito <- matrix(
  c(
    28,  21,  26,  # Cenostigma microphyllum
    98, 226, 181,  # Simira gardneriana
     8,   4,  14,  # Cordia sp.
     9,  35,   4,  # Pilosocereus catingicola
    69, 195, 133,  # Aspidosperma oliganthum
    71,  78, 151,  # Aspidosperma pyrifolium
     5,   1,   2,  # Spondias tuberosa
    33,  24,   3,  # Handroanthus sp.
    32,   4,  44,  # Luetzelburgia bahiensis
    19,   5,   9,  # Strychnos rubiginosa
     2,   0,   1,  # Cnidoscolus sp.
     0,   0,   1   # Lantana sp.
  ),
  nrow = 12,
  byrow = TRUE,
  dimnames = list(
    c(
      "Cenostigma microphyllum", "Simira gardneriana", "Cordia sp.",
      "Pilosocereus catingicola", "Aspidosperma oliganthum",
      "Aspidosperma pyrifolium", "Spondias tuberosa", "Handroanthus sp.",
      "Luetzelburgia bahiensis", "Strychnos rubiginosa",
      "Cnidoscolus sp.", "Lantana sp."
    ),
    c("T. streptocarpa", "T. loliacea", "T. recurvata")
  )
)

# Plot the bipartite network
plotweb(netforofito)

# Simulation settings
N <- 10000
set.seed(1987)

# Helper function to compute network-level metrics and quantitative modularity
calc_metrics <- function(web) {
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

  mod <- computeModules(web, method = "Beckett")@likelihood
  names(mod) <- "modularity"

  c(nl, mod)
}

# 1. Compute observed values
obs_net <- calc_metrics(netforofito)

# 2. Generate null models using vaznull
null_nets <- nullmodel(netforofito, N = N, method = "vaznull")

# 3. Compute metrics across all 10,000 null networks
null_net <- sapply(null_nets, calc_metrics)

# 4. Calculate two-tailed p-values and null model summary statistics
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

  null_m <- mean(values)
  null_s <- sd(values)

  network_results$null_mean[i] <- null_m
  network_results$null_sd[i] <- null_s
  network_results$z_score[i] <- ifelse(null_s > 0, (observed - null_m) / null_s, NA_real_)
  network_results$p_two_tailed[i] <- min(1, 2 * min(p_lower, p_upper))
}

print(network_results)

write.csv(
  network_results,
  "nullmodel_networklevel_vaznull.csv",
  row.names = FALSE
)

sessionInfo()
