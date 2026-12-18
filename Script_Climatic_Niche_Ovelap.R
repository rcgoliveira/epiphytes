# NicheRover

library(nicheROVER)
library(raster)
library(usdm)

predictors <- stack(files) #Files - environmental data

pred1  <- subset(predictors, "wc2.1_30s_bio_1")
pred4  <- subset(predictors, "wc2.1_30s_bio_4")
pred12 <- subset(predictors, "wc2.1_30s_bio_12")
pred15 <- subset(predictors, "wc2.1_30s_bio_15")

envdata1  <- extract(pred1, species[, 2:3])
envdata4  <- extract(pred4, species[, 2:3])
envdata12 <- extract(pred12, species[, 2:3])
envdata15 <- extract(pred15, species[, 2:3])

nspecies <- data.frame(
  species = species[, 1],
  bio1    = envdata1,
  bio4    = envdata4,
  bio12   = envdata12,
  bio15   = envdata15
)
nspecies <- na.omit(nspecies)

viftest <- usdm::vifstep(nspecies[, 2:5], th = 10, size = 1000, method = "spearman")
viftest

nspecies <- unique(nspecies)
contagem <- table(nspecies$species)
nspecies <- nspecies[nspecies$species %in% names(contagem[contagem > 4]), ]
nspecies$species <- droplevels(as.factor(nspecies$species))

nsamples <- 1e4
system.time({
  nspecies.par <- tapply(1:nrow(nspecies), nspecies$species, function(ii) {
    niw.post(nsamples = nsamples, X = as.matrix(nspecies[ii, 2:5]))
  })
})

# colors for each species
base_palette <- c("red", "orange", "yellow3", "green", "blue", "lightblue", "purple",
                  "indianred", "darkorange", "gold", "lightgreen", "darkblue",
                  "turquoise", "orchid", "red4", "orangered", "darkgoldenrod1",
                  "darkgreen", "deepskyblue4", "deepskyblue", "darkmagenta")
clrs <- rep(base_palette, length.out = length(nspecies.par))

par(mar = c(4, 4, .5, .1) + .1, mfrow = c(1, 3))
niche.par.plot(nspecies.par, col = clrs, plot.index = 1)
niche.par.plot(nspecies.par, col = clrs, plot.index = 2)
niche.par.plot(nspecies.par, col = clrs, plot.index = 1:2)
legend("right", legend = names(nspecies.par), fill = clrs, bty = "n")

nspecies.data <- tapply(1:nrow(nspecies), nspecies$species, function(ii) {
  as.matrix(nspecies[ii, 2:5])
})

tiff(filename = "nicheplot2Depifitdnovo.tiff", width = 22, height = 15, units = "cm", res = 600, compression = "lzw")
par(oma = c(0, 0, 0, 8))

niche.plot(niche.par = nspecies.par,
           niche.data = nspecies.data,
           alpha = 0.95,
           pfrac = .05,
           iso.names = expression("bio1", "bio4", "bio12", "bio15"),
           col = clrs,
           xlab = "Niche Comparison",
           legend = FALSE)

par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("right", legend = names(nspecies.par), fill = clrs, bty = "n", cex = 0.85, text.font = 3, xpd = NA)
dev.off()


over.stat <- overlap(nspecies.par, nreps = nsamples, nprob = 1e4, alpha = 0.95)

over.mean <- apply(over.stat, c(1:2, 4), mean) * 100
round(over.mean, 1)

over.cred <- apply(over.stat * 100, c(1:2, 4), quantile, prob = c(.025, .975), na.rm = TRUE)
round(over.cred[, , , 1], 1)
round(over.cred[, , , 2], 1)

tiff(filename = "nicheoverlapepifPres.tiff", width = 20, height = 15, units = "cm", res = 600, compression = "lzw")
overlap.plot(over.stat, col = clrs, mean.cred.col = "black", equal.axis = TRUE,
             xlab = "Overlap Probability (%) -- Niche Region Size: 95%")
dev.off()


nspecies.size <- sapply(nspecies.par, function(spec) {
  apply(spec$Sigma, 3, niche.size, alpha = .95)
})

rbind(
  est   = colMeans(nspecies.size),
  sd    = apply(nspecies.size, 2, sd),
  lower = apply(nspecies.size, 2, quantile, probs = 0.025),
  upper = apply(nspecies.size, 2, quantile, probs = 0.975)
)

par(mfrow = c(1, 1), mar = c(8, 4, 2, 1))
boxplot(nspecies.size, col = clrs, pch = 16, cex = .5, ylab = "Niche Size", xlab = "", las = 2)
