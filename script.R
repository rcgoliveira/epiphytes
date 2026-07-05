#Scripts used to evaluate phorophyte-epiphyte networks
library(bipartite)
plotweb(x, text.rot = 90, arrow="down center", col.interaction="wheat2", 
       y.lim=c(-1, 2.5))

networklevel(x)
PAC(x2)
plotPAC(x2)

visweb(x)

specieslevel(x)

n_nulls <- 10000

nulls <- nullmodel(x, N = n_nulls, method = "vaznull")
get_index <- function(nulls, index) {
  sapply(nulls, function(x) networklevel(x, index = index))
}

obs_conn <- networklevel(x, index = "connectance")
null_conn <- get_index(nulls, "connectance")
pval_conn <- mean(null_conn >= obs_conn)

obs_nodf <- networklevel(x, index = "nestedness")
null_nodf <- get_index(nulls, "nestedness")
pval_nodf <- mean(null_nodf >= obs_nodf)

obs_h2 <- networklevel(x, index = "H2")
null_h2 <- get_index(nulls, "H2")
pval_h2 <- mean(null_h2 >= obs_h2)

