#!/usr/bin/env Rscript
# Exploration: find DoRothEA TFs that have a short, directed path to a
# metabolite node in the cosmosR meta-network, so we can engineer a coherent
# small-sample CARNIVAL demo. Prints candidate (TF -> metabolite) paths.
.libPaths(c("/opt/R-libs", .libPaths()))
suppressPackageStartupMessages({ library(cosmosR); library(dorothea); library(igraph) })

data("meta_network", package = "cosmosR")
meta <- meta_network_cleanup(meta_network)
data(list = "dorothea_hs", package = "dorothea")
hc <- dorothea_hs[dorothea_hs$confidence %in% c("A", "B", "C"), ]
tfs <- unique(hc$tf)

g <- graph_from_data_frame(meta[, c("source", "target", "interaction")], directed = TRUE)
metab_nodes <- grep("^Metab__HMDB", V(g)$name, value = TRUE)
tf_nodes <- intersect(tfs, V(g)$name)
cat(sprintf("TFs in meta-network: %d | metabolite nodes: %d\n", length(tf_nodes), length(metab_nodes)))

# For a sample of TFs, find the nearest metabolite within 4 hops.
set.seed(1)
cand <- list()
for (tf in head(tf_nodes[order(-degree(g, tf_nodes, mode = "out"))], 40)) {
    d <- distances(g, v = tf, to = metab_nodes, mode = "out")
    reachable <- metab_nodes[is.finite(d[1, ]) & d[1, ] >= 1 & d[1, ] <= 4]
    if (length(reachable)) {
        m <- reachable[which.min(d[1, reachable])]
        sp <- shortest_paths(g, from = tf, to = m, mode = "out", output = "epath")
        epath <- sp$epath[[1]]
        signs <- E(g)$interaction[epath]
        cand[[length(cand) + 1]] <- data.frame(
            tf = tf, metab = m, len = length(epath),
            sign_product = prod(signs),
            n_targets = sum(hc$tf == tf),
            path = paste(names(unlist(sp$vpath)), collapse = " -> "),
            stringsAsFactors = FALSE)
    }
}
res <- do.call(rbind, cand)
res <- res[order(res$len, -res$n_targets), ]
cat("\nTop candidate TF -> metabolite paths:\n")
print(head(res[, c("tf", "metab", "len", "sign_product", "n_targets")], 8))
cat("\nExample path:\n", res$path[1], "\n")
