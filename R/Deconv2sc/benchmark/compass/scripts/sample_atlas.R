# Stratified sampling of real atlas cells, optionally tilted toward a bulk sample.
#   strata:  n_k = cell counts per state (from proportions p, largest-remainder
#            rounding to N).
#   rule:    within a state, if n_k <= N_k draw n_k cells without replacement
#            (weighted: Efraimidis-Spirakis keys u^(1/w)); if n_k > N_k take
#            every cell once, then draw the remaining n_k - N_k with replacement
#            in proportion to w.
#   weights: entropy balancing (Hainmueller 2012), w_i ∝ exp(lambda . z_i): the
#            weights closest to uniform (KL) such that the p-weighted mean of the
#            standardised constraint genes z hits a target; solved through its
#            convex dual with a ridge penalty gamma on lambda (approximate
#            balancing, so weights stay bounded when the target is not exactly
#            reachable). lambda is shared across states; weights normalise
#            within each state, so state totals stay p_k.
round_to_n <- function(p, N) { x <- p / sum(p) * N; k <- floor(x); r <- N - sum(k)
  if (r > 0) { o <- order(x - k, decreasing = TRUE)[seq_len(r)]; k[o] <- k[o] + 1 }; setNames(as.integer(k), names(p)) }
draw_state <- function(cells, w, n) {
  if (n <= 0) return(character()); N <- length(cells); if (is.null(w)) w <- rep(1, N)
  if (n <= N) { key <- runif(N)^(1 / w); return(cells[order(key, decreasing = TRUE)[seq_len(n)]]) }
  c(cells, cells[sample.int(N, n - N, replace = TRUE, prob = w)])
}
sample_atlas <- function(atlas, p, N, w = NULL) {     # atlas: data.frame(cell, state); w: named weights or NULL
  p <- p[names(p) %in% atlas$state & p > 0]; nk <- round_to_n(p, N)
  unlist(lapply(names(nk), function(s) { cs <- atlas$cell[atlas$state == s]
    draw_state(cs, if (is.null(w)) NULL else w[cs], nk[[s]]) }), use.names = FALSE)
}
entropy_balance <- function(Z, state, p, target, gamma = 1) {   # Z: cells x genes (standardised); target: genes
  S <- split(seq_len(nrow(Z)), state)[names(p)]
  f <- function(l) { a <- as.vector(Z %*% l)
    sum(p * vapply(S, function(ix) { m <- max(a[ix]); m + log(mean(exp(a[ix] - m))) }, 0)) - sum(l * target) + gamma / 2 * sum(l^2) }
  g <- function(l) { a <- as.vector(Z %*% l); gr <- -target + gamma * l
    for (k in names(S)) { ix <- S[[k]]; e <- exp(a[ix] - max(a[ix])); gr <- gr + p[[k]] * colSums(Z[ix, , drop = FALSE] * (e / sum(e))) }; gr }
  o <- optim(rep(0, ncol(Z)), f, g, method = "BFGS", control = list(maxit = 500))
  a <- as.vector(Z %*% o$par); w <- numeric(nrow(Z))
  for (k in names(S)) { ix <- S[[k]]; e <- exp(a[ix] - max(a[ix])); w[ix] <- e / mean(e) }
  achieved <- Reduce(`+`, lapply(names(S), function(k) p[[k]] * colSums(Z[S[[k]], , drop = FALSE] * w[S[[k]]]) / length(S[[k]])))
  list(w = w, lambda = o$par, converged = o$convergence == 0,
       ess = vapply(S, function(ix) sum(w[ix])^2 / sum(w[ix]^2) / length(ix), 0),   # per-state ESS as a share of N_k
       fit_r = cor(achieved, target), fit_rmse = sqrt(mean((achieved - target)^2)), target_rmse = sqrt(mean(target^2)))
}
