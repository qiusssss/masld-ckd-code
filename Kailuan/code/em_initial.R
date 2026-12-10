# Homogeneous CTMC warm start. Use unambiguous visit states and exact deaths.
# The final msm likelihood also uses the partially observed renal states.
em_observed_intervals <- function(panel, nstates) {
  visits <- data.table::as.data.table(panel)[state %in% seq_len(nstates),
    .(patientid, time_years, state, obstype)]
  data.table::setorder(visits, patientid, time_years)
  visits[, c("from", "gap") := list(data.table::shift(state),
    time_years - data.table::shift(time_years)), by = patientid]
  intervals <- visits[!is.na(from), .(weight = .N),
    by = .(from, to = state, gap, exact = obstype == 3L)]
  if (!nrow(intervals) || any(!is.finite(intervals$gap) | intervals$gap < 0))
    stop("EM initialization requires ordered within-person intervals.")
  intervals
}

# Uniformization computes the Markov bridge integrals without differentiating
# the likelihood. Each reward matrix represents either one sojourn or one jump.
em_bridge_update <- function(q, intervals) {
  n <- nrow(q)
  diag(q) <- 0
  edges <- which(q > 0, arr.ind = TRUE)
  active <- sort(unique(edges[, 1]))
  jump <- q
  diag(q) <- -rowSums(jump)
  rate <- max(-diag(q))
  kernel <- diag(n) + q / rate
  # For high exit rates use the block matrix exponential instead of a long series.
  max_order <- max(n + 3L, stats::qpois(1 - 1e-14, max(intervals$gap) * rate) + n)
  extended <- function(m) cbind(m, m %*% jump)
  cells <- cbind(intervals$from, intervals$to + n * as.integer(intervals$exact))
  if (max_order <= 256L) {
    # Coefficients of exp(Qt) and integral exp(Qs) Eij exp(Q(t-s)) ds.
    powers <- vector("list", max_order + 1L)
    powers[[1L]] <- diag(n)
    for (k in seq_len(max_order)) powers[[k + 1L]] <- powers[[k]] %*% kernel
    gaps <- unique(intervals$gap)
    gap_index <- match(intervals$gap, gaps)
    mass <- vapply(0:max_order, function(k) stats::dpois(k, rate * gaps), numeric(length(gaps)))
    dim(mass) <- c(length(gaps), max_order + 1L)
    # Multiply gap-by-order weights by order-by-endpoint coefficients.
    at_observations <- function(matrices) {
      coefficients <- vapply(matrices, as.vector, numeric(2L*n*n))
      values <- coefficients %*% t(mass)
      values[cbind(cells[,1] + n*(cells[,2]-1L), gap_index)]
    }
    probability <- at_observations(lapply(powers, extended))
    reward_integral <- function(i, j) {
      derivative <- matrix(0, n, n)
      terms <- vector("list", length(powers))
      terms[[1L]] <- extended(derivative)
      for (k in seq_len(max_order)) {
        derivative <- derivative %*% kernel
        derivative[,j] <- derivative[,j] + powers[[k]][,i] / rate
        terms[[k + 1L]] <- extended(derivative)
      }
      at_observations(terms)
    }
    endpoint_term <- function(i, j) {
      values <- lapply(powers, function(p) {
        m <- matrix(0, n, 2L*n)
        m[,n+j] <- p[,i]
        m
      })
      at_observations(values)
    }
  } else {
    # A large exit rate can make a Poisson expansion expensive.
    gaps <- unique(intervals$gap)
    ix <- match(intervals$gap, gaps)
    pick <- function(mats) {
      m <- vapply(mats, as.vector, numeric(2L*n*n))
      m[cbind(cells[,1] + n*(cells[,2]-1L), ix)]
    }
    p <- lapply(gaps, function(t) expm::expm(q*t))
    probability <- pick(lapply(p, extended))
    reward_integral <- function(i,j) {
      e <- matrix(0,n,n)
      e[i,j] <- 1
      block <- rbind(cbind(q,e),cbind(0*q,q))
      pick(lapply(gaps, function(t) extended(expm::expm(block*t)[seq_len(n), n+seq_len(n)])))
    }
    endpoint_term <- function(i,j) pick(lapply(p, function(x) {
      m <- matrix(0,n,2L*n)
      m[,n+j] <- x[,i]
      m
    }))
  }
  if (any(!is.finite(probability) | probability <= 0))
    stop("EM warm start: an observed interval has zero or invalid likelihood.")
  weight <- intervals$weight / probability
  dwell <- numeric(n)
  for (i in active) dwell[i] <- sum(weight * reward_integral(i,i))
  updated <- jump
  for (k in seq_len(nrow(edges))) {
    i <- edges[k,1]
    j <- edges[k,2]
    contribution <- reward_integral(i,j)
    if (any(intervals$exact & intervals$to == j))
      contribution <- contribution + endpoint_term(i,j)
    if (dwell[i] > 0) updated[i,j] <- jump[i,j] * sum(weight * contribution) / dwell[i]
  }
  # Keep every allowed path available to the subsequent log-intensity optimizer.
  updated[edges] <- pmax(updated[edges], 1e-8)
  list(q = updated, loglik = sum(intervals$weight * log(probability)))
}

em_start_for_panel <- function(panel, qmatrix, directory) {
  intervals <- em_observed_intervals(panel, nrow(qmatrix))
  data.table::setorder(intervals, from, to, exact, gap)
  mask <- qmatrix > 0 & row(qmatrix) != col(qmatrix)
  recipe <- lapply(list(em_observed_intervals, em_bridge_update, em_start_for_panel),
    function(f) paste(deparse(body(f), width.cutoff = 500L), collapse = "\n"))
  key <- object_md5(list("ctmc_bridge_em5_v1", intervals, mask, recipe))
  path <- file.path(directory, paste0("em_", key, ".rds"))
  if (file.exists(path)) return(readRDS(path))
  q <- 0 * qmatrix
  q[mask] <- 0.05
  history <- numeric(5L)
  for (iteration in seq_along(history)) {
    step <- em_bridge_update(q, intervals)
    history[iteration] <- step$loglik
    q <- step$q
  }
  if (any(!is.finite(q[mask])) || any(diff(history) < -1e-7 * pmax(1, abs(head(history,-1L)))))
    stop("Unexpected EM likelihood decrease or invalid initial rate.")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  save_rds_atomic(q, path)
  q
}
