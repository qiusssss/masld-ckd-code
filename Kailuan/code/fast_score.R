# Exact gradient of msm's -2 log-likelihood for the five-state models of this project.
#
# msm differentiates one matrix exponential per observation and per parameter. Here the same
# derivative is obtained from one Frechet derivative per distinct interval: for p = u' exp(A) w,
# dp = trace(L(A, w u') dA), where L is the Frechet derivative of the exponential (Higham 2008, ch. 10).
# All quantities are non-negative sums (A is shifted to be non-negative), so nothing is lost by
# cancellation. Only the gradient is replaced: the model and the likelihood value stay msm's, and
# every accepted fit is audited against numerical differentiation of msm's own likelihood.
# Cut points and partially observed renal states are handled by forward-backward sums. Any other model uses msm's code.

fast_score_cache <- new.env(parent = emptyenv())
fast_score_paths <- c("1-2","1-3","1-4","1-5","2-1","2-3","2-4","2-5","3-4","3-5")

# Non-zero cells of exp(A): rows 1 and 2 reach everything, 3 reaches 3-5, 4 and 5 are absorbing.
fast_score_cells <- rbind(cbind(1L,1:5), cbind(2L,1:5), cbind(3L,3:5), c(4L,4L), c(5L,5L))

fast_score_plan <- function(msmdata, qmodel, cmodel) {
  mf <- msmdata$mf
  state <- mf[["(state)"]]; time <- mf[["(time)"]]; type <- mf[["(obstype)"]]; mm <- msmdata$mm.cov
  subject_weight <- msmdata$subject.weights
  old <- fast_score_cache$plan
  if (!is.null(old) && identical(old$id$state, state) && identical(old$id$time, time) &&
      identical(old$id$mm, mm) && identical(old$id$w, subject_weight) &&
      identical(old$id$imatrix, qmodel$imatrix) && identical(old$id$type, type)) return(old)
  id <- list(state = state, time = time, mm = mm, w = subject_weight, imatrix = qmodel$imatrix, type = type)
  bad <- function() { fast_score_cache$plan <- list(id = id, ok = FALSE); fast_score_cache$plan }
  if (is.matrix(state) || qmodel$nstates != 5L) return(bad())
  im <- t(qmodel$imatrix)
  from <- col(im)[im == 1]; to <- row(im)[im == 1]
  if (!all(paste(from, to, sep = "-") %in% fast_score_paths)) return(bad())
  subject <- match(mf[["(subject)"]], unique(mf[["(subject)"]]))
  n <- length(state)
  if (is.unsorted(subject) || !all(type %in% c(1L, 3L)) || any(type == 3L & state != 5L)) return(bad())
  state <- as.integer(state)
  set <- state > 5L
  sets <- cmodel$states_list
  if (any(set) && !all(as.character(unique(state[set])) %in% names(sets))) return(bad())
  first <- c(TRUE, subject[-1L] != subject[-n]); last <- c(first[-1L], TRUE)
  if (any(set & first)) return(bad())
  # A unit runs from one exact state to the next, or to the end of follow-up, through K - 1 partially
  # observed rows (cut points, renal state unknown).
  index <- seq_len(n)
  exact_before <- c(0L, cummax(ifelse(set, 0L, index))[-n])
  ends <- which(!first & (!set | last))
  start <- exact_before[ends]
  K <- ends - start
  w <- if (is.null(subject_weight)) rep(1, length(ends)) else as.numeric(subject_weight)[subject[ends]]
  keep <- state[start] %in% 1:3                          # nothing happens after CKD or death
  ends <- ends[keep]; start <- start[keep]; K <- K[keep]; w <- w[keep]
  key <- data.table::as.data.table(mm)
  data.table::setnames(key, paste0("v", seq_along(key)))
  row_id <- key[, .GRP, by = c(names(key))]
  cov_id <- row_id[key, on = names(key), x.GRP]
  mm_unique <- as.matrix(row_id[, names(key), with = FALSE])
  lag <- c(0, diff(time))
  units <- lapply(sort(unique(K)), function(k) {
    z <- which(K == k)
    x <- data.table::data.table(from = state[start[z]], to = state[ends[z]], type = as.integer(type[ends[z]]), w = w[z])
    for (m in seq_len(k)) {
      data.table::set(x, j = paste0("c", m), value = cov_id[start[z] + m - 1L])
      data.table::set(x, j = paste0("l", m), value = lag[start[z] + m])
      if (m < k) data.table::set(x, j = paste0("mid", m), value = state[start[z] + m])
    }
    x[, .(w = sum(w)), by = c(setdiff(names(x), "w"))]
  })
  names(units) <- sort(unique(K))
  indicator <- function(code) { z <- numeric(5); z[sets[[as.character(code)]]] <- 1; z }
  codes <- sort(unique(state[set]))
  masks <- if (length(codes)) t(vapply(codes, indicator, numeric(5))) else matrix(0, 0, 5)
  fast_score_cache$plan <- list(id = id, ok = TRUE, units = units, mm = mm_unique, codes = codes, masks = masks,
    column = match(paste(from, to, sep = "-"), fast_score_paths))
  fast_score_cache$plan
}

# exp(Q t), and with w and u the Frechet derivative L(Q t, w u') in columns 1-3 (all that q needs).
# q: matrix n x 10 in the order of fast_score_paths.
fast_score_expm <- function(q, lag, w = NULL, u = NULL, theta = 0.25, order = 11L) {
  n <- length(lag)
  a <- q * lag
  exits <- list(a[,1]+a[,2]+a[,3]+a[,4], a[,5]+a[,6]+a[,7]+a[,8], a[,9]+a[,10])
  size <- pmax(exits[[1]], exits[[2]], exits[[3]])
  squarings <- pmax(0L, as.integer(ceiling(log2(pmax(size, 1e-300) / theta))))
  X <- matrix(0, n, 15L); L <- if (!is.null(w)) array(0, c(n, 5L, 3L))
  cell <- matrix(0L, 5, 5); cell[fast_score_cells] <- seq_len(15L)
  B_of <- c("1-1","1-2","1-3","1-4","1-5","2-1","2-2","2-3","2-4","2-5","3-3","3-4","3-5","4-4","5-5")
  groups <- split(seq_len(n), squarings)
  for (g in names(groups)) {
    s <- as.integer(g); all <- groups[[g]]
    for (z in split(all, ceiling(seq_along(all) / 4096L))) {
      f <- 2^-s
      mu <- size[z] * f
      off <- function(k) a[z, k] * f
      b <- list(mu - exits[[1]][z]*f, off(1), off(2), off(3), off(4), off(5), mu - exits[[2]][z]*f, off(6), off(7), off(8),
                mu - exits[[3]][z]*f, off(9), off(10), mu, mu)
      names(b) <- B_of
      m <- function(i, j) b[[cell[i, j]]]
      # products used below: pairs (i,k)(k,j) of non-zero cells
      terms <- fast_score_terms
      mult <- function(x, y) lapply(terms, function(tt) { r <- x[[tt[[1]][1]]] * y[[tt[[1]][2]]]
        for (p in tt[-1]) r <- r + x[[p[1]]] * y[[p[2]]]; r })
      one <- rep(1, length(z)); zero <- numeric(length(z))
      tk <- list(one, zero, zero, zero, zero, zero, one, zero, zero, zero, one, zero, zero, one, one)
      sum_x <- tk
      deriv <- !is.null(w)
      if (deriv) {
        wz <- lapply(1:5, function(i) w[z, i]); uz <- lapply(1:3, function(j) u[z, j])
        dk <- rep(list(zero), 15L); sum_d <- dk               # (row, column 1..3) stored as row + 5*(column-1)
        left <- function(x) list(                              # x %*% w
          x[[1]]*wz[[1]]+x[[2]]*wz[[2]]+x[[3]]*wz[[3]]+x[[4]]*wz[[4]]+x[[5]]*wz[[5]],
          x[[6]]*wz[[1]]+x[[7]]*wz[[2]]+x[[8]]*wz[[3]]+x[[9]]*wz[[4]]+x[[10]]*wz[[5]],
          x[[11]]*wz[[3]]+x[[12]]*wz[[4]]+x[[13]]*wz[[5]], x[[14]]*wz[[4]], x[[15]]*wz[[5]])
        right <- function(d, x) {                              # d %*% x, columns 1-3
          r <- vector("list", 15L)
          for (i in 1:5) { d1 <- d[[i]]; d2 <- d[[i+5L]]; d3 <- d[[i+10L]]
            r[[i]] <- d1*x[[1]]+d2*x[[6]]; r[[i+5L]] <- d1*x[[2]]+d2*x[[7]]; r[[i+10L]] <- d1*x[[3]]+d2*x[[8]]+d3*x[[11]] }
          r }
        before <- function(x, d) {                             # x %*% d, columns 1-3
          r <- vector("list", 15L)
          for (j in 0:2) { o <- 5L*j
            r[[1L+o]] <- x[[1]]*d[[1L+o]]+x[[2]]*d[[2L+o]]+x[[3]]*d[[3L+o]]+x[[4]]*d[[4L+o]]+x[[5]]*d[[5L+o]]
            r[[2L+o]] <- x[[6]]*d[[1L+o]]+x[[7]]*d[[2L+o]]+x[[8]]*d[[3L+o]]+x[[9]]*d[[4L+o]]+x[[10]]*d[[5L+o]]
            r[[3L+o]] <- x[[11]]*d[[3L+o]]+x[[12]]*d[[4L+o]]+x[[13]]*d[[5L+o]]
            r[[4L+o]] <- x[[14]]*d[[4L+o]]; r[[5L+o]] <- x[[15]]*d[[5L+o]] }
          r }
      }
      for (k in seq_len(order)) {
        if (deriv) {
          v <- left(tk); dk <- right(dk, b)
          for (j in 0:2) for (i in 1:5) dk[[i+5L*j]] <- (dk[[i+5L*j]] + v[[i]]*uz[[j+1L]]*f) / k
          for (i in 1:15) sum_d[[i]] <- sum_d[[i]] + dk[[i]]
        }
        tk <- mult(tk, b)
        for (i in 1:15) { tk[[i]] <- tk[[i]] / k; sum_x[[i]] <- sum_x[[i]] + tk[[i]] }
      }
      e <- exp(-mu)
      sum_x <- lapply(sum_x, `*`, e)
      if (deriv) sum_d <- lapply(sum_d, `*`, e)
      for (k in seq_len(s)) {
        if (deriv) { p1 <- before(sum_x, sum_d); p2 <- right(sum_d, sum_x)
          for (i in 1:15) sum_d[[i]] <- p1[[i]] + p2[[i]] }
        sum_x <- mult(sum_x, sum_x)
      }
      X[z, ] <- do.call(cbind, sum_x)
      if (deriv) L[z, , ] <- do.call(cbind, sum_d)
    }
  }
  list(X = X, L = L)
}
fast_score_terms <- local({
  cell <- matrix(0L, 5, 5); cell[fast_score_cells] <- seq_len(15L)
  lapply(seq_len(15L), function(r) { i <- fast_score_cells[r,1]; j <- fast_score_cells[r,2]
    Filter(Negate(is.null), lapply(1:5, function(k) if (cell[i,k] && cell[k,j]) c(cell[i,k], cell[k,j]))) })
})

fast_score_full <- function(x, rowvec) {                        # rowvec (n x 5) times exp matrix cells (n x 15)
  cbind(rowvec[,1]*x[,1]+rowvec[,2]*x[,6], rowvec[,1]*x[,2]+rowvec[,2]*x[,7],
        rowvec[,1]*x[,3]+rowvec[,2]*x[,8]+rowvec[,3]*x[,11],
        rowvec[,1]*x[,4]+rowvec[,2]*x[,9]+rowvec[,3]*x[,12]+rowvec[,4]*x[,14],
        rowvec[,1]*x[,5]+rowvec[,2]*x[,10]+rowvec[,3]*x[,13]+rowvec[,5]*x[,15])
}
fast_score_col <- function(x, v) cbind(                         # exp matrix times column vector
  x[,1]*v[,1]+x[,2]*v[,2]+x[,3]*v[,3]+x[,4]*v[,4]+x[,5]*v[,5],
  x[,6]*v[,1]+x[,7]*v[,2]+x[,8]*v[,3]+x[,9]*v[,4]+x[,10]*v[,5],
  x[,11]*v[,3]+x[,12]*v[,4]+x[,13]*v[,5], x[,14]*v[,4], x[,15]*v[,5])

fast_score <- function(params, msmdata, qmodel, qcmodel, cmodel, hmodel, paramdata) {
  plan <- if (!isTRUE(hmodel$hidden)) fast_score_plan(msmdata, qmodel, cmodel) else list(ok = FALSE)
  if (!isTRUE(plan$ok)) return(field_msm_score(params, msmdata = msmdata, qmodel = qmodel, qcmodel = qcmodel,
    cmodel = cmodel, hmodel = hmodel, paramdata = paramdata))
  p <- paramdata
  pars <- p$allinits
  pars[p$optpars] <- params
  full <- msm:::msm.rep.constraints(pars, p, hmodel)
  labs <- names(full)
  np <- qmodel$npars
  beta <- rbind(full[labs == "qbase"], matrix(full[labs == "qcov"], ncol = np, byrow = TRUE))
  rate <- exp(plan$mm %*% beta)
  # A trial step with overflowing rates is left to msm's own code.
  if (any(!is.finite(rate)) || max(rate) > 1e5) return(field_msm_score(params, msmdata = msmdata, qmodel = qmodel,
    qcmodel = qcmodel, cmodel = cmodel, hmodel = hmodel, paramdata = paramdata))
  q_unique <- matrix(0, nrow(rate), 10L)
  q_unique[, plan$column] <- rate
  un <- plan$units
  total <- matrix(0, nrow(rate), 10L)                           # sum over units of weight * dlogp / dlog q
  add <- function(cov, g) {
    z <- rowsum(g, cov, reorder = FALSE)
    i <- as.integer(rownames(z))
    total[i, ] <<- total[i, ] + z
  }
  # Two parts of L(A, w u') give d p / d q for every allowed path.
  contrast <- function(q, lag, L) {
    from <- c(1L,1L,1L,1L,2L,2L,2L,2L,3L,3L); to <- c(2L,3L,4L,5L,1L,3L,4L,5L,4L,5L)
    matrix(vapply(1:10, function(k) q[, k] * lag * (L[, to[k], from[k]] - L[, from[k], from[k]]), numeric(length(lag))), length(lag), 10L)
  }
  target <- function(u, q) {                                    # column vector of the final observation
    n <- nrow(u)
    v <- matrix(0, n, 5L)
    exact <- u$type == 3L
    simple <- !exact & u$to <= 5L
    v[cbind(which(simple), u$to[simple])] <- 1
    if (any(exact)) v[exact, 1:3] <- q[exact, c(4L, 8L, 10L)]
    other <- which(u$to > 5L)
    if (length(other)) v[other, ] <- plan$masks[match(u$to[other], plan$codes), ]
    v
  }
  unit_row <- function(from) { z <- matrix(0, length(from), 5L); z[cbind(seq_along(from), from)] <- 1; z }
  death <- function(exact, q, reach, pr) {                      # exact death also depends directly on q_k5
    g <- matrix(0, length(pr), 10L)
    if (any(exact)) g[exact, c(4L, 8L, 10L)] <- q[exact, c(4L, 8L, 10L)] * reach[exact, 1:3] / pr[exact]
    g
  }
  for (k in names(un)) {
    K <- as.integer(k); x <- un[[k]]
    for (z in split(seq_len(nrow(x)), ceiling(seq_len(nrow(x)) / 65536))) {
      u <- x[z]
      q <- lapply(seq_len(K), function(m) q_unique[u[[paste0("c", m)]], , drop = FALSE])
      lag <- lapply(seq_len(K), function(m) u[[paste0("l", m)]])
      mask <- lapply(seq_len(K - 1L), function(m) plan$masks[match(u[[paste0("mid", m)]], plan$codes), , drop = FALSE])
      start <- unit_row(u$from); v <- target(u, q[[K]])
      if (K == 1L) {
        r <- fast_score_expm(q[[1L]], lag[[1L]], v, start[, 1:3, drop = FALSE])
        reach <- fast_score_full(r$X, start)
        pr <- rowSums(reach * v)
        add(u$c1, (contrast(q[[1L]], lag[[1L]], r$L) / pr + death(u$type == 3L, q[[1L]], reach, pr)) * u$w)
        next
      }
      X <- lapply(seq_len(K), function(m) fast_score_expm(q[[m]], lag[[m]])$X)
      fwd <- list(start)
      for (m in seq_len(K - 1L)) fwd[[m + 1L]] <- fast_score_full(X[[m]], fwd[[m]]) * mask[[m]]
      back <- vector("list", K); back[[K]] <- v
      for (m in rev(seq_len(K - 1L))) back[[m]] <- fast_score_col(X[[m + 1L]], back[[m + 1L]]) * mask[[m]]
      reach <- fast_score_full(X[[K]], fwd[[K]])
      pr <- rowSums(reach * v)
      for (m in seq_len(K)) {
        L <- fast_score_expm(q[[m]], lag[[m]], back[[m]], fwd[[m]][, 1:3, drop = FALSE])$L
        g <- contrast(q[[m]], lag[[m]], L) / pr
        if (m == K) g <- g + death(u$type == 3L, q[[K]], reach, pr)
        add(u[[paste0("c", m)]], g * u$w)
      }
    }
  }
  g <- -2 * crossprod(plan$mm, total[, plan$column, drop = FALSE])   # covariate x transition
  each <- numeric(length(full))
  each[labs == "qbase"] <- g[1L, ]
  if (nrow(g) > 1L) each[labs == "qcov"] <- as.vector(t(g[-1L, , drop = FALSE]))
  con <- p$constr
  free <- as.vector(rowsum(each * sign(con), abs(con))[as.character(abs(con)[!duplicated(abs(con))]), 1L])
  # One value per distinct parameter, in the order in which msm numbers them.
  distinct <- which(!duplicated(abs(con)))
  out <- numeric(length(pars)); out[distinct] <- free
  unname(out[p$optpars])
}
