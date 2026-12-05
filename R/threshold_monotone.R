
threshold_monotone <- function(est.cutoff, tau){
  stopifnot(is.matrix(est.cutoff), is.numeric(est.cutoff),
            is.numeric(tau), length(tau) > 0L, ncol(est.cutoff) == length(tau),
            all(is.finite(tau)), !anyDuplicated(tau),
            all(is.finite(est.cutoff)))
  if(nrow(est.cutoff) == 0L || ncol(est.cutoff) == 1L) return(est.cutoff)
  
  ord <- order(tau)
  tau <- tau[ord]
  cutoff <- est.cutoff[, ord, drop = FALSE]
  nr <- nrow(cutoff)
  nc <- ncol(cutoff)
  anchor <- which.min(abs(tau - 0.5))
  keep <- matrix(FALSE, nr, nc)
  keep[, anchor] <- TRUE
  
  current <- cutoff[, anchor]
  if(anchor > 1L){
    for(k in seq.int(anchor - 1L, 1L)){
      selected <- cutoff[, k] <= current
      keep[, k] <- selected
      current[selected] <- cutoff[selected, k]
    }
  }
  
  current <- cutoff[, anchor]
  if(anchor < nc){
    for(k in seq.int(anchor + 1L, nc)){
      selected <- cutoff[, k] >= current
      keep[, k] <- selected
      current[selected] <- cutoff[selected, k]
    }
  }
  
  out <- matrix(0, nr, nc, dimnames = dimnames(cutoff))
  left <- integer(nr)
  for(k in seq_len(nc)){
    left[keep[, k]] <- k
    out[, k] <- left
  }
  
  right <- rep.int(nc + 1L, nr)
  rows <- seq_len(nr)
  for(k in seq.int(nc, 1L)){
    right[keep[, k]] <- k
    lo <- out[, k]
    hi <- right
    lo[lo == 0L] <- hi[lo == 0L]
    hi[hi > nc] <- lo[hi > nc]
    between <- lo != hi
    weight <- numeric(nr)
    weight[between] <- (tau[k] - tau[lo[between]]) /
      (tau[hi[between]] - tau[lo[between]])
    out[, k] <- (1 - weight) * cutoff[cbind(rows, lo)] +
      weight * cutoff[cbind(rows, hi)]
  }
  return(out[, order(ord), drop = FALSE])
}