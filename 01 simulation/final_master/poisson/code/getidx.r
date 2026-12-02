library(Rcpp)
sourceCpp("getIdxRcpp.cpp")
idx_IBOSS <- function(k, Z, d=ncol(Z)) {
    r <- as.integer(k / d / 2)
    idx <- getIdx_cpp(r, Z[,1])
    for(j in 2:d) {
        tmp <- getIdxR_cpp(r, Z[,j], idx)
        idx <- c(idx, tmp)
    }
    idx
}
