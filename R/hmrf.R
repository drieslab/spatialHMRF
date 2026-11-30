#' @title Spatial domains with a hidden Markov random field
#' @name hmrf
#' @description
#' Fits the hidden Markov random field (HMRF) model of Zhu et al. (2018), as
#' in the \pkg{smfishHmrf} package: each cell's values follow a multivariate
#' Gaussian per domain, and a Potts prior of strength `beta` favours domains
#' shared with spatial neighbours. Fitted by expectation-maximization with
#' iterated conditional modes (ICM) over the colour classes of the network,
#' from a k-means start. Each colour class is an independent set, so its ICM
#' update and the neighbour counts are sparse matrix products; the results
#' equal \pkg{smfishHmrf}'s on the same inputs.
#'
#' **If you use it, please cite the original paper** (see References).
#' @param y cells x features numeric matrix, cell IDs as row names (e.g. the
#'   scaled expression of spatial genes)
#' @param network spatial network: a `data.frame` with columns `from` and `to`
#'   (cell IDs), each pair listed once
#' @param k integer, number of domains
#' @param beta numeric, strength of the spatial prior (0: no prior)
#' @param zscore `"cell"` (default, as Giotto's `initHMRF_V2()`): z-score
#'   each cell across the features; `"feature"`: z-score each feature across
#'   the cells (for a few features on different scales, such as module
#'   scores, where `"cell"` leaves the covariances singular); `"none"`: use
#'   `y` as given
#' @param init optional start from [hmrf_init()], e.g. to reuse one start for
#'   several `beta`; computed from `y` when `NULL`
#' @param blocks optional colour classes from [hmrf_blocks()]; computed from
#'   `network` when `NULL`
#' @param nstart,seed,subsample k-means starts, seed and subsample size (used
#'   when `init` is `NULL`, see [hmrf_init()])
#' @param maxit integer, maximum EM iterations
#' @param err numeric, relative change of means and covariances at which EM
#'   stops
#' @param label_tol numeric, share of cells changing domain at which EM stops
#'   (labels can flip between two states without the parameters converging);
#'   0 stops on `err` or `maxit` only, as \pkg{smfishHmrf}
#' @param n_icm integer, ICM sweeps per EM iteration
#' @param damp_tolerance,damp_factor see [hmrf_init()]
#' @returns A list: `class` (integer domain per cell), `prob` (cells x k
#'   posterior probabilities), `mu` (features x k), `sigma` (features x
#'   features x k), `likelihood`, `iterations`, `init` and `blocks`.
#' @references Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of
#'   spatially associated subpopulations by combining scRNAseq and sequential
#'   fluorescence in situ hybridization data. *Nature Biotechnology* 36,
#'   1183–1190 (2018). \doi{10.1038/nbt.4260}
#' @examples
#' set.seed(1)
#' xy <- matrix(runif(400), ncol = 2) * 10
#' dom <- 1L + (xy[, 1] > 5)
#' y <- matrix(rnorm(200 * 4), 200) + c(-1.5, 1.5)[dom]
#' rownames(y) <- paste0("c", 1:200)
#' nn <- function(xy, k) {
#'     d <- as.matrix(stats::dist(xy)); diag(d) <- Inf
#'     t(apply(d, 1, order))[, seq_len(k)]
#' }
#' knn <- nn(xy, 5)
#' e <- unique(t(apply(cbind(rep(1:200, 5), as.vector(knn)), 1, sort)))
#' net <- data.frame(from = rownames(y)[e[, 1]], to = rownames(y)[e[, 2]])
#' fit <- hmrf(y, net, k = 2, beta = 2, zscore = "none", nstart = 10)
#' table(fit$class, dom)
#' @md
#' @export
hmrf <- function(y, network, k, beta = 2, zscore = c("cell", "feature", "none"),
    init = NULL, blocks = NULL, nstart = 200L, seed = 100L,
    subsample = 20000L, maxit = 50L,
    err = 1e-7, label_tol = 1e-4, n_icm = 10L, damp_tolerance = 1e-5,
    damp_factor = 1.05) {
    zscore <- match.arg(zscore)
    if (is.null(rownames(y))) {
        stop("[hmrf] `y` needs cell IDs as row names", call. = FALSE)
    }
    stopifnot(k >= 2, beta >= 0, maxit >= 1, n_icm >= 1, label_tol >= 0)
    y <- as.matrix(y)
    if (identical(zscore, "cell")) y <- t(scale(t(y)))
    if (identical(zscore, "feature")) y <- scale(y)
    y[!is.finite(y)] <- 0
    adj <- hmrf_adjacency(network, rownames(y))
    if (is.null(blocks)) blocks <- hmrf_blocks(adj)
    if (is.null(init)) {
        init <- hmrf_init(y, k, nstart = nstart, seed = seed,
            subsample = subsample, damp_tolerance = damp_tolerance,
            damp_factor = damp_factor)
    }
    fit <- .hmrf_fit(y, adj, blocks, init, k = as.integer(k), beta = beta,
        maxit = maxit, err = err, label_tol = label_tol, n_icm = n_icm)
    rownames(fit$prob) <- rownames(y)
    c(fit, list(init = init, blocks = blocks))
}

#' @title Network helpers
#' @name hmrf_adjacency
#' @description `hmrf_adjacency()` turns an edge list of cell IDs into a
#'   symmetric sparse matrix of neighbour counts (self edges dropped);
#'   `hmrf_blocks()` colours it with igraph's DSatur heuristic and returns the
#'   colour classes, which are independent sets.
#' @param network `data.frame` with columns `from` and `to` (cell IDs)
#' @param ids cell IDs, the row order of `y`
#' @param adj a matrix from `hmrf_adjacency()`
#' @returns `hmrf_adjacency()`: a sparse `n x n` matrix. `hmrf_blocks()`: a
#'   list of integer vectors (row positions) partitioning the cells.
#' @export
hmrf_adjacency <- function(network, ids) {
    i <- match(as.character(network$from), ids)
    j <- match(as.character(network$to), ids)
    keep <- !is.na(i) & !is.na(j) & i != j
    i <- i[keep]
    j <- j[keep]
    n <- length(ids)
    Matrix::sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(n, n))
}

#' @rdname hmrf_adjacency
#' @export
hmrf_blocks <- function(adj) {
    g <- igraph::graph_from_adjacency_matrix(adj > 0, mode = "undirected",
        diag = FALSE)
    col <- igraph::greedy_vertex_coloring(g, heuristic = "dsatur")
    lapply(sort(unique(col)), function(cl) which(col == cl))
}

#' @title HMRF start
#' @name hmrf_init
#' @description k-means start, per-domain covariances and damping, as in
#'   \pkg{smfishHmrf}: a domain whose covariance determinant is below
#'   `damp_tolerance` gets the smallest diagonal term (searched in steps of
#'   `damp_factor` from 1e-4) that brings it above. With more than
#'   `subsample` cells, the `nstart` restarts run on a random `subsample` of
#'   cells, k-means on all cells refines the 10 best, and the best refined
#'   solution is kept, so the cost of the restarts does not grow with the
#'   number of cells (\pkg{smfishHmrf} runs them on all cells).
#' @param y cells x features matrix (already z-scored if wanted)
#' @param k integer, number of domains
#' @param nstart integer, k-means starts (\pkg{smfishHmrf}: 1000)
#' @param seed integer, seed (0 or negative leaves the RNG alone)
#' @param subsample integer, number of cells for the restarts; `Inf` uses all
#'   cells
#' @param damp_tolerance,damp_factor damping search settings
#' @returns A list with `mu` (features x k), `sigma` (features x features x
#'   k) and `damp` (length k).
#' @export
hmrf_init <- function(y, k, nstart = 200L, seed = 100L, subsample = 20000L,
    damp_tolerance = 1e-5, damp_factor = 1.05) {
    stopifnot(subsample >= k)
    if (seed > 0) set.seed(seed)
    if (nrow(y) > subsample) {
        sub <- y[sort(sample.int(nrow(y), subsample)), , drop = FALSE]
        fits <- lapply(seq_len(nstart), function(i) {
            stats::kmeans(sub, k, iter.max = 100)
        })
        wss <- vapply(fits, `[[`, numeric(1), "tot.withinss")
        best <- order(wss)[seq_len(min(10L, nstart))]
        full <- lapply(best, function(i) {
            stats::kmeans(y, fits[[i]]$centers, iter.max = 100)
        })
        kk <- full[[which.min(vapply(full, `[[`, numeric(1), "tot.withinss"))]]
    } else {
        kk <- stats::kmeans(y, k, nstart = nstart, iter.max = 100)
    }
    m <- ncol(y)
    sigma <- array(0, c(m, m, k))
    damp <- numeric(k)
    for (j in seq_len(k)) {
        sj <- stats::cov(y[kk$cluster == j, , drop = FALSE])
        sj[!is.finite(sj)] <- 0  # one-cell cluster
        sigma[, , j] <- sj
        d <- .hmrf_damp(sigma[, , j], damp_factor, damp_tolerance)
        damp[j] <- if (is.null(d)) 0 else d
    }
    list(mu = t(kk$centers), sigma = sigma, damp = damp)
}

.hmrf_damp <- function(sigma, factor, cutoff, start = 1e-4) {
    # det() on the log scale: it under- or overflows with many features
    ld <- function(x) as.numeric(determinant(x, logarithm = TRUE)$modulus)
    lc <- log(cutoff)
    if (ld(sigma) >= lc) return(NULL)
    eye <- diag(nrow(sigma))
    damp <- start
    if (ld(sigma + eye * damp) < lc) {
        repeat {
            damp <- damp * factor
            if (ld(sigma + eye * damp) > lc) break
        }
    } else {
        repeat {
            damp <- damp / factor
            if (ld(sigma + eye * damp) < lc) {
                damp <- damp * factor
                break
            }
        }
    }
    damp
}

# Gaussian log densities of every cell under every domain. Kept on the log
# scale: with many features every density underflows exp().
.hmrf_logdensity <- function(y, mu, sigma, damp) {
    n <- nrow(y)
    m <- ncol(y)
    k <- ncol(mu)
    logden <- matrix(0, n, k)
    yt <- t(y)
    for (j in seq_len(k)) {
        r <- .hmrf_chol(sigma[, , j], damp[j])
        z <- backsolve(r, yt - mu[, j], transpose = TRUE)
        logden[, j] <- -0.5 * colSums(z * z) -
            ((m / 2) * log(2 * pi) + sum(log(diag(r))))
    }
    logden
}

# row-wise exp(x) / rowSums(exp(x)), computed without overflow
.hmrf_softmax <- function(x) {
    p <- exp(x - x[cbind(seq_len(nrow(x)), max.col(x, "first"))])
    p / rowSums(p)
}

# Cholesky factor of sigma + damp * I. A domain's covariance can lose
# positive definiteness during EM (a small or flat domain); the damping then
# grows tenfold until the factor exists.
.hmrf_chol <- function(sigma, damp) {
    eye <- diag(nrow(sigma))
    r <- tryCatch(chol(sigma + eye * damp), error = function(e) NULL)
    if (!is.null(r)) return(r)
    d <- max(damp, 1e-6 * max(mean(abs(diag(sigma))), 1e-12))
    repeat {
        r <- tryCatch(chol(sigma + eye * d), error = function(e) NULL)
        if (!is.null(r)) return(r)
        d <- d * 10
    }
}

.hmrf_onehot <- function(cl, k) {
    z <- matrix(0, length(cl), k)
    z[cbind(seq_along(cl), cl)] <- 1
    z
}

.hmrf_relerr <- function(a, b) max(abs(a - b)) / (1 + max(abs(a), abs(b)))

.hmrf_fit <- function(y, adj, blocks, init, k, beta, maxit, err, n_icm,
    label_tol = 0) {
    mu <- init$mu
    sigma <- init$sigma
    damp <- init$damp
    z <- .hmrf_onehot(max.col(.hmrf_logdensity(y, mu, sigma, damp)), k)
    it <- 0L
    cl_old <- max.col(z, "first")
    # the blocks' rows of the adjacency do not change: subset them once
    adj_b <- lapply(blocks, function(b) adj[b, , drop = FALSE])
    repeat {
        it <- it + 1L
        mu_old <- mu
        sigma_old <- sigma
        logden <- .hmrf_logdensity(y, mu, sigma, damp)
        logden_b <- lapply(blocks, function(b) logden[b, , drop = FALSE])
        for (s in seq_len(n_icm)) {
            for (i in seq_along(blocks)) {
                ni <- as.matrix(adj_b[[i]] %*% z)
                cl <- max.col(logden_b[[i]] + beta * ni,
                    ties.method = "first")
                z[blocks[[i]], ] <- .hmrf_onehot(cl, k)
            }
        }
        nij <- as.matrix(adj %*% z)
        lp <- logden + beta * nij
        prob <- .hmrf_softmax(lp)
        w <- colSums(prob)
        mu_new <- crossprod(y, prob) %*% diag(1 / w, k)
        for (j in which(w > 1e-8)) {  # an emptied domain keeps its estimates
            mu[, j] <- mu_new[, j]
            sigma[, , j] <- crossprod(y * sqrt(prob[, j])) / w[j] -
                tcrossprod(mu[, j])
        }
        cl <- max.col(prob, "first")
        flipped <- mean(cl != cl_old)
        cl_old <- cl
        if ((.hmrf_relerr(mu_old, mu) < err &&
            .hmrf_relerr(sigma_old, sigma) < err) || flipped < label_tol ||
            it > maxit) break
    }
    # log(rowSums(exp(lp) * t_prob)), summed over cells
    t_prob <- colMeans(prob)
    lt <- sweep(lp, 2L, log(t_prob), "+")
    mx <- lt[cbind(seq_len(nrow(lt)), max.col(lt, "first"))]
    list(class = max.col(prob, "first"), prob = prob, mu = mu, sigma = sigma,
        likelihood = sum(mx + log(rowSums(exp(lt - mx)))), iterations = it)
}
