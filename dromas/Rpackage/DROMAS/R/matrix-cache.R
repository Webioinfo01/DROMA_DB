# R/matrix-cache.R — process-level cache of the matrices dromas_load_matrix() reads
#
# A wide DROMAS table takes seconds to move into R: cmp_broad_mRNA with its
# 835 used columns is 34 million values and about 8 s, essentially all of it
# RSQLite building R vectors (SQLite itself steps the query in
# milliseconds). In the long-lived API process every advanced screen re-reads
# the same tables, so the default 17 x 12 selection spent more time loading
# than ranking. This cache keeps what was read so the second request with the
# same datasets does not pay again.
#
# Same contract as the package's other caches (.dromas_table_names_cache,
# .dromas_alias_cache, ...): keyed by the database file, which is read-only
# for the life of a connection, so an entry cannot go stale while the
# process lives and a rebuilt database is picked up by restarting the API.
# Off by default: a fresh R session, the tests and R CMD check always read
# through.

#' The memory limit of the cgroup this process runs in, in bytes
#'
#' Docker, systemd and Kubernetes all cap memory through a cgroup file;
#' `NA` when the process is not under one (a laptop, a plain R session), and
#' `Inf` when the group has no limit.
#' @keywords internal
#' @noRd
.dromas_cgroup_memory_limit_bytes <- function() {
  for (path in c("/sys/fs/cgroup/memory.max",                       # cgroup v2
                 "/sys/fs/cgroup/memory/memory.limit_in_bytes")) {  # v1
    if (file.exists(path)) {
      value <- suppressWarnings(trimws(readLines(path, warn = FALSE, n = 1L)))
      if (grepl("^[0-9]+$", value)) return(as.numeric(value))
      if (identical(value, "max")) return(Inf)
    }
  }
  NA_real_
}

#' The cache limit to use for a requested size under a cgroup limit
#'
#' The matrices of one default advanced screen are ~700 MB and an R screen
#' needs ~150 MB to work, so a container given less than that would be
#' OOM-killed by its own cache. The cache therefore never asks for more than
#' 60% of the cgroup limit. A requested `0` (off) is always honoured.
#' @param cgroup_limit_bytes Output of [.dromas_cgroup_memory_limit_bytes()].
#' @param requested_mb Limit asked for by the operator.
#' @return The limit in MB (a whole number once it was capped).
#' @keywords internal
#' @noRd
.dromas_matrix_cache_limit_mb <- function(cgroup_limit_bytes, requested_mb) {
  if (requested_mb <= 0 || is.na(cgroup_limit_bytes) ||
      !is.finite(cgroup_limit_bytes)) return(requested_mb)
  cap <- floor(0.6 * cgroup_limit_bytes / 1024^2)
  if (requested_mb > cap) cap else requested_mb
}

#' Turn on the matrix cache for a long-lived API process
#'
#' Reads `DROMAS_MATRIX_CACHE_MB` (default 800, `0` turns the cache off) and
#' caps it at 60% of the cgroup memory limit when there is one. Returns the
#' limit in use, so the caller can report a capped value.
#' @return The limit in MB.
#' @keywords internal
#' @noRd
.dromas_api_enable_matrix_cache <- function() {
  requested <- as.numeric(Sys.getenv("DROMAS_MATRIX_CACHE_MB", unset = "800"))
  limit <- .dromas_matrix_cache_limit_mb(.dromas_cgroup_memory_limit_bytes(), requested)
  .dromas_matrix_cache_enable(limit)
  list(requested = requested, limit = limit)
}

.dromas_matrix_store <- new.env(parent = emptyenv())
.dromas_matrix_cache_state <- new.env(parent = emptyenv())
.dromas_matrix_cache_state$limit_bytes <- 0L
.dromas_matrix_cache_state$order <- character(0)
.dromas_matrix_cache_state$bytes <- 0
.dromas_matrix_cache_state$hit <- 0L
.dromas_matrix_cache_state$miss <- 0L
.dromas_matrix_cache_state$evicted <- 0L

#' Turn the matrix cache on with a memory limit, or off
#'
#' @param limit_mb Ceiling in MB. `0` (the default) disables the cache.
#' @return Invisibly `NULL`.
#' @keywords internal
#' @noRd
.dromas_matrix_cache_enable <- function(limit_mb = 0) {
  stopifnot(length(limit_mb) == 1L, is.numeric(limit_mb), limit_mb >= 0)
  .dromas_matrix_cache_disable()
  .dromas_matrix_cache_state$limit_bytes <- as.numeric(limit_mb) * 1024^2
  invisible(NULL)
}

#' Empty the matrix cache and switch it off
#' @return Invisibly `NULL`.
#' @keywords internal
#' @noRd
.dromas_matrix_cache_disable <- function() {
  rm(list = ls(.dromas_matrix_store, all.names = TRUE), envir = .dromas_matrix_store)
  .dromas_matrix_cache_state$limit_bytes <- 0
  .dromas_matrix_cache_state$order <- character(0)
  .dromas_matrix_cache_state$bytes <- 0
  .dromas_matrix_cache_state$hit <- 0L
  .dromas_matrix_cache_state$miss <- 0L
  .dromas_matrix_cache_state$evicted <- 0L
  invisible(NULL)
}

.dromas_matrix_cache_enabled <- function() {
  .dromas_matrix_cache_state$limit_bytes > 0
}

#' Number of matrices held
#' @keywords internal
#' @noRd
.dromas_matrix_cache_size <- function() {
  length(.dromas_matrix_cache_state$order)
}

#' Hit, miss and eviction counters since the cache was enabled
#' @keywords internal
#' @noRd
.dromas_matrix_cache_stats <- function() {
  s <- .dromas_matrix_cache_state
  list(hit = s$hit, miss = s$miss, evicted = s$evicted,
       held = length(s$order), mb = s$bytes / 1024^2)
}

# The identity of a read: the database, the table, and the feature and
# sample sets. Order does not matter, because dromas_load_matrix() returns
# the columns in the order it was asked for and the rows in table order.
# Hash it: a 1,500-feature request would otherwise create a key longer than
# R's 10,000-byte limit for a variable name.
.dromas_matrix_cache_key <- function(con, table, features, feature_col, samples) {
  collapse <- function(x) {
    if (is.null(x)) "*" else paste(sort(unique(as.character(x))), collapse = "\r")
  }
  rlang::hash(paste(.dromas_connection_key(con), table, feature_col,
                    collapse(features), collapse(samples), sep = "\n"))
}

.dromas_matrix_cache_get <- function(key, samples) {
  # get()/assign() rather than [[ : a key is an arbitrary string here
  hit <- get0(key, envir = .dromas_matrix_store)
  if (is.null(hit)) {
    .dromas_matrix_cache_state$miss <- .dromas_matrix_cache_state$miss + 1L
    return(NULL)
  }
  .dromas_matrix_cache_state$hit <- .dromas_matrix_cache_state$hit + 1L
  # most recently used
  order <- .dromas_matrix_cache_state$order
  .dromas_matrix_cache_state$order <- c(order[order != key], key)
  # the caller owns what it gets: a screen assigns into the matrix it
  # screens (combo_pairs() writes NA into it), which must not reach the copy
  # held for everyone else
  hit[, samples, drop = FALSE]
}

.dromas_matrix_cache_put <- function(key, matrix) {
  bytes <- as.numeric(object.size(matrix))
  state <- .dromas_matrix_cache_state
  if (bytes > state$limit_bytes) return(invisible(NULL))   # never fits
  assign(key, matrix, envir = .dromas_matrix_store)
  if (!key %in% state$order) {
    state$order <- c(state$order, key)
    state$bytes <- state$bytes + bytes
  }
  while (state$bytes > state$limit_bytes && length(state$order) > 1L) {
    oldest <- state$order[[1]]
    state$order <- state$order[-1]
    state$bytes <- state$bytes - as.numeric(object.size(get(oldest, envir = .dromas_matrix_store)))
    rm(list = oldest, envir = .dromas_matrix_store)
    state$evicted <- state$evicted + 1L
  }
  invisible(NULL)
}

#' dromas_load_matrix() with the process-level cache in front of it
#'
#' Reads through to [dromas_load_matrix()] and, when the cache is enabled,
#' keeps the result for the next read of the same table, feature set and
#' sample columns. The arguments and the return value are those of
#' dromas_load_matrix().
#' @noRd
.dromas_load_matrix_cached <- function(con, table, features = NULL, samples = NULL,
                                       feature_col = "feature_id", batch_rows = 10000L,
                                       progress = NULL, cancel = NULL) {
  # A pathway table asked for a few gene sets reads those rows through the
  # index (milliseconds) and is not a matrix worth keeping; a screen reads
  # the whole score table, seconds for the largest one, and keeps it like any
  # other matrix under the same byte limit.
  partial_pathway <- !is.null(dromas_pathway_parse(table)) && !is.null(features)
  if (!.dromas_matrix_cache_enabled() || partial_pathway) {
    return(.dromas_load_matrix(con, table, features, samples, feature_col,
                               batch_rows = batch_rows, progress = progress,
                               cancel = cancel))
  }
  # the cache holds real column names, so resolve the request the way the
  # loader does before looking the key up
  resolved <- dromas_resolve_samples(con, table, samples)
  key <- .dromas_matrix_cache_key(con, table, features, feature_col, resolved)
  hit <- .dromas_matrix_cache_get(key, resolved)
  if (!is.null(hit)) return(hit)
  matrix <- .dromas_load_matrix(con, table, features, samples, feature_col,
                                batch_rows = batch_rows, progress = progress,
                                cancel = cancel)
  # a load that was stopped is not a table: it must not be kept as one
  if (!isTRUE(attr(matrix, "cancelled"))) .dromas_matrix_cache_put(key, matrix)
  matrix
}
