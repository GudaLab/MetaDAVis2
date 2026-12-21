# Use the same CPU budget for caret's foreach and mikropml's future.apply.
md_ml_cpu_count <- function(max_cpus = 8L) {
  requested <- suppressWarnings(as.integer(max_cpus)[1])
  if (!length(requested) || !is.finite(requested)) requested <- 8L
  available <- parallelly::availableCores(constraints = "connections")
  as.integer(max(1L, min(8L, requested, available)))
}

md_ml_parallel_start <- function(max_cpus = 8L) {
  workers <- md_ml_cpu_count(max_cpus)
  old_plan <- future::plan()
  has_foreach <- requireNamespace("foreach", quietly = TRUE)
  # foreach exposes a setter but no getter for the complete registered backend.
  backend <- if (has_foreach) get(".foreachGlobals", envir = asNamespace("foreach")) else NULL
  old_backend <- if (has_foreach) mget(c("fun", "data", "info"), backend, ifnotfound = list(NULL)) else NULL
  thread_names <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")
  old_threads <- Sys.getenv(thread_names, unset = NA_character_)
  thread_control <- requireNamespace("RhpcBLASctl", quietly = TRUE)
  old_blas <- if (thread_control) RhpcBLASctl::blas_get_num_procs() else NULL
  old_omp <- if (thread_control) RhpcBLASctl::omp_get_max_threads() else NULL
  cluster <- NULL
  stopped <- FALSE
  stop_pool <- function() {
    if (stopped) return(invisible(NULL))
    stopped <<- TRUE
    try(future::plan(old_plan), silent = TRUE)
    if (has_foreach) {
      if (is.null(old_backend$fun)) rm(list = intersect(c("fun", "data", "info"), ls(backend)), envir = backend)
      else foreach::setDoPar(old_backend$fun, old_backend$data, old_backend$info)
    }
    if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE)
    cluster <<- NULL
    Sys.unsetenv(names(old_threads)[is.na(old_threads)])
    restore <- old_threads[!is.na(old_threads)]
    if (length(restore)) do.call(Sys.setenv, as.list(restore))
    if (thread_control) {
      RhpcBLASctl::blas_set_num_threads(old_blas)
      RhpcBLASctl::omp_set_num_threads(old_omp)
    }
    invisible(NULL)
  }
  ready <- FALSE
  on.exit(if (!ready) stop_pool(), add = TRUE)
  do.call(Sys.setenv, as.list(stats::setNames(rep("1", length(thread_names)), thread_names)))
  if (thread_control) {
    RhpcBLASctl::blas_set_num_threads(1L)
    RhpcBLASctl::omp_set_num_threads(1L)
  }
  if (workers > 1L && (!has_foreach || !requireNamespace("doParallel", quietly = TRUE))) {
    message("Parallel ML needs foreach and doParallel; using 1 CPU.")
    workers <- 1L
  }
  if (workers > 1L) {
    tryCatch({
      # Fork only in the private analysis process, never in the Shiny web process.
      if (identical(Sys.getenv("METADAVIS_WORKER"), "true") && parallelly::supportsMulticore()) {
        future::plan(future::multicore, workers = workers)
        doParallel::registerDoParallel(cores = workers)
      } else {
        cluster <- parallelly::makeClusterPSOCK(workers, outfile = "")
        parallel::clusterCall(cluster, function(paths) { .libPaths(paths); NULL }, .libPaths())
        future::plan(future::cluster, workers = cluster)
        doParallel::registerDoParallel(cluster)
      }
    }, error = function(error) {
      message("Parallel ML could not start; using 1 CPU: ", conditionMessage(error))
      if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE)
      cluster <<- NULL
      workers <<- 1L
    })
  }
  if (workers == 1L) {
    future::plan(future::sequential)
    if (has_foreach) foreach::registerDoSEQ()
  }
  message("ML classifier using ", workers, " CPU(s); requested cap ", max_cpus,
    ", allocation limit ", parallelly::availableCores(), ".")
  ready <- TRUE
  list(workers = workers, stop = stop_pool)
}
