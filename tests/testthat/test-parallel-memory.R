# Workers sized from the machine's memory, and no forking into a machine that
# has just lost processes.

gigabyte <- 2^30

write_cgroup <- function(root, path, limit, used) {
  folder <- file.path(root, path)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  writeLines(limit, file.path(folder, "memory.max"))
  writeLines(used, file.path(folder, "memory.current"))
}

test_that("available memory is read from the kernel's report", {
  folder <- withr::local_tempdir()
  meminfo <- file.path(folder, "meminfo")
  writeLines(c("MemTotal:       239075328 kB", "MemFree:         1024000 kB",
               "MemAvailable:   188743680 kB"), meminfo)
  expect_identical(
    .latents_available_memory(meminfo, file.path(folder, "none"), folder),
    188743680 * 1024)
  expect_identical(.latents_available_memory(file.path(folder, "absent")), NA_real_)
  writeLines("MemTotal: 1 kB", meminfo)
  expect_identical(
    .latents_available_memory(meminfo, file.path(folder, "none"), folder), NA_real_)
})

test_that("a control-group limit on the process or an ancestor lowers it", {
  folder <- withr::local_tempdir()
  meminfo <- file.path(folder, "meminfo")
  writeLines("MemAvailable:   188743680 kB", meminfo)
  membership <- file.path(folder, "cgroup")
  writeLines("0::/user.slice/session", membership)
  root <- file.path(folder, "tree")
  write_cgroup(root, "user.slice", "max", "5000")
  write_cgroup(root, "user.slice/session", "max", "4000")
  expect_identical(.latents_available_memory(meminfo, membership, root),
                   188743680 * 1024)
  # 8 GB allowed to the ancestor, 3 GB of it used: 5 GB left.
  write_cgroup(root, "user.slice", format(8 * gigabyte, scientific = FALSE),
               format(3 * gigabyte, scientific = FALSE))
  expect_identical(.latents_available_memory(meminfo, membership, root), 5 * gigabyte)
  # 2 GB allowed to the session itself, 1.5 GB used: 0.5 GB left.
  write_cgroup(root, "user.slice/session", format(2 * gigabyte, scientific = FALSE),
               format(1.5 * gigabyte, scientific = FALSE))
  expect_identical(.latents_available_memory(meminfo, membership, root), 0.5 * gigabyte)
})

test_that("a large session gets separate worker processes instead of forks", {
  # The run of 2026-12-07: 47 GB held, 50 workers, about 180 GB left.
  plan <- .latents_memory_plan(50L, socket = FALSE, available = 180 * gigabyte,
                               held = 47 * gigabyte, installed = TRUE)
  expect_identical(plan, list(workers = 50L, socket = TRUE, limited = FALSE))
  # With the source tree loaded socket workers would run other code: forks,
  # as many as fit in half of what is left, floor(90 / 47) = 1.
  plan <- .latents_memory_plan(50L, socket = FALSE, available = 180 * gigabyte,
                               held = 47 * gigabyte, installed = FALSE)
  expect_identical(plan, list(workers = 1L, socket = FALSE, limited = TRUE))
  # floor(90 / 20) = 4.
  plan <- .latents_memory_plan(50L, socket = FALSE, available = 180 * gigabyte,
                               held = 20 * gigabyte, installed = FALSE)
  expect_identical(plan, list(workers = 4L, socket = FALSE, limited = TRUE))
})

test_that("a small session keeps its forks and an unknown machine its request", {
  unchanged <- list(workers = 8L, socket = FALSE, limited = FALSE)
  expect_identical(.latents_memory_plan(8L, FALSE, available = 14 * gigabyte,
                                        held = 0.3 * gigabyte, installed = TRUE),
                   unchanged)
  expect_identical(.latents_memory_plan(8L, FALSE, available = NA_real_,
                                        held = 47 * gigabyte, installed = TRUE),
                   unchanged)
  expect_identical(.latents_memory_plan(8L, FALSE, available = 14 * gigabyte,
                                        held = NA_real_, installed = TRUE),
                   unchanged)
})

test_that("separate processes are limited by what an R process holds at least", {
  # Half of 1 GB over 256 MB: two workers.
  plan <- .latents_memory_plan(8L, socket = TRUE, available = gigabyte,
                               held = 0.3 * gigabyte, installed = TRUE)
  expect_identical(plan, list(workers = 2L, socket = TRUE, limited = TRUE))
  plan <- .latents_memory_plan(8L, socket = TRUE, available = 0.1 * gigabyte,
                               held = 0.3 * gigabyte, installed = TRUE)
  expect_identical(plan$workers, 1L)
})

test_that("the plan never exceeds the request and never falls with more memory", {
  grid <- expand.grid(workers = c(2L, 7L, 64L), socket = c(FALSE, TRUE),
                      held = c(0.2, 3, 60) * gigabyte, installed = c(FALSE, TRUE))
  available <- c(0.05, 0.5, 4, 32, 256, 2048) * gigabyte
  planned <- vapply(seq_len(nrow(grid)), function(row) {
    vapply(available, function(left) {
      .latents_memory_plan(grid$workers[row], grid$socket[row], left,
                           grid$held[row], grid$installed[row])$workers
    }, integer(1))
  }, integer(length(available)))
  expect_true(all(planned >= 1L))
  expect_true(all(t(planned) <= grid$workers))
  # Within one backend the count cannot fall as memory grows; a session that
  # changes to separate processes may start more of them than forks.
  forks_only <- !grid$installed | grid$socket
  expect_true(all(apply(planned[, forks_only, drop = FALSE], 2L, diff) >= 0L))
})

test_that("an invalid request is refused", {
  expect_error(.latents_memory_plan(0L, FALSE, gigabyte, gigabyte, TRUE))
  expect_error(.latents_memory_plan(2L, NA, gigabyte, gigabyte, TRUE))
})

test_that("the pool warns with a class when memory allows fewer forks", {
  skip_on_os("windows")
  requested <- NULL
  local_mocked_bindings(
    .latents_available_memory = function(...) 180 * gigabyte,
    .latents_process_memory = function(...) 20 * gigabyte,
    .latents_installed_session = function() FALSE,
    .latents_fork_safe = function(...) TRUE)
  local_mocked_bindings(
    mclapply = function(X, FUN, mc.cores, mc.preschedule) {
      requested <<- c(requested, mc.cores)
      lapply(X, FUN)
    }, .package = "parallel")
  seen <- NULL
  result <- withCallingHandlers(
    .latents_map_candidates(seq_len(12L), identity, cores = 8L),
    latents_memory_limited = function(condition) {
      seen <<- condition
      invokeRestart("muffleWarning")
    })
  expect_identical(result, as.list(seq_len(12L)))
  expect_s3_class(seen, "latents_memory_limited")
  expect_identical(seen$requested, 8L)
  expect_identical(seen$used, 4L)
  expect_identical(requested, 4L)
})

test_that("the pool starts separate processes for a large installed session", {
  creations <- integer()
  forked <- FALSE
  local_mocked_bindings(
    .latents_available_memory = function(...) 180 * gigabyte,
    .latents_process_memory = function(...) 47 * gigabyte,
    .latents_installed_session = function() TRUE,
    .latents_fork_safe = function(...) TRUE)
  local_mocked_bindings(
    clusterCall = function(cl, fun) rep(list(Sys.getpid()), length(cl)),
    makePSOCKcluster = function(cores) {
      creations <<- c(creations, cores)
      list()
    },
    parLapplyLB = function(cl, X, fun, chunk.size) {
      lapply(X, unserialize(serialize(fun, NULL)))
    },
    mclapply = function(X, FUN, ...) {
      forked <<- TRUE
      lapply(X, FUN)
    }, .package = "parallel")
  result <- expect_no_warning(
    .latents_map_candidates(seq_len(6L), identity, cores = 3L))
  expect_identical(result, as.list(seq_len(6L)))
  expect_identical(creations, 3L)
  expect_false(forked)
})

test_that("a fork pass that loses processes halves the workers of later runs", {
  skip_on_os("windows")
  requested <- integer()
  given <- integer()
  isolated <- 0L
  local_mocked_bindings(
    mclapply = function(X, FUN, mc.cores, mc.preschedule) {
      requested <<- c(requested, mc.cores)
      given <<- c(given, length(X))
      rep(list(NULL), length(X))
    },
    mcparallel = function(...) {
      isolated <<- isolated + 1L
      stop("unable to fork")
    }, .package = "parallel")
  results <- .latents_fork_pass(seq_len(40L), identity, 4L, retry = TRUE)
  # Runs of sixteen tasks: four workers, then two, then one isolated process,
  # which is not started again once it cannot be.
  expect_identical(requested, c(4L, 2L))
  expect_identical(given, c(16L, 16L))
  expect_identical(isolated, 1L)
  expect_identical(attr(results, "latents_workers"), 1L)
  expect_length(results, 40L)
  expect_true(all(vapply(results, is.null, logical(1))))
})

test_that("a fork pass without losses keeps its workers and its task order", {
  skip_on_os("windows")
  requested <- integer()
  local_mocked_bindings(
    mclapply = function(X, FUN, mc.cores, mc.preschedule) {
      requested <<- c(requested, mc.cores)
      lapply(X, FUN)
    }, .package = "parallel")
  results <- .latents_fork_pass(seq_len(21L), function(task) task * 2L, 2L)
  expect_identical(requested, c(2L, 2L, 2L))
  expect_identical(results, as.list(seq_len(21L) * 2L))
})

test_that("the retry after a lossy fork pass starts no more than it ended with", {
  skip_on_os("windows")
  local_mocked_bindings(
    .latents_available_memory = function(...) NA_real_)
  requested <- integer()
  failing <- TRUE
  local_mocked_bindings(
    mclapply = function(X, FUN, mc.cores, mc.preschedule) {
      requested <<- c(requested, mc.cores)
      if (failing) rep(list(NULL), length(X)) else lapply(X, FUN)
    },
    mcparallel = function(...) stop("unable to fork"), .package = "parallel")
  seen <- NULL
  # 8 workers, 96 tasks in runs of 32: 8, 4 and 2 workers; the retry gets 1.
  result <- withCallingHandlers(
    .latents_map_candidates(seq_len(96L), identity, cores = 8L, backend = "fork"),
    latents_worker_lost = function(condition) {
      seen <<- condition
      invokeRestart("muffleWarning")
    })
  expect_identical(requested, c(8L, 4L, 2L))
  expect_identical(seen$lost, 96L)
  expect_identical(seen$retry_cores, 1L)
  expect_identical(seen$remaining, 96L)
})
