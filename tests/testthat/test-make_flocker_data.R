test_that("single-season new data can retain ordered visits without event covariates", {
  obs <- rbind(c(1L, NA_integer_), c(0L, 1L))
  covs <- data.frame(x = c(2, 3))
  collapsed <- make_flocker_data(obs, covs, quiet = TRUE, newdata_checks = TRUE)
  packed <- make_flocker_data(obs, covs, quiet = TRUE, newdata_checks = TRUE,
                              force_rep_varying = TRUE)
  expect_identical(collapsed$metadata$type, "single_C")
  expect_identical(packed$metadata$type, "single")
  expect_identical(packed$metadata$data_role, "new_data")
  expect_identical(packed$metadata$unit_covs, "x")
  expect_null(packed$metadata$event_covs)
  expect_identical(packed$data$ff_y, c(1L, 0L, 1L))
  expect_identical(packed$data$x, c(2, 3, 3))
  expect_identical(occupancy_observations(packed, "single"), obs)
  expect_error(make_flocker_data(obs, force_rep_varying = NA), "must be TRUE or FALSE")
})

test_that("make_flocker_data works correctly", {
  example_data <- simulate_flocker_data()
  obs <- example_data$obs
  unit_covs <- example_data$unit_covs
  event_covs <- example_data$event_covs
  
  fd <- make_flocker_data(obs, unit_covs, event_covs, quiet = TRUE)
  expect_equal(fd$metadata$type, "single")
  expect_equal(class(fd), c("list", "flocker_data"))
  expect_named(fd, c("data", "metadata"))
  expect_identical(fd$metadata$flocker_version, flocker_version())
  expect_equal(names(fd$data), c("ff_y", "uc1", "species", "ec1", "ff_unit_size", "ff_Q"))
  expect_true(all(fd$data$ff_y %in% c(0, 1)))
  expect_equal(which(fd$data$ff_unit_size > 0L), seq(1L, length(obs), by = 4L))

  event_covs[[1]] <- matrix(seq_along(obs), nrow(obs))
  obs[2, 4] <- NA
  fd <- make_flocker_data(obs, unit_covs, event_covs, quiet = TRUE)
  expected_ids <- as.vector(t(matrix(seq_along(obs), nrow(obs))))
  expected_ids <- expected_ids[!is.na(obs[expected_ids])]
  expect_equal(fd$data$ec1, expected_ids)
  expect_equal(fd$data$ff_y, as.integer(obs[expected_ids]))
  counts <- c(4L, 3L, rep(4L, nrow(obs) - 2L))
  expect_equal(fd$data$ff_unit_size[fd$metadata$unit_start], counts)

  obs[,4] <- NA
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE),
                 "The final column of obs contains only NAs.")
  
  obs <- array(obs, dim = c(nrow(obs), ncol(obs), 1))
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE), 
               "in a single-season model, obs must have exactly two dimensions")
  obs <- rep(1, 3000)
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE), 
               "in a single-season model, obs must have exactly two dimensions")
  obs <- matrix(rep(1, 3000), ncol=1)
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE), 
               "obs must contain at least two columns.")
  obs <- example_data$obs
  obs[1,1] <- 2
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE))
  obs[1,1] <- NA
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE), 
               "obs has NAs in its first column")
  obs[1,1] <- 1
  obs[1,2] <- NA
  expect_error(fd <- make_flocker_data(obs, quiet = TRUE), 
               "Some rows of obs have non-trailing NAs")

  # Still need to add checks for the rest of the error messages, and for proper error messages using rep-constant data
})

test_that("make_flocker_data accepts matrix-like data frames for obs", {
  obs <- matrix(
    c(1, 0,
      0, 1,
      0, NA),
    nrow = 3,
    byrow = TRUE
  )

  from_matrix <- make_flocker_data(obs, quiet = TRUE)
  from_data_frame <- make_flocker_data(as.data.frame(obs), quiet = TRUE)
  expect_identical(from_data_frame$data, from_matrix$data)

  invalid_obs <- as.data.frame(obs)
  invalid_obs[1, 1] <- 2
  expect_error(
    make_flocker_data(invalid_obs, quiet = TRUE),
    "obs may only contain the values 0, 1, or NA"
  )
})

test_that("make_flocker_data reserves brms's synthetic Intercept name", {
  obs <- matrix(c(1, 0, 0, 1), nrow = 2)
  expect_error(
    make_flocker_data(
      obs,
      unit_covs = data.frame(Intercept = c(1, 1)),
      quiet = TRUE
    ),
    "reserved string"
  )
})

test_that("make_flocker_data handles two-level single-season data", {
  obs <- matrix(c(
    1, 0, 0,
    0, 0, NA,
    0, 1, 0,
    0, 0, 0
  ), nrow = 4, byrow = TRUE)
  unit_covs <- data.frame(
    group = factor(
      c("b", "a", "b", "a"),
      levels = c("a", "b", "unused")
    ),
    unit_x = 1:4
  )
  event_covs <- list(event_x = matrix(seq_len(12), nrow = 4))
  level2_covs <- data.frame(
    group = ordered(c("b", "a"), levels = c("a", "b")),
    group_x = c(20, 10)
  )
  
  fd <- make_flocker_data(
    obs, unit_covs, event_covs, type = "twolevel_single",
    level2_covs = level2_covs, level2_group = "group", quiet = TRUE
  )
  
  metadata <- get_flocker_metadata(fd)
  starts <- metadata$group_start
  expect_equal(metadata$type, "twolevel_single")
  expect_equal(metadata$level2_group, "group")
  expect_equal(metadata$level2_group_names, c("a", "b"))
  expect_equal(metadata$level2_covs, "group_x")
  expect_equal(as.character(fd$data$group[starts]), c("a", "b"))
  expect_equal(fd$data$group_x[starts], c(10, 20))
  expect_equal(fd$data$ff_group_Q[starts], c(0, 1))
  expect_equal(as.vector(table(get_unit_group(fd$data))), c(2, 2))
  expect_equal(metadata$unit_order, c(2, 4, 1, 3))
  expect_equal(get_unit_group(fd$data), c(1, 1, 2, 2))
  expect_equal(fd$data$group_x[get_positions(fd, TRUE)], c(20, 10, 20, 10))

  fd_minimal <- make_flocker_data(
    obs, unit_covs, event_covs, type = "twolevel_single",
    level2_group = "group", quiet = TRUE
  )
  expect_equal(sum(fd_minimal$data$ff_group_size > 0L), 2)
  expect_equal(get_flocker_metadata(fd_minimal)$level2_covs, character(0))
  expect_equal(as.character(fd_minimal$data$group[fd_minimal$metadata$group_start]), c("a", "b"))

  unit_covs_bad <- unit_covs
  unit_covs_bad$group <- as.character(unit_covs_bad$group)
  expect_error(
    make_flocker_data(
      obs, unit_covs_bad, event_covs, type = "twolevel_single",
      level2_covs = level2_covs, level2_group = "group", quiet = TRUE
    ),
    "level2_group must identify a factor column"
  )

  unit_covs_singletons <- transform(
    unit_covs,
    group = factor(seq_len(nrow(unit_covs)))
  )
  expect_error(
    make_flocker_data(
      obs, unit_covs_singletons, event_covs, type = "twolevel_single",
      level2_group = "group", quiet = TRUE
    ),
    "At least one level-two group must contain more than one unit"
  )
  expect_silent(
    make_flocker_data(
      obs, unit_covs_singletons, event_covs, type = "twolevel_single",
      level2_group = "group", quiet = TRUE, newdata_checks = TRUE
    )
  )
  
  level2_covs_bad <- transform(level2_covs, unit_x = c(1, 2))
  expect_error(
    make_flocker_data(
      obs, unit_covs, event_covs, type = "twolevel_single",
      level2_covs = level2_covs_bad, level2_group = "group", quiet = TRUE
    ),
    "may only share the level2_group column"
  )

  level2_covs_empty <- data.frame(
    group = factor(c("c", "b", "a"), levels = c("a", "b", "c")),
    group_x = c(30, 20, 10)
  )
  expect_error(
    make_flocker_data(
      obs, unit_covs, event_covs, type = "twolevel_single",
      level2_covs = level2_covs_empty, level2_group = "group", quiet = TRUE
    ),
    "groups with no corresponding units: c"
  )
})

test_that("augmented data reject original species without detections", {
  obs <- array(0, dim = c(2, 2, 2))
  obs[1, 1, 2] <- 1
  expect_error(
    make_flocker_data(
      obs, type = "augmented", n_aug = 1, quiet = TRUE
    ),
    "must contain only species with at least one detection"
  )
})

test_that("augmented data preserve and validate species names", {
  obs <- array(0, dim = c(2, 2, 2))
  obs[1, 1, 1] <- 1
  obs[2, 1, 2] <- 1

  named_obs <- obs
  dimnames(named_obs)[[3]] <- c("warbler", "thrush")
  named_fd <- make_flocker_data(
    named_obs, type = "augmented", n_aug = 2, quiet = TRUE
  )
  expect_equal(
    get_flocker_metadata(named_fd)$level2_group_names,
    c("warbler", "thrush", "pseudospecies1", "pseudospecies2")
  )

  unnamed_fd <- make_flocker_data(
    obs, type = "augmented", n_aug = 2, quiet = TRUE
  )
  expect_equal(
    get_flocker_metadata(unnamed_fd)$level2_group_names,
    c("species1", "species2", "pseudospecies1", "pseudospecies2")
  )

  reserved_obs <- obs
  dimnames(reserved_obs)[[3]] <- c("warbler", "pseudospecies12")
  expect_error(
    make_flocker_data(
      reserved_obs, type = "augmented", n_aug = 2, quiet = TRUE
    ),
    "reserved for augmented pseudospecies"
  )
})

test_that("augmented data require more than one site", {
  obs <- array(c(1, 0), dim = c(1, 2, 1))
  expect_error(
    make_flocker_data(
      obs, type = "augmented", n_aug = 1, quiet = TRUE
    ),
    "Augmented models require more than one site"
  )
})

test_that("augmented internal identifiers use reserved ff_ names", {
  obs <- array(0, dim = c(2, 2, 2))
  obs[1, 1, 1] <- 1
  obs[2, 1, 2] <- 1
  site_covs <- data.frame(species = c(10, 20), site_id = c(100, 200))

  fd <- make_flocker_data(
    obs,
    unit_covs = site_covs,
    type = "augmented",
    n_aug = 1,
    quiet = TRUE
  )
  gp <- get_positions(fd)
  expect_true(all(c("species", "site_id", "ff_species") %in% names(fd$data)))
  expect_false(any(c("ff_orig_unit", "ff_group", "ff_site") %in% names(fd$data)))
  expect_false(any(c("ff_n_sp", "ff_superQ", "ff_known_present") %in% names(fd$data)))
  expect_equal(
    fd$data$ff_group_Q[get_flocker_metadata(fd)$group_start],
    c(1, 1, 0)
  )
  for (sp in seq_len(dim(gp)[3])) {
    expect_equal(
      matrix(as.integer(fd$data$ff_species[gp[, , sp]]), nrow = 2),
      matrix(sp, nrow = 2, ncol = 2)
    )
    expect_equal(
      matrix(as.numeric(fd$data$species[gp[, , sp]]), nrow = 2),
      matrix(site_covs$species, nrow = 2, ncol = 2)
    )
  }
  unit_rows <- get_flocker_metadata(fd)$unit_start
  orig_unit <- get_flocker_metadata(fd)$unit_order
  expect_equal(get_flocker_metadata(fd)$unit_site, rep(1:2, 3)[orig_unit])
  expect_equal(get_unit_group(fd$data), rep(1:3, each = 2)[orig_unit])
  expect_equal(
    as.integer(fd$data$ff_species[unit_rows]),
    rep(1:3, each = 2)[orig_unit]
  )

  event_species <- matrix(seq_len(4), nrow = 2)
  fd_event <- make_flocker_data(
    obs,
    event_covs = list(species = event_species),
    type = "augmented",
    n_aug = 1,
    quiet = TRUE
  )
  gp_event <- get_positions(fd_event)
  for (sp in seq_len(dim(gp_event)[3])) {
    expect_equal(
      matrix(as.numeric(fd_event$data$species[gp_event[, , sp]]), nrow = 2),
      event_species
    )
  }

  expect_error(
    make_flocker_data(
      obs,
      unit_covs = data.frame(ff_species = 1:2),
      type = "augmented",
      n_aug = 1,
      quiet = TRUE
    ),
    "reserved string"
  )
  expect_error(
    make_flocker_data(
      obs,
      event_covs = list(ff_site = matrix(seq_len(4), nrow = 2)),
      type = "augmented",
      n_aug = 1,
      quiet = TRUE
    ),
    "reserved string"
  )
})
