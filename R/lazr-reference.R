# The Laz.R reference layer: the two values a Laz.R score is read against, and the four
# ways this module declines to supply them. The statistic itself is in
# R/index-kernels-pattern.R and the scorer in R/score-methods.R; neither depends on this
# file, so a missing or unreadable table costs the diagnostics and never the score.
#
# TWO REFERENCE VALUES, PER (J, k).
#
#   floor      what UNPATTERNED responding scores: the mean of Laz.R over uniform-random
#              rows, with its SD and its 95th percentile, which is the number that says
#              whether the two references overlap at this length.
#   staircase  what the most-regular non-repeating pattern scores: a monotone step-1 walk
#              up and down the categories, STARTING AT THE BOTTOM CATEGORY AND ASCENDING.
#
# BOTH ARE TABULATED, NEVER EXTRAPOLATED, AND NEVER COMPUTED FROM A CLOSED FORM. The two
# closed forms in circulation are asymptotic and neither survives the lengths real scales
# run at. k/(2k-2) is exact for the staircase only where (J-1) is a whole number of
# half-cycles and understates it everywhere else. (k-1)/(J-1) + 1/k does worse than
# blur the floor: at short J it EXCEEDS the staircase value, which would place unpatterned
# responding above the most regular pattern the index exists to catch. Neither is reported
# anywhere, and an off-grid (J, k) is a refusal rather than an interpolation.
#
# THE STAIRCASE IS NOT A SINGLE NUMBER UNTIL THE WALK'S START IS FIXED. Entered at a
# different category, or descending, the same walk scores materially differently at the
# same (J, k), so the tabulated value is the one walk the package's staircase mechanism
# plants and nothing else. Changing that mechanism's start or direction invalidates this
# table.
#
# KEYED ON THE SCORED ITEM COUNT, which is not always the number of transitions a
# respondent contributes: missing responses, and presented slots no scored column claims,
# both break the sequence. The floor RISES as the sequence shortens, so the tabulated value
# is a lower bound for a respondent with gaps -- the error runs towards calling them
# patterned, which is the direction that has to be said out loud rather than the one that
# can be left implicit.
#
# WHAT IT REFUSES, and why each is a refusal rather than a number:
#
#   mixed_lattice    the unit mixes response widths, so there is no single k to look up.
#                    A survey putting 4-option and 7-option items in one sequence has two
#                    floors and two staircases, and quoting either is quoting the wrong one.
#   lattice_unknown  the items declare no response width. The OBSERVED distinct values are
#                    not a substitute: an option nobody chose would read as a narrower scale
#                    and lift the floor.
#   too_short        fewer than three items. Two items leave one transition and Laz.R
#                    abstains outright, so there is no statistic to have a reference for.
#   off_grid         a (J, k) the table does not cover.
#
# The table is a shipped csv (inst/extdata/lazr-reference.csv) rather than an R object so
# that it is inspectable, diffable and re-derivable on its own terms. It is a RECORD OF A
# MEASUREMENT: every row carries the replicate count and the seed its floor was drawn
# under, so one row reproduces from the row alone. It is regenerated only by re-running the
# measurement, never edited to make anything agree.

# Cached across calls: the table is read once per session, and a Laz.R score at scale
# resolution would otherwise re-parse it per column.
.lazr_reference_cache <- new.env(parent = emptyenv())

lazr_reference_table <- function() {
  # A separate `read` flag rather than `is.null(table)`: an environment stores NULL as a
  # value, so an absent table would otherwise re-read on every lookup.
  if (!isTRUE(.lazr_reference_cache$read)) {
    path <- system.file("extdata", "lazr-reference.csv", package = "cier")
    .lazr_reference_cache$table <- if (nzchar(path)) {
      utils::read.csv(path, stringsAsFactors = FALSE)
    } else {
      NULL                                        # no table installed: refuse, never guess
    }
    .lazr_reference_cache$read <- TRUE
  }
  .lazr_reference_cache$table
}

# The single response width of a scoring unit, or NA with the cause. Reads the DECLARED
# lattice (design_categories), which is the same source the feasibility report and the
# Gnormed refusal read, so the three cannot disagree about what this unit's width is.
#
# `is.data.frame()` and not `!is.null()`: Laz.R needs no item metadata, so it scores
# batteries whose frame the rest of the package has already called unusable, and reading a
# column off one of those is a subscript error rather than an unknown lattice. A frame
# whose rows do not line up with the columns is caught a step later -- a permutation of the
# metadata cannot change the SET of widths, so the single-versus-mixed verdict is the same
# either way, and a wrong-length column reports the width as unknown.
lazr_unit_categories <- function(items, n_items) {
  cats <- design_categories(items, is.data.frame(items), n_items)
  if (is.null(cats$categories)) {
    return(list(categories = NA_integer_, status = "lattice_unknown"))
  }
  if (isTRUE(cats$mixed)) {
    return(list(categories = NA_integer_, status = "mixed_lattice"))
  }
  list(categories = cats$lattice[[1L]], status = "ok")
}

# What this unit's Laz.R values are read against. Always the same shape, so a reader and a
# print method never have to branch on whether the lookup succeeded: `status` says, and
# every value is NA where it is not "ok".
lazr_reference <- function(items, n_items) {
  n_items <- as.integer(n_items)
  none <- function(status) {
    list(items = n_items, categories = NA_integer_, floor_mean = NA_real_,
         floor_sd = NA_real_, floor_p95 = NA_real_, staircase = NA_real_,
         separation = NA_real_, replicates = NA_integer_, status = status,
         reason = lazr_reference_reason(status))
  }
  lattice <- lazr_unit_categories(items, n_items)
  if (!identical(lattice$status, "ok")) {
    return(none(lattice$status))
  }
  if (n_items < 3L) {
    return(none("too_short"))
  }
  tab <- lazr_reference_table()
  at <- if (is.null(tab)) {
    integer(0L)
  } else {
    which(tab$items == n_items & tab$categories == lattice$categories)
  }
  if (length(at) != 1L) {
    return(none("off_grid"))
  }
  row <- tab[at, ]
  list(items = n_items, categories = lattice$categories, floor_mean = row$floor_mean,
       floor_sd = row$floor_sd, floor_p95 = row$floor_p95, staircase = row$staircase,
       separation = row$staircase - row$floor_mean, replicates = row$replicates,
       status = "ok", reason = NA_character_)
}

lazr_reference_reason <- function(status) {
  switch(
    status,
    mixed_lattice   = "mixed response widths, so there is no single option count to look up",
    lattice_unknown = "the items declare no response width",
    too_short       = "fewer than three items, so there is no transition statistic",
    off_grid        = "this item count and option count are not tabulated",
    status
  )
}

# Whether the two references OVERLAP at this length: unpatterned responding in its top 5%
# reaching the staircase value. Where they do, the distance between a respondent and the
# staircase is not evidence about them, and no rule reading a gap or a share on this column
# can be interpreted as separating pattern from noise.
lazr_reference_overlaps <- function(reference) {
  identical(reference$status, "ok") && reference$floor_p95 >= reference$staircase
}
