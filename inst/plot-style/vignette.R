plot_colors <- c(
  copula = "#244D7B",
  simulation = "#00796E",
  beta_binomial = "#A75322",
  autoregressive = "#76518B",
  independent = "#64748B",
  observed = "#384454"
)

plot_device_args <- if (capabilities("cairo")) list(type = "cairo") else list()

plot_setup <- function(...) {
  defaults <- list(
    mar = c(4, 4.65, 1.15, 0.9), mgp = c(2.65, 0.65, 0), tcl = -0.23,
    las = 1, family = "sans", bg = "white", col.axis = "#475569",
    col.lab = "#27364A", col.main = "#27364A", cex.axis = 0.9
  )
  do.call(graphics::par, utils::modifyList(defaults, list(...)))
}

plot_panel <- function(x, y, ..., x_ticks = NULL, y_ticks = NULL,
                       x_labels = TRUE, y_labels = TRUE) {
  graphics::plot(x, y, type = "n", axes = FALSE, ...)
  if (is.null(x_ticks)) x_ticks <- graphics::axTicks(1)
  if (is.null(y_ticks)) y_ticks <- graphics::axTicks(2)
  graphics::abline(v = x_ticks, h = y_ticks, col = "#E6EAF0", lwd = 0.85)
  graphics::axis(1, at = x_ticks, labels = x_labels, col = "#A1ADBB", col.ticks = "#A1ADBB")
  graphics::axis(2, at = y_ticks, labels = y_labels, col = "#A1ADBB", col.ticks = "#A1ADBB")
  graphics::box(bty = "l", col = "#A1ADBB")
}

plot_legend <- function(position, ..., cex = 0.88, inset = 0.018) {
  graphics::legend(position, ..., cex = cex, inset = inset, bg = "white",
                   box.col = "#DFE5ED", text.col = "#27364A")
}
