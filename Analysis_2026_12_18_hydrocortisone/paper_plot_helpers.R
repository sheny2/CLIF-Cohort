# All plots use clean labels. Figure explanations are exported separately.
clean_paper_plot <- function(plot) {
  plot + ggplot2::labs(subtitle = NULL, caption = NULL, tag = NULL) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.subtitle = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_blank(),
                   plot.tag = ggplot2::element_blank())
}

ggsave <- function(filename, plot = ggplot2::last_plot(), ..., path = NULL) {
  target <- if (is.null(path)) filename else file.path(path, filename)
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  notes <- data.table::data.table(
    figure = basename(target), title = as.character(plot$labels$title %||% ""),
    explanation = paste(as.character(plot$labels$subtitle %||% ""),
                        as.character(plot$labels$caption %||% "")))
  notes_path <- file.path(dirname(target), "figure_notes.csv")
  if (file.exists(notes_path)) {
    previous <- data.table::fread(notes_path)
    previous <- previous[figure != basename(target)]
    notes <- data.table::rbindlist(list(previous, notes), fill = TRUE)
  }
  data.table::fwrite(notes, notes_path)
  plot <- clean_paper_plot(plot)
  ggplot2::ggsave(filename = target, plot = plot, ...)
  if (tolower(tools::file_ext(target)) == "png") {
    ggplot2::ggsave(filename = sub("\\.png$", ".pdf", target, ignore.case = TRUE),
                    plot = plot, ...)
  }
  invisible(plot)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
