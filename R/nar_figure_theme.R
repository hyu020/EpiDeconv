#' NAR Double-Column Publication ggplot2 Theme (180 mm width, Zero In-Panel Legend Collision)
#' @param base_size Base text size in points.
#' @param base_family Font family.
#' @return A ggplot2 theme.
#' @export
theme_nar_pub <- function(base_size = 8, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title           = ggplot2::element_text(size = base_size + 0.5, face = "bold", hjust = 0,
                                                   margin = ggplot2::margin(b = 3)),
      plot.subtitle        = ggplot2::element_text(size = base_size - 0.5, colour = "#334155",
                                                   margin = ggplot2::margin(b = 3)),
      plot.tag             = ggplot2::element_text(size = 10, face = "bold", colour = "#0F172A"),
      axis.title           = ggplot2::element_text(size = base_size, colour = "#0F172A"),
      axis.text            = ggplot2::element_text(size = base_size - 1, colour = "#1E293B"),
      axis.line            = ggplot2::element_line(linewidth = 0.35, colour = "#334155"),
      axis.ticks           = ggplot2::element_line(linewidth = 0.35, colour = "#334155"),
      legend.position      = "top",
      legend.justification = "left",
      legend.direction     = "horizontal",
      legend.box.spacing   = grid::unit(1.5, "mm"),
      legend.margin        = ggplot2::margin(0, 0, 1, 0),
      legend.key.size      = grid::unit(3.0, "mm"),
      legend.title         = ggplot2::element_blank(),
      legend.text          = ggplot2::element_text(size = base_size - 1, colour = "#1E293B"),
      legend.background    = ggplot2::element_blank(),
      strip.background     = ggplot2::element_rect(fill = "#F1F5F9", colour = NA),
      strip.text           = ggplot2::element_text(size = base_size - 0.5, face = "bold"),
      plot.margin          = ggplot2::margin(3, 4, 3, 3, unit = "mm")
    )
}

#' Export NAR Double-Column Vector PDF + 300-DPI Raster QA PNG
#' @param plot_obj ggplot2 or patchwork plot.
#' @param pdf_path Destination PDF path.
#' @param width_mm,height_mm Figure dimensions in millimetres.
#' @param dpi Raster QA resolution.
#' @return Invisibly, PDF and PNG paths.
#' @export
save_nar_figure <- function(plot_obj, pdf_path, width_mm = 180, height_mm = 155, dpi = 300) {
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  grDevices::cairo_pdf(filename = pdf_path,
                       width    = width_mm / 25.4,
                       height   = height_mm / 25.4,
                       family   = "sans")
  print(plot_obj)
  grDevices::dev.off()

  png_qa_path <- sub("\\.pdf$", "_qa.png", pdf_path)
  ggplot2::ggsave(filename = png_qa_path, plot = plot_obj,
                  width = width_mm, height = height_mm, units = "mm",
                  dpi = dpi, bg = "white")
  invisible(list(pdf = pdf_path, png_qa = png_qa_path))
}

#' Compact theme for aligned NAR figure grids
#' @param base_size Base text size in points.
#' @param base_family Font family.
#' @return A ggplot2 theme with external legends and no subpanel captions.
#' @export
theme_nar_grid <- function(base_size = 7.5, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size=base_size+0.5,face="bold",hjust=0,
        margin=ggplot2::margin(b=2)),
      plot.subtitle = ggplot2::element_text(size=base_size-0.5,colour="#334155",
        margin=ggplot2::margin(b=2)),
      plot.caption = ggplot2::element_blank(),
      plot.tag = ggplot2::element_text(size=9.5,face="bold",colour="#0F172A",
        margin=ggplot2::margin(r=3,b=2)),
      plot.tag.position="topleft",
      axis.title.x=ggplot2::element_text(size=base_size,colour="#0F172A",margin=ggplot2::margin(t=2)),
      axis.title.y=ggplot2::element_text(size=base_size,colour="#0F172A",margin=ggplot2::margin(r=2)),
      axis.text=ggplot2::element_text(size=base_size-0.8,colour="#1E293B"),
      axis.line=ggplot2::element_line(linewidth=0.32,colour="#334155"),
      axis.ticks=ggplot2::element_line(linewidth=0.32,colour="#334155"),
      axis.ticks.length=grid::unit(0.8,"mm"),
      legend.position="top",legend.justification="left",legend.direction="horizontal",
      legend.box.spacing=grid::unit(0.8,"mm"),
      legend.margin=ggplot2::margin(0,0,0.5,0,unit="mm"),
      legend.key.size=grid::unit(2.6,"mm"),legend.spacing.x=grid::unit(1,"mm"),
      legend.title=ggplot2::element_blank(),
      legend.text=ggplot2::element_text(size=base_size-1,colour="#1E293B"),
      legend.background=ggplot2::element_blank(),
      strip.background=ggplot2::element_rect(fill="#F1F5F9",colour=NA),
      strip.text=ggplot2::element_text(size=base_size-0.5,face="bold",
        margin=ggplot2::margin(1.2,1.2,1.2,1.2,"mm")),
      panel.spacing=grid::unit(1.8,"mm"),
      plot.margin=ggplot2::margin(1.5,2.2,1.5,1.8,unit="mm"))
}

#' Validate a flat patchwork figure before drawing
#' @param pw_obj A patchwork built with one flat wrap_plots call.
#' @param fig_name Figure identifier used in error messages.
#' @param allow_nested Whether controlled nested containers are allowed.
#' @return Invisibly, the validated master gtable.
#' @export
assert_flat_aligned_patchwork <- function(pw_obj,fig_name="figure",allow_nested=FALSE) {
  gt <- patchwork::patchworkGrob(pw_obj)
  nested <- vapply(gt$grobs,function(g) inherits(g,"patchworkGrob") ||
    inherits(g,"gtable_patchwork"),logical(1)) | grepl("patchwork-table",gt$layout$name)
  if (!allow_nested && any(nested))
    stop(sprintf("[%s] Nested patchwork detected; use one flat wrap_plots call.",fig_name),call.=FALSE)
  captions <- which(grepl("^caption",gt$layout$name))
  empty_caption <- function(g) {
    if (inherits(g,"zeroGrob")) return(TRUE)
    if (inherits(g,"gtable"))
      return(all(vapply(g$grobs,empty_caption,logical(1))))
    FALSE
  }
  # Faceted ggplots can wrap an empty caption in a zero-height gtable.
  for (i in captions) if (empty_caption(gt$grobs[[i]]))
    gt$grobs[[i]]<-grid::grob(name="empty-caption",cl="zeroGrob")
  if (any(vapply(gt$grobs[captions],function(g)!inherits(g,"zeroGrob"),logical(1))))
    stop(sprintf("[%s] Non-empty subpanel plot.caption detected.",fig_name),call.=FALSE)
  # Faceted plots wrap their title in an extra bottom-anchored gtable. Removing
  # that wrapper gives the title and tag the same text baseline as plain plots.
  for (i in which(grepl("^title-",gt$layout$name))) {
    g<-gt$grobs[[i]]
    if (inherits(g,"gtable") && length(g$grobs)==1L && inherits(g$grobs[[1]],"titleGrob"))
      gt$grobs[[i]]<-g$grobs[[1]]
  }
  attr(gt,"nar_design") <- pw_obj$patches$layout$design
  attr(gt,"nar_structure") <- list(nested=sum(nested),subpanel_captions=0L)
  invisible(gt)
}

.measure_nar_grid <- function(gt,fig_name) {
  layout <- gt$layout[grepl("^panel(-|;|$)",gt$layout$name) & gt$layout$name!="panel-area",,drop=FALSE]
  design <- attr(gt,"nar_design")
  if (is.null(design) || nrow(layout)!=length(design$t))
    stop(sprintf("[%s] Cannot map all master-grid panel bounds.",fig_name),call.=FALSE)
  bounds <- lapply(seq_len(nrow(layout)),function(i) {
    row<-layout[i,];index<-as.integer(sub(".*-([0-9]+)$","\\1",row$name))
    vp<-sprintf("%s.%d-%d-%d-%d",row$name,row$t,row$r,row$b,row$l)
    grid::seekViewport(vp)
    lo<-grid::deviceLoc(grid::unit(0,"npc"),grid::unit(0,"npc"),valueOnly=TRUE)
    hi<-grid::deviceLoc(grid::unit(1,"npc"),grid::unit(1,"npc"),valueOnly=TRUE)
    grid::upViewport(0)
    data.frame(panel=index,left=lo$x*25.4,right=hi$x*25.4,bottom=lo$y*25.4,top=hi$y*25.4,
      grid_left=design$l[index],grid_right=design$r[index],
      grid_top=design$t[index],grid_bottom=design$b[index])
  })
  bounds<-do.call(rbind,bounds)
  deviation<-function(value,group)max(vapply(split(value,group),function(x)diff(range(x)),numeric(1)))
  delta<-c(row_x_axis=deviation(bounds$bottom,bounds$grid_bottom),
    column_y_axis=deviation(bounds$left,bounds$grid_left),
    right_perimeter=deviation(bounds$right,bounds$grid_right),
    top_perimeter=deviation(bounds$top,bounds$grid_top))
  if (any(delta>0.001))
    stop(sprintf("[%s] Grid alignment exceeds 0.001 mm: %s",fig_name,
      paste(names(delta),signif(delta,4),collapse="; ")),call.=FALSE)
  list(bounds_mm=bounds,max_deviation_mm=as.list(delta),tolerance_mm=0.001)
}

#' Export an aligned compact NAR figure
#' @param pw_obj A flat patchwork figure.
#' @param pdf_path Output PDF path.
#' @param width_mm,height_mm Physical dimensions in millimetres.
#' @param fig_name Figure identifier.
#' @param allow_nested Whether controlled nested containers are allowed.
#' @param dpi QA PNG resolution.
#' @return Invisibly, output paths, the gtable and measured alignment.
#' @export
save_compact_nar_figure <- function(pw_obj,pdf_path,width_mm=180,height_mm=128,
  fig_name=basename(pdf_path),allow_nested=FALSE,dpi=300) {
  gt<-assert_flat_aligned_patchwork(pw_obj,fig_name,allow_nested)
  dir.create(dirname(pdf_path),recursive=TRUE,showWarnings=FALSE)
  grDevices::cairo_pdf(pdf_path,width=width_mm/25.4,height=height_mm/25.4,family="sans")
  tryCatch({grid::grid.draw(gt);grid::grid.force();alignment<-.measure_nar_grid(gt,fig_name)},
    finally=grDevices::dev.off())
  png_qa<-sub("\\.pdf$","_qa.png",pdf_path)
  ggplot2::ggsave(png_qa,plot=gt,width=width_mm,height=height_mm,units="mm",dpi=dpi,bg="white",type="cairo")
  invisible(list(pdf=pdf_path,png_qa=png_qa,gtable=gt,
    structure=attr(gt,"nar_structure"),alignment=alignment))
}
