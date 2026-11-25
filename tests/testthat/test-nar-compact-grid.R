test_that("compact grids reject structural causes of axis misalignment", {
  p<-ggplot2::ggplot(mtcars,ggplot2::aes(mpg,wt))+ggplot2::geom_point()+theme_nar_grid()
  flat<-patchwork::wrap_plots(list("1"=p,"2"=p),design="12")
  expect_s3_class(assert_flat_aligned_patchwork(flat),"gtable")
  nested<-patchwork::wrap_plots(list(flat,flat),ncol=1)
  expect_error(assert_flat_aligned_patchwork(nested),"Nested patchwork")
  captioned<-p+ggplot2::labs(caption="A prohibited subpanel caption")+
    ggplot2::theme(plot.caption=ggplot2::element_text())
  expect_error(assert_flat_aligned_patchwork(patchwork::wrap_plots(list(captioned))),
    "Non-empty subpanel")
  facet<-p+ggplot2::facet_wrap(~cyl,nrow=2)
  expect_s3_class(assert_flat_aligned_patchwork(
    patchwork::wrap_plots(list("1"=p,"2"=facet),design="12")),"gtable")
})

test_that("export measures shared axis lines despite unequal axis labels", {
  p<-ggplot2::ggplot(mtcars,ggplot2::aes(mpg,wt))+ggplot2::geom_point()+theme_nar_grid()
  q<-p+ggplot2::labs(y="Longer vertical title")+
    ggplot2::scale_y_continuous(labels=function(x)paste0(x," units"))
  pw<-patchwork::wrap_plots(list("1"=p,"2"=q,"3"=q,"4"=p),design="12\n34")
  dest<-tempfile(fileext=".pdf")
  on.exit(unlink(c(dest,sub("\\.pdf$","_qa.png",dest))),add=TRUE)
  result<-save_compact_nar_figure(pw,dest,height_mm=96,dpi=40)
  expect_true(file.exists(result$pdf))
  expect_true(file.exists(result$png_qa))
  expect_lte(max(unlist(result$alignment$max_deviation_mm)),0.001)
})
