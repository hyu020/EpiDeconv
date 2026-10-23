FROM rocker/r-ver:4.5.1

RUN R -q -e "install.packages(c('Rcpp', 'RcppArmadillo', 'nnls', 'quadprog', 'testthat', 'knitr', 'rmarkdown'), repos='https://cloud.r-project.org')"
WORKDIR /opt/EpiDeconvHub
COPY . /opt/EpiDeconvHub
RUN R CMD INSTALL .
CMD ["R"]
