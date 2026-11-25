FROM rocker/r-ver:4.6.1

RUN R -q -e "install.packages(c('Rcpp', 'RcppArmadillo', 'testthat', 'knitr', 'rmarkdown'), repos = 'https://cloud.r-project.org')"
WORKDIR /opt/EpiDeconv
COPY . /opt/EpiDeconv
RUN R CMD INSTALL --preclean .
CMD ["R"]
