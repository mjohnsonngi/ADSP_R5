##########################################
FROM rocker/r-ver:4.5

RUN apt-get update && \
 	apt-get upgrade -y && \
	apt-get install -y --no-install-recommends \
	build-essential \
	git \
	libz-dev \
	libbz2-dev \
	rsync \
	emacs \
	zlib1g-dev \
	liblzma-dev \
	r-cran-rcpparmadillo \
	r-cran-rcpp \
	r-cran-tidyverse \
	r-cran-ggplot2 \
	libglpk-dev \
	software-properties-common && \
	apt-get -y clean && \
	apt-get -y autoclean && \
	apt-get -y autoremove

RUN install2.r -e GMMAT BiocManager devtools igraph optparse

#RUN installBioc.r gdsfmt SeqArray SeqVarTools

RUN R -e 'BiocManager::install(c("gdsfmt"))'

RUN R -e 'BiocManager::install(c("SeqArray"), ask = F)'

RUN R -e 'devtools::install_github("zhengxwen/SNPRelate")'

RUN R -e 'BiocManager::install(c("SeqVarTools"), ask = F)'

#RUN R -e 'devtools::install_github("rounakdey/FastSparseGRM")'

RUN git clone https://github.com/rounakdey/FastSparseGRM.git \
	&& R CMD INSTALL FastSparseGRM \
	&& chmod 755 /FastSparseGRM/extdata/king

CMD ["/bin/bash"]
