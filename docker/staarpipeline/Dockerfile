FROM zilinli/staarpipeline:0.9.7

ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8
ENV DEBIAN_FRONTEND=noninteractive
	
RUN R -e "install.packages('argparse', repos='https://cloud.r-project.org/')"

CMD ["/usr/bin/env bash"]
