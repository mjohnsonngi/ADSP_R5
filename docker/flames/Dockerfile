FROM python:3.10

RUN apt-get update && \
 	apt-get upgrade -y && \
	apt-get install -y --no-install-recommends \
	git && \
	apt-get -y clean && \
	apt-get -y autoclean && \
	apt-get -y autoremove
	
RUN git clone https://github.com/Marijn-Schipper/FLAMES.git && \
	cd FLAMES && \
	pip install -r requirements.txt
	
CMD ["bash"]

#	sed -i 's/==.*//' requirements.txt && \