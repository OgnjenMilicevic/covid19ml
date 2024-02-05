FROM r-base:4.0.3

RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libxml2-dev \
    libssl-dev

RUN R -e 'install.packages("stringi")'
COPY * /opt/
RUN Rscript /opt/packages.R
