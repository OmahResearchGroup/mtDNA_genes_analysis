FROM rocker/r-ver:4.2.3

# Install system dependencies
RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libgsl0-dev \
    libudunits2-dev \
    libz-dev \
    libbz2-dev \
    libreadline-dev \
    libx11-dev \
    libxt-dev \
    build-essential \
    curl \
    wget \
    ca-certificates \
    tabix && \
    apt-get clean

# Install required R dependencies
RUN R -e "install.packages(c('ff', 'ape', 'vcfR'), repos='https://cloud.r-project.org')"

# Install PopGenome from CRAN archive
RUN wget https://cran.r-project.org/src/contrib/Archive/PopGenome/PopGenome_2.7.5.tar.gz && \
    R CMD INSTALL PopGenome_2.7.5.tar.gz && \
    rm PopGenome_2.7.5.tar.gz

# Verify installation
RUN R -e "stopifnot('PopGenome' %in% rownames(installed.packages()))"

# Set working directory
WORKDIR /home/project

# Copy project files
COPY . /home/project

# Default command
CMD ["R"]

