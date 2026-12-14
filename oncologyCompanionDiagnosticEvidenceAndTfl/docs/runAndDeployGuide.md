# Run and Deploy Guide

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

All commands assume a terminal in the repository home folder.

## Local Mac

1. Install R 4.1 or later (CRAN installer or `brew install r`) and Python 3.10 or later.
2. Install the R packages from an R console:

   ```r
   install.packages(c("data.table", "jsonlite", "digest", "survival", "ggplot2", "officer", "flextable",
                      "knitr", "rmarkdown", "arsenal", "testthat"))
   ```

3. Install the Python packages:

   ```bash
   python3 -m pip install -r requirements.txt
   ```

4. Run the chain:

   ```bash
   Rscript pipelineRunner/runFullPipeline.R
   ```

5. Open `outputs/csr/csrSection14Draft.docx` and `outputs/qc/r/qcIndependentRerun.html`.

Pandoc is optional; RStudio ships it. Without it the R QC log is written as Markdown.

## Visual Studio Code

Install the R extension (REditorSupport) and the Python extension, open the repository home folder with File, Open Folder, and run the commands above in the integrated terminal.

## Containers (AWS, Azure, Google Cloud)

```dockerfile
FROM rocker/r-ver:4.3.3
RUN install2.r --error data.table jsonlite digest survival ggplot2 officer flextable knitr rmarkdown arsenal testthat \
 && apt-get update && apt-get install -y --no-install-recommends python3 python3-pip pandoc \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /work
COPY . /work
RUN python3 -m pip install --break-system-packages -r requirements.txt
CMD ["Rscript", "pipelineRunner/runFullPipeline.R"]
```

- **AWS:** push to ECR and run on AWS Batch or ECS; copy `outputs/` to S3. On SageMaker Studio or EC2, clone and run the Local Mac steps.
- **Azure:** push to Azure Container Registry and run as an Azure Container Apps job with an Azure Files mount for `outputs/`, or clone on an Azure Machine Learning compute instance.
- **Google Cloud:** build with Cloud Build and run as a Cloud Run job, copying `outputs/` to Cloud Storage, or clone on Vertex AI Workbench.

In a regulated deployment the container image itself is the validated environment: tag it, record its digest with the lock manifest, and run production only from tagged images.

## Databricks

Install the R packages as cluster libraries and the Python packages with `%pip install -r requirements.txt`, clone the repository into a Git folder, and from a notebook:

```r
setwd("/Workspace/Users/<you>/oncologyCompanionDiagnosticEvidenceAndTfl")
system("Rscript pipelineRunner/runFullPipeline.R")
```

## Using real study data

Replace stage 01 with the export of the locked clinical database in the domain layout of `docs/analysisDatasetSpecifications.md`, change `lockLabel`, and run from stage 02. Map the CSR bookmarks in `config/tflShells.csv` to the sponsor's CSR template, skip `buildCsrShell()`, and pass the sponsor template to `insertTflsIntoShell()` as the shell.
