# Run and Deploy Guide

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

All commands assume the terminal is open in the repository home folder, the folder that holds `README.md`.

## Local Mac

1. Install R 4.1 or later from CRAN (cran.r-project.org) or with Homebrew (`brew install r`).
2. Install the packages once from an R console:

   ```r
   install.packages(c("data.table", "jsonlite", "digest", "survival", "ggplot2", "officer", "flextable", "testthat"))
   ```

3. Run the full pipeline:

   ```bash
   Rscript pipelineRunner/runFullPipeline.R
   ```

4. Open `outputs/report/rareNeurologyEpidemiologyTflReport.docx`.

Memory use peaks at just under 1 GB in stage 02. The full run takes about two minutes.

## Visual Studio Code

1. Install the R extension (REditorSupport) and, optionally, the `languageserver` R package for code navigation.
2. Open the repository home folder with File, Open Folder.
3. Run the commands above in the integrated terminal. The terminal opens in the repository home folder by default.

## AWS

Run the pipeline in a container on any compute service. A minimal image uses the `rocker/r-ver` base:

```dockerfile
FROM rocker/r-ver:4.3.3
RUN install2.r --error data.table jsonlite digest survival ggplot2 officer flextable testthat
WORKDIR /work
COPY . /work
CMD ["Rscript", "pipelineRunner/runFullPipeline.R"]
```

- **EC2 or SageMaker Studio:** clone the repository and run the commands from the Local Mac section.
- **AWS Batch:** push the image to ECR, define a job with 2 vCPU and 4 GB memory, and copy `outputs/` to S3 at the end of the job.
- **Licensed data:** replace stage 01 with an extract from the governed store (for example Redshift or S3) into `data/rawVendorExtracts/<source>/` in the same layout, and keep `data/` on an encrypted volume inside the approved environment.

## Azure

- **Azure Machine Learning compute instance:** clone the repository in the terminal and run the Local Mac commands.
- **Azure Container Instances or Container Apps jobs:** build the image above, push it to Azure Container Registry, and mount an Azure Files share for `outputs/`.

## Google Cloud

- **Vertex AI Workbench (R kernel):** clone the repository in the terminal and run the Local Mac commands.
- **Cloud Run jobs:** build the image above with Cloud Build, run it as a job, and copy `outputs/` to Cloud Storage.

## Databricks

1. Create a cluster and install the R packages listed above as cluster libraries (CRAN source).
2. Clone the repository into a Databricks Git folder.
3. In a notebook attached to the cluster, set the working directory to the repository home folder and call the runner:

   ```r
   setwd("/Workspace/Users/<you>/rareNeurologyClaimsEpidemiology")
   system("Rscript pipelineRunner/runFullPipeline.R")
   ```

4. For licensed data held in Unity Catalog, write each source table to `data/rawVendorExtracts/<source>/` as CSV in the expected layout before stage 02, or replace the adapter's `readExtract()` with a Spark read through `sparklyr`.

## Moving from synthetic to licensed data

1. Set `freezeLabel` in `config/studyParameters.json` to a new value.
2. Skip stage 01. Place extracts in `data/rawVendorExtracts/<source>/` in the layouts described in `docs/dataSourceProfiles.md`, or write a new adapter in `R/vendorLayoutAdapters.R`.
3. Confirm every code in `config/phenotypeCodeLists.csv` and `config/therapyCodeCrosswalk.csv` against current code sets, and replace the synthetic NDC and HCPCS codes with real ones.
4. Run from stage 02:

   ```bash
   Rscript stage02_standardizationAndDataQuality/standardizeAndCheckDataQuality.R
   Rscript stage03_dataFreeze/freezeAnalysisDataset.R
   Rscript pipelineRunner/runFullPipeline.R --from=4
   ```

5. Remove the simulation truth check (T04) from stage 04 and stage 07, since licensed data have no truth file.
