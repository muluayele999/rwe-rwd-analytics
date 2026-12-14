# Run and Deploy Guide

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

All commands assume a terminal in the repository home folder.

## Local Mac and Visual Studio Code

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 pipelineRunner/runFullPipeline.py
```

In Visual Studio Code, open the repository home folder with File, Open Folder, select the `.venv` interpreter and use the integrated terminal. The brief is `outputs/brief/regulatoryEvidenceBrief.docx`.

A full set of real FAERS quarters is several gigabytes; allow 8 to 16 GB of memory for ten or more quarters, or run quarter by quarter.

## Containers (AWS, Azure, Google Cloud)

```dockerfile
FROM python:3.12-slim
WORKDIR /work
COPY . /work
RUN pip install --no-cache-dir -r requirements.txt
CMD ["python", "pipelineRunner/runFullPipeline.py"]
```

- **AWS:** keep the public files in S3, sync them into the container before the run, and run on AWS Batch or ECS; copy `outputs/` back to S3. A scheduled job can refresh each quarter after the FAERS release.
- **Azure:** Azure Container Apps job with an Azure Files mount for the source files and outputs.
- **Google Cloud:** Cloud Run job with a Cloud Storage FUSE mount.

## Databricks

Store the public files in a Unity Catalog volume, clone the repository into a Git folder, install with `%pip install -r requirements.txt`, set the source folders in `config/studyParameters.json` to the volume paths, and run:

```python
import os, subprocess
os.chdir("/Workspace/Users/<you>/regulatorySafetyAndTrialIntelligence")
subprocess.run(["python", "stage02_faersPreparation/deduplicateAndStandardizeFaers.py"], check=True)
```

then stages 03 to 06 the same way. For many quarters, the pair counting in stage 03 moves naturally to Spark group-bys.
