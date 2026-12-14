# Run and Deploy Guide

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

All commands assume a terminal in the repository home folder.

## Local Mac

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 pipelineRunner/runFullPipeline.py
```

Open `outputs/report/comparativeEffectivenessReport.docx`. Peak memory is about 0.5 GB.

## Visual Studio Code

Install the Python extension, open the repository home folder with File, Open Folder, select the `.venv` interpreter, and run the commands above in the integrated terminal.

## Containers (AWS, Azure, Google Cloud)

```dockerfile
FROM python:3.12-slim
WORKDIR /work
COPY . /work
RUN pip install --no-cache-dir -r requirements.txt
CMD ["python", "pipelineRunner/runFullPipeline.py"]
```

- **AWS:** push to ECR; run on AWS Batch or ECS with 2 vCPU and 4 GB; copy `outputs/` to S3. SageMaker Studio: clone and run the Local Mac commands.
- **Azure:** push to Azure Container Registry and run as an Azure Container Apps job, or clone on an Azure Machine Learning compute instance.
- **Google Cloud:** build with Cloud Build and run as a Cloud Run job, or clone on Vertex AI Workbench.

## Databricks

Clone into a Git folder, install with `%pip install -r requirements.txt`, then in a notebook cell:

```python
import os, subprocess
os.chdir("/Workspace/Users/<you>/respiratoryAndLupusComparativeEffectiveness")
subprocess.run(["python", "pipelineRunner/runFullPipeline.py"], check=True)
```

For licensed data in Unity Catalog, write the claims, labs and notes tables to `data/rawClaimsAndNotes/` in the column layout stage 01 produces, skip stage 01, and run stages 02 to 07. Clinical notes must stay inside the approved environment; the NLP runs locally and sends no text anywhere.
