# Architecture

**Author:** Mulu Ayele, PhD - Statistical Genetics/Genomics; MSc Computer Science, AI/ML track

```mermaid
flowchart LR
  S1[Stage 01 synthetic files in public formats] -.optional.-> R[(data/rawPublicStyle or downloaded public files)]
  R --> L[publicFileLoaders]
  L --> S2[Stage 02 FAERS deduplication and names]
  S2 --> S3[Stage 03 disproportionality and timing]
  L --> S4[Stage 04 approval timelines]
  L --> S5[Stage 05 trial landscape]
  S3 --> S6[Stage 06 evidence brief]
  S4 --> S6
  S5 --> S6
```

## Design decisions

- **Loaders read the public formats.** The synthetic files are written in the formats of the real releases, so the analysis code never knows which it is reading. Moving to real data is a configuration change.
- **Two signal criteria side by side.** The Evans criteria are simple and widely used; the information component shrinks estimates for rare pairs and tends to detect earlier. Showing both lets a safety physician see where they disagree.
- **Sustained, not first, crossing.** Signal timing is reported from the quarter after which the criterion holds in every later quarter, so a transient early flag on a handful of reports is not reported as detection.
- **Simulation truth stays out of the analysis.** `config/seededSignals.csv` is read by the simulation and by the labelled simulation check only.
