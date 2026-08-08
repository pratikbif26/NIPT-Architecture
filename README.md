# 🧬 Clinical NIPT Bioinformatics Architecture

This repository contains the architecture for a modular, containerized clinical bioinformatics pipeline designed to automate Shallow Whole Genome Sequencing (sWGS) processing for Non-Invasive Prenatal Testing (NIPT).

Built strictly on a **Nextflow (DSL2)** orchestration framework, this pipeline ensures high reproducibility, scalability, and robust diagnostic accuracy for clinical cohorts.

## 🚀 Pipeline Architecture & Core Features

- **Nextflow Orchestration:** Completely automated multi-omics workflow utilizing Nextflow (DSL2) for seamless task scheduling and parallel execution.
- **Dual-Parallel Validation:** Implements an advanced cross-validation architecture leveraging **WisecondorX**, **VINIPT**, and **NIPTeR**. This multi-algorithmic approach actively mitigates analytical bias and effectively filters Confined Placental Mosaicism (CPM).
- **Containerized Execution:** Fully encapsulated in Docker, ensuring absolute portability across diverse high-performance computing (HPC) environments and cloud infrastructure.

## 🛠️ DevOps & Dependency Engineering

During the containerization phase, a significant compatibility conflict was identified between the analytical algorithms (WisecondorX requires `scipy >= 1.17`) and standard Python 3.10 baseline images. 

To ensure the utilization of the most current analytical models without sacrificing stability, the entire environment was successfully migrated to a custom **Python 3.12 Dockerized architecture**. This structural upgrade guarantees 100% environment reproducibility and resolves dependency clashes across the bioinformatics stack.

## 💻 Tech Stack
- **Workflow Manager:** Nextflow (DSL2)
- **Containerization:** Docker
- **Data Engineering:** Python (Pandas, Biopython), R (Tidyverse)
- **Genomic Toolsets:** GATK, SAMtools, WisecondorX, VINIPT, NIPTeR
