# GeneWeaver-GPU-Accelerated-CRISPR-Alignment-Engine
# GeneWeaver – GPU-Accelerated CRISPR Alignment Engine

## Project Overview

GeneWeaver is a GPU-accelerated genomic alignment engine designed to identify potential CRISPR off-target sequences in FASTA genome data.

The project combines Python-based sequence processing, CPU alignment, Numba CUDA kernels, Dask task scheduling and a Textual terminal dashboard.

The goal is to explore how parallel computing and GPU acceleration can improve genomic sequence scanning.

## Key Features

- FASTA genome parsing.
- DNA sequence chunking with overlap.
- CPU-based sequence alignment.
- CRISPR guide matching with mismatch tolerance.
- Simplified SpCas9 NGG PAM recognition.
- Forward and reverse strand scanning prototype.
- Numba CUDA-based GPU alignment.
- Dask-based distributed CPU task scheduling.
- Textual terminal dashboard.
- CPU and GPU performance benchmarking.
- Unit testing.

## Technologies Used

| Technology | Purpose |
|---|---|
| Python 3.12 | Main programming language |
| NumPy | Numerical operations |
| Numba | CPU and CUDA acceleration |
| Biopython | Biological sequence library dependency |
| Dask | Distributed task scheduling |
| Textual | Terminal dashboard |
| Matplotlib | Visualization |
| Pytest | Testing |

Note: The current FASTA parser uses a pure Python implementation because of a local Windows library-loading restriction.

## Project Structure

```text
GeneWeaver/
│
├── config.py
├── main.py
├── README.md
├── requirements.txt
│
├── benchmarks/
│
├── dashboard/
│   ├── app.py
│   └── widgets.py
│
├── data/
│   ├── input/
│   └── output/
│
├── src/
│   ├── benchmark.py
│   ├── chunker.py
│   ├── cpu_engine.py
│   ├── distributed.py
│   ├── gpu_engine.py
│   ├── parser.py
│   └── scoring.py
│
└── tests/
    ├── test_cpu.py
    ├── test_gpu.py
    └── test_parser.py
```

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/Srilakshmi318/GeneWeaver-GPU-Accelerated-CRISPR-Alignment-Engine.git
```

### 2. Navigate to the project

```bash
cd GeneWeaver-GPU-Accelerated-CRISPR-Alignment-Engine
```

### 3. Create a virtual environment

```bash
python -m venv venv
```

### 4. Activate the environment on Windows

```powershell
.\venv\Scripts\Activate.ps1
```

### 5. Install dependencies

```bash
python -m pip install -r requirements.txt
```

## Running the Application

Place your FASTA genome file inside:

```text
data/input/sample_genome.fasta
```

Run the main application:

```bash
python main.py
```

The application reads the FASTA file, processes chromosome sequences, performs CPU-based guide alignment and displays matching positions.

### Running the Terminal Dashboard

```bash
python dashboard/app.py
```

### Running the Dask Scheduler

The distributed scheduler can be tested using the functions in `src/distributed.py`.

## GPU Execution

The GPU engine uses Numba CUDA kernels.

A compatible NVIDIA GPU and CUDA environment are required for actual GPU execution.

The local development laptop uses Intel Iris Xe graphics, so CUDA execution and GPU testing are performed separately using Google Colab with an NVIDIA Tesla T4 GPU.

GPU test command:

```bash
python -m unittest tests.test_gpu -v
```

Run this test in an environment where CUDA is available.

## Testing

Run all local unit tests:

```bash
python -m unittest discover -s tests -v
```

Current local test results:

- CPU engine: 5 tests passed.
- FASTA parser: 3 tests passed.
- GPU engine: 2 tests skipped because local CUDA is unavailable.
- Total: 10 tests, 8 passed, 2 skipped, 0 failed.

## Performance Benchmark

A preliminary benchmark was conducted using a randomly generated DNA genome of 500,000 bases and a 20-base guide sequence.

### Initial comparison

| Metric | Result |
|---|---:|
| Basic Python CPU time | 0.891321 seconds |
| GPU median time | 0.004249 seconds |
| Reported speedup | 209.75x |

This comparison uses a basic Python CPU implementation.

### Optimized CPU comparison

| Metric | Result |
|---|---:|
| Optimized CPU median time | 0.006142 seconds |
| GPU median time | 0.005349 seconds |
| Reported speedup | 1.15x |

Both implementations identified the same matching position: 10000.

The results demonstrate that benchmark performance depends on CPU optimization, genome size, GPU transfer overhead, compilation and execution environment.

The measured results are preliminary and should not be treated as a universal performance guarantee.

## Current Implementation Status

| Module | Status |
|---|---|
| FASTA parser | Implemented |
| DNA chunker | Implemented |
| CPU alignment | Implemented |
| PAM scoring prototype | Implemented |
| Forward/reverse scanning prototype | Implemented |
| CUDA GPU engine | Implemented and tested in Colab |
| Dask scheduler | Implemented and locally tested |
| Textual dashboard | Basic dashboard implemented |
| Main application | Integrated |
| Unit tests | Local tests successful |

## Limitations and Future Improvements

- Improve biological accuracy of CRISPR off-target prediction.
- Add comprehensive guide-specific PAM and scoring validation.
- Improve GPU kernel performance for large genomic datasets.
- Integrate Dask with multi-GPU execution.
- Add real-time scanning progress and GPU monitoring to the dashboard.
- Improve large FASTA file handling and memory management.
- Add comprehensive benchmark reports and visualizations.
- Validate results against established CRISPR off-target datasets.

The current implementation is a research and learning prototype, not a clinically validated CRISPR prediction system.

## Author

GeneWeaver – GPU-Accelerated CRISPR Alignment Engine

**GitHub Repository:**

https://github.com/Srilakshmi318/GeneWeaver-GPU-Accelerated-CRISPR-Alignment-Engine

## 10. Performance Benchmark

GeneWeaver was tested using a synthetic genome of 500,000 bases and a 20-base guide sequence on an NVIDIA Tesla T4 GPU.

### CPU vs GPU Comparison

| Implementation | Execution Time |
|---|---:|
| Basic Python CPU | 0.891321 seconds |
| GPU | 0.004249 seconds |
| Optimized CPU (Numba) | 0.006142 seconds |
| GPU (optimized comparison) | 0.005349 seconds |

- Speedup over basic Python CPU: 209.75x
- Speedup over optimized CPU: approximately 1.15x

### Benchmark Graph

![GeneWeaver Benchmark Comparison](benchmarks/benchmark_comparison.png)

### Detailed Benchmark Report

See [Benchmark Report](benchmarks/benchmark_report.md) for the methodology, results, observations and limitations.