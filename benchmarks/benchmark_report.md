# GeneWeaver – CPU vs GPU Performance Benchmark Report

## 1. Introduction

This benchmark evaluates the performance of the GeneWeaver genomic alignment engine by comparing CPU-based DNA sequence matching with GPU-accelerated matching using Numba CUDA.

The objective is to understand the performance benefits of parallel GPU processing and the effect of CPU optimization.

## 2. Benchmark Configuration

| Parameter | Value |
|---|---|
| Project | GeneWeaver |
| Programming language | Python |
| GPU programming | Numba CUDA |
| GPU used | NVIDIA Tesla T4 |
| GPU memory | 15 GB |
| Genome length | 500,000 bases |
| Guide sequence length | 20 bases |
| Guide match position | 10,000 |
| Number of benchmark runs for optimized comparison | 5 |

The genome was generated using NumPy with a fixed random seed to make the experiment reproducible.

## 3. Initial CPU vs GPU Benchmark

The first experiment compared a basic Python CPU implementation against the GPU implementation.

### Results

| Metric | Basic Python CPU | GPU |
|---|---:|---:|
| Execution time | 0.891321 seconds | 0.004249 seconds |
| Matching positions | 10000 | 10000 |

**Reported speedup: 209.75x**

The GPU implementation completed the test significantly faster than the basic Python implementation.

However, this comparison uses a non-optimized CPU implementation.

## 4. Optimized CPU vs GPU Benchmark

A second experiment used Numba JIT compilation to optimize the CPU alignment loop.

The median execution time was calculated from five runs.

### Results

| Metric | Optimized CPU | GPU |
|---|---:|---:|
| Median execution time | 0.006142 seconds | 0.005349 seconds |
| Matching positions | 10000 | 10000 |

**Speedup calculation:**

Speedup = CPU execution time / GPU execution time

Speedup = 0.006142 / 0.005349

**Measured speedup = approximately 1.15x**

The optimized CPU implementation significantly reduced the performance difference between CPU and GPU.

## 5. Performance Analysis

The experiments demonstrate the following:

1. GPU acceleration can provide substantial improvements over a basic, non-optimized Python implementation.
2. CPU optimization using Numba can significantly improve execution speed.
3. GPU memory transfers and kernel-launch overhead can affect performance for smaller workloads.
4. The GPU advantage depends on genome size, implementation efficiency and hardware.
5. Both implementations returned the same matching position in the benchmark.

## 6. Benchmark Observations

The initial benchmark reported approximately 209.75x speedup compared with basic Python.

After CPU optimization, the measured GPU speedup was approximately 1.15x.

Therefore, the optimized comparison is the more appropriate measurement when evaluating CPU and GPU performance fairly.

These results are specific to the tested environment and workload. They do not guarantee the same speedup for larger genomes or other hardware.

## 7. Limitations

- The benchmark used a synthetic genome rather than a complete human reference genome.
- The test used one guide sequence.
- Results depend on the CPU, GPU, memory transfer and software environment.
- The benchmark does not establish a universal 100x speedup.
- Further testing is required with larger datasets and biologically validated CRISPR alignment workloads.

## 8. Future Improvements

- Benchmark larger genomic datasets.
- Optimize CUDA memory transfers.
- Improve GPU thread utilization.
- Compare multiple guide sequences.
- Evaluate different chunk sizes.
- Integrate distributed processing with GPU execution.
- Generate performance graphs for different genome sizes.

## 9. Conclusion

The GeneWeaver benchmark demonstrates that GPU acceleration can outperform a basic Python implementation.

However, comparison with an optimized CPU implementation shows a smaller speedup of approximately 1.15x for the tested workload.

Further optimization and larger-scale experiments are necessary to evaluate the full potential of GPU-accelerated CRISPR alignment.

---

**Project:** GeneWeaver – GPU-Accelerated CRISPR Alignment Engine

**Repository:** https://github.com/Srilakshmi318/GeneWeaver-GPU-Accelerated-CRISPR-Alignment-Engine