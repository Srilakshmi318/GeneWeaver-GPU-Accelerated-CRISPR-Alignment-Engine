
import numpy as np
import time
from numba import cuda


# Shared-memory CUDA kernel.
# Each CUDA block loads the guide RNA/DNA sequence into shared memory
# so its threads can reuse it while checking different genome positions.

@cuda.jit
def crispr_shared_kernel(
    genome,
    guide,
    max_mismatches,
    positions,
    strands,
    mismatch_counts,
    penalties
):
    # Shared memory: supports guide sequences up to 32 bases.
    shared_guide = cuda.shared.array(shape=32, dtype=np.uint8)

    tid = cuda.threadIdx.x
    guide_length = guide.size

    # Cooperatively copy the guide into shared memory.
    for i in range(tid, guide_length, cuda.blockDim.x):
        shared_guide[i] = guide[i]

    # All threads must finish loading before any thread continues.
    cuda.syncthreads()

    idx = cuda.grid(1)

    genome_length = genome.size
    total = genome_length - guide_length - 2

    if idx >= total:
        return

    # ---------------------------------
    # Forward strand: target followed by NGG
    # ---------------------------------
    pam_start = idx + guide_length

    if (
        genome[pam_start + 1] == 71
        and genome[pam_start + 2] == 71
    ):
        mismatches = 0
        penalty = 0

        for j in range(guide_length):
            if genome[idx + j] != shared_guide[j]:
                mismatches += 1

                if j >= guide_length - 10:
                    penalty += 2
                else:
                    penalty += 1

        if mismatches <= max_mismatches:
            positions[idx] = idx
            strands[idx] = 1
            mismatch_counts[idx] = mismatches
            penalties[idx] = penalty

    # ---------------------------------
    # Reverse strand: CCN followed by target
    # ---------------------------------
    if genome[idx] == 67 and genome[idx + 1] == 67:
        target_start = idx + 3

        mismatches = 0
        penalty = 0

        for j in range(guide_length):
            genome_base = genome[target_start + j]

            # Compare with reverse-complement guide base.
            guide_base = shared_guide[guide_length - 1 - j]

            if guide_base == 65:
                expected = 84
            elif guide_base == 84:
                expected = 65
            elif guide_base == 67:
                expected = 71
            else:
                expected = 67

            if genome_base != expected:
                mismatches += 1

                if j >= guide_length - 10:
                    penalty += 2
                else:
                    penalty += 1

        if mismatches <= max_mismatches:
            output_index = total + idx

            positions[output_index] = target_start
            strands[output_index] = -1
            mismatch_counts[output_index] = mismatches
            penalties[output_index] = penalty


def scan_crispr_gpu_shared(genome_sequence, guide_sequence, max_mismatches=2):
    """
    Scan a DNA genome using a CUDA shared-memory kernel.

    Returns:
        results: list of matching target dictionaries
        elapsed: execution time in seconds
    """

    if not cuda.is_available():
        raise RuntimeError(
            "CUDA GPU is not available. Run this code in Google Colab "
            "with a GPU runtime."
        )

    genome_sequence = genome_sequence.upper()
    guide_sequence = guide_sequence.upper()

    valid_bases = set("ACGT")

    if not genome_sequence or not guide_sequence:
        raise ValueError("Genome and guide sequences cannot be empty.")

    if set(genome_sequence) - valid_bases:
        raise ValueError("Genome must contain only A, C, G, and T.")

    if set(guide_sequence) - valid_bases:
        raise ValueError("Guide must contain only A, C, G, and T.")

    if len(guide_sequence) > 32:
        raise ValueError("Shared-memory version supports guide lengths up to 32.")

    if max_mismatches < 0:
        raise ValueError("max_mismatches cannot be negative.")

    genome = np.frombuffer(genome_sequence.encode("ascii"), dtype=np.uint8)
    guide = np.frombuffer(guide_sequence.encode("ascii"), dtype=np.uint8)

    genome_length = len(genome)
    guide_length = len(guide)

    total = genome_length - guide_length - 2

    if total <= 0:
        return [], 0.0

    start_time = time.perf_counter()

    d_genome = cuda.to_device(genome)
    d_guide = cuda.to_device(guide)

    output_size = 2 * total

    d_positions = cuda.to_device(
        np.full(output_size, -1, dtype=np.int32)
    )
    d_strands = cuda.to_device(
        np.zeros(output_size, dtype=np.int32)
    )
    d_mismatch_counts = cuda.to_device(
        np.full(output_size, -1, dtype=np.int32)
    )
    d_penalties = cuda.to_device(
        np.zeros(output_size, dtype=np.int32)
    )

    threads_per_block = 128
    blocks_per_grid = (total + threads_per_block - 1) // threads_per_block

    crispr_shared_kernel[blocks_per_grid, threads_per_block](
        d_genome,
        d_guide,
        max_mismatches,
        d_positions,
        d_strands,
        d_mismatch_counts,
        d_penalties
    )

    cuda.synchronize()

    positions = d_positions.copy_to_host()
    strands = d_strands.copy_to_host()
    mismatch_counts = d_mismatch_counts.copy_to_host()
    penalties = d_penalties.copy_to_host()

    elapsed = time.perf_counter() - start_time

    results = []

    for i in range(output_size):
        if mismatch_counts[i] < 0:
            continue

        position = int(positions[i])
        strand = "+" if strands[i] == 1 else "-"

        target = genome_sequence[position:position + guide_length]

        if strand == "+":
            pam = genome_sequence[
                position + guide_length:position + guide_length + 3
            ]
        else:
            pam = genome_sequence[position - 3:position]

        mismatch_positions = []

        if strand == "+":
            for j in range(guide_length):
                if target[j] != guide_sequence[j]:
                    mismatch_positions.append(j)
        else:
            reverse_complement_target = target.translate(
                str.maketrans("ACGT", "TGCA")
            )[::-1]

            for j in range(guide_length):
                if reverse_complement_target[j] != guide_sequence[j]:
                    mismatch_positions.append(j)

        results.append({
            "position": position,
            "strand": strand,
            "target": target,
            "pam": pam,
            "mismatches": int(mismatch_counts[i]),
            "mismatch_positions": mismatch_positions,
            "penalty": int(penalties[i])
        })

    return results, elapsed
