#!/usr/bin/env python3
"""
Variant calling pipeline for favipiravir SARS-CoV-2 study.
Maps reads to reference, calculates base frequencies, and calls mutations
present in samples (>2%) but not in the strain reference (<1%).
"""

import os
import sys
import subprocess
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import pysam

REFERENCE = "reference.fasta"
DATA_DIR = "sra_data"
RESULTS_DIR = "results"
STRAIN_SAMPLE = "SRR12445037"  # The reference strain

# Sample metadata
SAMPLES = {
    "SRR12445029": "Hamster_114",
    "SRR12445030": "Hamster_113",
    "SRR12445031": "Hamster_100",
    "SRR12445032": "Hamster_99",
    "SRR12445033": "Hamster_98",
    "SRR12445034": "Hamster_97",
    "SRR12445035": "Hamster_96",
    "SRR12445036": "Hamster_95",
    "SRR12445037": "Strain",
    "SRR12445038": "Hamster_116",
    "SRR12445039": "Hamster_115",
    "SRR12445040": "Hamster_94",
    "SRR12445041": "Hamster_93",
}


def run_cmd(cmd, desc=""):
    """Run a shell command."""
    print(f"  {desc}..." if desc else f"  Running: {cmd[:50]}...")
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  ERROR: {result.stderr}")
        return False
    return True


def map_sample(srr_id):
    """Map a FASTQ file to the reference genome."""
    fastq_gz = f"{DATA_DIR}/{srr_id}.fastq.gz"
    fastq = f"{DATA_DIR}/{srr_id}.fastq"
    bam = f"{RESULTS_DIR}/{srr_id}.bam"

    if os.path.exists(bam):
        print(f"  BAM exists, skipping mapping")
        return bam

    # Check for gzipped or uncompressed FASTQ
    if os.path.exists(fastq_gz):
        fastq = fastq_gz
    elif not os.path.exists(fastq):
        print(f"  FASTQ not found: {fastq_gz} or {fastq}")
        return None

    # BWA MEM for mapping, pipe to samtools for sorting
    cmd = f"bwa mem -t 4 {REFERENCE} {fastq} 2>/dev/null | samtools sort -o {bam} - && samtools index {bam}"
    if not run_cmd(cmd, "Mapping and sorting"):
        return None

    return bam


def save_frequencies(frequencies, tsv_path):
    """Save base frequencies to TSV file."""
    with open(tsv_path, 'w') as f:
        f.write("position\tA\tC\tG\tT\ttotal\n")
        for pos in sorted(frequencies.keys()):
            d = frequencies[pos]
            f.write(f"{pos}\t{d['A']}\t{d['C']}\t{d['G']}\t{d['T']}\t{d['total']}\n")


def load_frequencies(tsv_path):
    """Load base frequencies from TSV file."""
    frequencies = {}
    with open(tsv_path) as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split('\t')
            pos = int(parts[0])
            frequencies[pos] = {
                'A': int(parts[1]),
                'C': int(parts[2]),
                'G': int(parts[3]),
                'T': int(parts[4]),
                'total': int(parts[5])
            }
    return frequencies


def parse_mpileup_bases(ref_base, bases_str):
    """Parse mpileup bases string and count A, C, G, T."""
    counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0}
    ref_base = ref_base.upper()

    i = 0
    while i < len(bases_str):
        c = bases_str[i]
        if c == '^':  # start of read, skip next char (mapping quality)
            i += 2
            continue
        elif c == '$':  # end of read
            i += 1
            continue
        elif c in '.,':  # match to reference
            if ref_base in counts:
                counts[ref_base] += 1
            i += 1
        elif c in 'ACGTacgt':
            counts[c.upper()] += 1
            i += 1
        elif c in '+-':  # indel
            i += 1
            # parse the length
            length_str = ''
            while i < len(bases_str) and bases_str[i].isdigit():
                length_str += bases_str[i]
                i += 1
            if length_str:
                i += int(length_str)  # skip the indel bases
        elif c == '*':  # deletion
            i += 1
        else:
            i += 1

    return counts


def get_base_frequencies(bam_path, tsv_path):
    """
    Calculate base frequencies at each position from a BAM file using samtools mpileup.
    If TSV exists, load from there instead.
    Returns dict: {position: {'A': count, 'C': count, 'G': count, 'T': count, 'total': count}}
    """
    # Check if frequencies TSV already exists
    if os.path.exists(tsv_path):
        print(f"  Loading frequencies from {tsv_path}")
        return load_frequencies(tsv_path)

    frequencies = {}

    # Run samtools mpileup
    cmd = f"samtools mpileup -Q 20 -q 20 -f {REFERENCE} {bam_path}"
    proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    for line in proc.stdout:
        parts = line.strip().split('\t')
        if len(parts) < 5:
            continue

        pos = int(parts[1])
        ref_base = parts[2].upper()
        depth = int(parts[3])
        bases_str = parts[4] if len(parts) > 4 else ''

        if depth == 0:
            continue

        counts = parse_mpileup_bases(ref_base, bases_str)
        total = sum(counts.values())

        if total > 0:
            frequencies[pos] = {
                'A': counts['A'],
                'C': counts['C'],
                'G': counts['G'],
                'T': counts['T'],
                'total': total
            }

    proc.wait()

    # Save to TSV for future use
    print(f"  Saving frequencies to {tsv_path}")
    save_frequencies(frequencies, tsv_path)

    return frequencies


def get_reference_sequence():
    """Read the reference genome sequence."""
    ref_seq = ""
    with open(REFERENCE) as f:
        for line in f:
            if not line.startswith(">"):
                ref_seq += line.strip().upper()
    return ref_seq


def call_mutations(sample_freq, strain_freq, ref_seq, min_sample_freq=0.02, max_strain_freq=0.01, min_depth=10):
    """
    Call mutations that are:
    - Present in sample at >min_sample_freq (default 5%)
    - Present in strain at <max_strain_freq (default 1%)
    - Have sufficient depth (default 10 reads)

    Returns list of mutations in format "G123A" (ref_base + position + alt_base)
    """
    mutations = []

    # Get all positions covered in sample
    all_positions = set(sample_freq.keys())

    for pos in sorted(all_positions):
        sample_data = sample_freq[pos]
        strain_data = strain_freq.get(pos, {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'total': 0})

        # Skip if insufficient depth
        if sample_data['total'] < min_depth:
            continue

        # Get reference base at this position
        if pos <= len(ref_seq):
            ref_base = ref_seq[pos - 1]
        else:
            continue

        # Check each alternate base
        for alt_base in 'ACGT':
            if alt_base == ref_base:
                continue

            # Calculate frequencies
            sample_alt_freq = sample_data[alt_base] / sample_data['total'] if sample_data['total'] > 0 else 0
            strain_alt_freq = strain_data[alt_base] / strain_data['total'] if strain_data['total'] > 0 else 0

            # Call mutation if present in sample but not in strain
            if sample_alt_freq >= min_sample_freq and strain_alt_freq < max_strain_freq:
                mutation = f"{ref_base}{pos}{alt_base}"
                freq_str = f"{sample_alt_freq*100:.1f}%"
                mutations.append((mutation, sample_alt_freq, sample_data['total']))

    return mutations


def process_sample(srr_id):
    """Map and calculate frequencies for a single sample. Returns (srr_id, success)."""
    sample_name = SAMPLES.get(srr_id, srr_id)
    tsv_path = f"{RESULTS_DIR}/{srr_id}_frequencies.tsv"

    # Skip if TSV already exists
    if os.path.exists(tsv_path):
        print(f"  {sample_name}: frequencies TSV exists, skipping")
        return (srr_id, True)

    print(f"  {sample_name}: mapping...")
    bam = map_sample(srr_id)
    if not bam:
        print(f"  {sample_name}: FAILED - no BAM")
        return (srr_id, False)

    print(f"  {sample_name}: calculating frequencies...")
    get_base_frequencies(bam, tsv_path)
    print(f"  {sample_name}: DONE")
    return (srr_id, True)


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)

    # Get reference sequence
    print("Loading reference sequence...")
    ref_seq = get_reference_sequence()
    print(f"  Reference length: {len(ref_seq)} bp")

    # Process all samples in parallel (mapping + frequency calculation)
    print(f"\nProcessing all samples in parallel...")
    all_srr_ids = list(SAMPLES.keys())

    with ProcessPoolExecutor(max_workers=6) as executor:
        futures = {executor.submit(process_sample, srr_id): srr_id for srr_id in all_srr_ids}
        for future in as_completed(futures):
            srr_id = futures[future]
            try:
                future.result()
            except Exception as e:
                print(f"  {srr_id}: ERROR - {e}")

    # Load strain frequencies
    print(f"\nLoading strain frequencies...")
    strain_tsv = f"{RESULTS_DIR}/{STRAIN_SAMPLE}_frequencies.tsv"
    if not os.path.exists(strain_tsv):
        print("ERROR: Strain frequencies not found")
        sys.exit(1)
    strain_freq = load_frequencies(strain_tsv)
    print(f"  Strain has coverage at {len(strain_freq)} positions")

    # Call mutations for each sample
    print(f"\nCalling mutations...")
    results = {}

    for srr_id, sample_name in SAMPLES.items():
        if srr_id == STRAIN_SAMPLE:
            continue

        sample_tsv = f"{RESULTS_DIR}/{srr_id}_frequencies.tsv"
        if not os.path.exists(sample_tsv):
            print(f"  {sample_name}: no frequencies, skipping")
            continue

        sample_freq = load_frequencies(sample_tsv)
        mutations = call_mutations(sample_freq, strain_freq, ref_seq)
        results[sample_name] = mutations

        print(f"  {sample_name}: {len(mutations)} mutations")
        if mutations:
            for mut, freq, depth in mutations[:3]:
                print(f"    {mut} ({freq*100:.1f}%, depth={depth})")
            if len(mutations) > 3:
                print(f"    ... and {len(mutations) - 3} more")

    # Write results
    output_file = f"{RESULTS_DIR}/mutations.tsv"
    print(f"\nWriting results to {output_file}...")

    with open(output_file, 'w') as f:
        f.write("Sample\tMutation\tFrequency\tDepth\n")
        for sample_name, mutations in sorted(results.items()):
            for mut, freq, depth in mutations:
                f.write(f"{sample_name}\t{mut}\t{freq*100:.1f}%\t{depth}\n")

    # Also write a summary
    summary_file = f"{RESULTS_DIR}/mutation_summary.txt"
    with open(summary_file, 'w') as f:
        f.write("Mutation calls: present in sample (>2%) but not in strain (<1%)\n")
        f.write("=" * 60 + "\n\n")
        for sample_name, mutations in sorted(results.items()):
            mut_list = [m[0] for m in mutations]
            f.write(f"{sample_name}: {', '.join(mut_list) if mut_list else 'No mutations'}\n")

    # Write combined unique mutations
    combined_file = f"{RESULTS_DIR}/mutations_combined.txt"
    all_mutations = set()
    for mutations in results.values():
        for mut, freq, depth in mutations:
            all_mutations.add(mut)
    with open(combined_file, 'w') as f:
        f.write(','.join(sorted(all_mutations)))

    print(f"Summary written to {summary_file}")
    print(f"Combined mutations written to {combined_file}")
    print("\nDone!")


if __name__ == "__main__":
    main()
