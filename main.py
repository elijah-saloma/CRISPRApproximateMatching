#!/usr/bin/env python3

from pathlib import Path
import argparse
import csv
import time
import tracemalloc

from algorithms import (
    metrics,
    build_kmer_index,
    kmerindexing,
    hamming_distance,
    hmm_viterbi,
)


# Run the experiment only when this file is executed directly.
if __name__ == "__main__":

    # ===== Terminal Arguments =====
    # Select the number of arrays and enable performance measurements as needed.
    parser = argparse.ArgumentParser(
        description="Run the CRISPR extraction methods on the first N CSV arrays."
    )

    parser.add_argument(
        "count",
        type=int,
        nargs="?",
        help="Number of arrays to process; omit to process all arrays.",
    )

    parser.add_argument(
        "--time",
        action="store_true",
        help="Measure runtime. Run without --space to avoid memory-tracing overhead.",
    )

    parser.add_argument(
        "--space",
        action="store_true",
        help="Measure peak Python memory with tracemalloc.",
    )

    parser.add_argument(
        "--csv",
        type=Path,
        default=Path(__file__).resolve().parent
        / "big_data"
        / "supplementary_crispr_array_complete_data.csv",
        help="CSV path (default: big_data beside main.py).",
    )

    args = parser.parse_args()

    # Reject nonpositive counts before loading and processing the data.
    if args.count is not None and args.count < 1:
        parser.error("The number of arrays must be at least 1.")

    # ===== Big Data Loading w/ KMER & Mismatch Tolerance Hamming Distance =====
    path = args.csv

    # Read named CSV columns. utf-8-sig also accepts a UTF-8 byte-order mark.
    with open(path, newline="", encoding="utf-8-sig") as file:
        arrays = list(csv.DictReader(file))

    # Select the first N rows in CSV order. A count of None keeps every row.
    # The same selected arrays are used for all three methods.
    arrays = arrays[:args.count]

    # Prevent an empty selection from reaching the metric-average divisions.
    if not arrays:
        parser.error("The CSV contains no arrays to process.")

    print("Processing " + str(len(arrays)) + " arrays", flush=True)

    # ===== Metric Totals =====
    # Accumulate each metric separately, then divide by the processed array count.
    globalPrecisionKMER = 0
    globalRecallKMER = 0
    globalJaccardKMER = 0
    globalF1KMER = 0

    # Keep separate totals for the ten Hamming tolerances: 0%, 10%, ..., 90%.
    for mismatchTolerance in range(10):
        globals()["globalPrecisionHD_" + str(mismatchTolerance)] = 0
        globals()["globalRecallHD_" + str(mismatchTolerance)] = 0
        globals()["globalJaccardHD_" + str(mismatchTolerance)] = 0
        globals()["globalF1HD_" + str(mismatchTolerance)] = 0

    # ===== Plot Data =====
    # Keep each array's repeat mismatch percentage paired with its F1 score.
    kmer_mismatch_percent = []
    kmer_f1_percent = []

    hd_mismatch_percent = {
        t: [] for t in range(0, 100, 10)
    }

    hd_f1_percent = {
        t: [] for t in range(0, 100, 10)
    }

    # Store the accession and array index in processing order.
    # This list is not used to label the current plots.
    plot_array_ids = []

    # ===== Runtime Totals =====
    total_kmer_time = 0
    total_hd_time = {t: 0 for t in range(0, 100, 10)}

    # ===== Peak Memory per Array =====
    # Store each measured peak so the final result is a mean of array peaks.
    kmer_peak_kib = []
    hd_peak_kib = {t: [] for t in range(0, 100, 10)}

    entries = len(arrays)

    print("Running KMER and Hamming Distance...", flush=True)

    # ===== Process Each Selected Array =====
    for processed, instance in enumerate(arrays, start=1):
        accession = instance["accession number"]
        array_id = int(instance["CRISPR array index"])
        organism = instance["Organism"]
        consensus = instance["Consensus"]
        repeats = instance["List of repeats"].split()
        spacers = instance["List of spacers"].split()

        # Read orientation for metadata; reconstruction keeps the supplied list order.
        orientation = instance["Array Orientation"]

        # ===== Reconstruct the Array and Reference Spacer Starts =====
        # Build the sequence from the ordered repeats and spacers.
        # Reference coordinates come from annotation lengths, not a matching method.
        sequence = ""
        sequenceLen = 0
        globals()[accession + "_KnownSpacers"] = []

        # Add each repeat before its following spacer.
        for i, repeat in enumerate(repeats):
            sequence += repeat
            sequenceLen += len(repeat)

            # The length after adding a repeat is the zero-based start of its spacer.
            # The terminal repeat has no following spacer and adds no reference start.
            if i < len(spacers):
                globals()[accession + "_KnownSpacers"].append(sequenceLen)
                sequence += spacers[i]
                sequenceLen += len(spacers[i])

        # Keep the current array and consensus under their accession-based names.
        # These values are evaluated within this iteration before another row replaces them.
        globals()[accession] = [organism, sequence]
        globals()[accession + "_Repeat"] = consensus

        # Supply the consensus for the terminal-repeat argument as well.
        # The current Hamming function has no separate terminal-repeat detection logic.
        globals()[accession + "_TerminalRepeat"] = consensus

        # ===== Mean Repeat Mismatch for the Plots =====
        # Compare every annotated repeat with the consensus, including the terminal repeat.
        total_mismatches = 0

        # Hamming comparison requires equal-length repeats; count symbols literally.
        for repeat in repeats:
            if len(repeat) != len(consensus):
                raise ValueError("Hamming comparison requires equal lengths")

            for observed, expected in zip(repeat, consensus):
                if observed != expected:
                    total_mismatches += 1

        # Normalize by all compared repeat bases, then convert to a percentage.
        mean_mismatch_percent = (
            total_mismatches
            / (len(repeats) * len(consensus))
            * 100
        )

        plot_array_ids.append((accession, array_id))

        # ===== Hamming Distance at Each Mismatch Tolerance =====
        for mismatchTolerance in range(10):
            tolerance_percent = mismatchTolerance * 10

            # Start measurements after reconstruction so they cover the algorithm call.
            # For timing comparisons, run --time without --space to avoid tracing overhead.
            if args.space:
                tracemalloc.start()

            if args.time:
                start = time.perf_counter()

            # TS=False avoids starting another timer or memory trace inside the function.
            globals()[accession + "count"], globals()[accession + "_prediction"], hd_elapsed = hamming_distance(
                globals()[accession],
                globals()[accession + "_Repeat"],
                globals()[accession + "_TerminalRepeat"],
                str(accession),
                tolerance_percent,
                TS=False,
            )

            # Accumulate time under the matching tolerance.
            if args.time:
                hd_elapsed = time.perf_counter() - start
                total_hd_time[tolerance_percent] += hd_elapsed

            # Record peak traced Python allocations for this call, then stop tracing.
            # This is not the total memory used by the process or loaded dataset.
            if args.space:
                _, peak = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                hd_peak_kib[tolerance_percent].append(peak / 1024)

            # Compare the predictions with the annotation-derived starts for this array.
            _, precision, recall, jaccard, f1 = metrics(
                globals()[accession + "_KnownSpacers"],
                globals()[accession + "_prediction"],
                globals()[accession],
                str(accession),
            )

            # Save the per-array values for the tolerance's divergence plot.
            hd_mismatch_percent[tolerance_percent].append(
                mean_mismatch_percent
            )

            hd_f1_percent[tolerance_percent].append(f1 * 100)

            # Add this array's scores to the totals for this tolerance.
            globals()["globalPrecisionHD_" + str(mismatchTolerance)] += precision
            globals()["globalRecallHD_" + str(mismatchTolerance)] += recall
            globals()["globalJaccardHD_" + str(mismatchTolerance)] += jaccard
            globals()["globalF1HD_" + str(mismatchTolerance)] += f1

        # ===== K-mer Index Construction and Exact Matching =====
        # Measure construction and searching together for the k-mer comparison.
        if args.space:
            tracemalloc.start()

        if args.time:
            start = time.perf_counter()

        # Build a separate k=3 index for this reconstructed array.
        kmertable, build_elapsed = build_kmer_index(
            globals()[accession],
            3,
            str(accession),
            TS=False,
        )

        # Use the index to locate candidates, then verify complete repeat matches.
        globals()[accession + "count"], globals()[accession + "_prediction"], search_elapsed = kmerindexing(
            globals()[accession],
            globals()[accession + "_Repeat"],
            3,
            str(accession),
            kmertable,
            TS=False,
        )

        if args.time:
            kmer_elapsed = time.perf_counter() - start
            total_kmer_time += kmer_elapsed

        if args.space:
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            kmer_peak_kib.append(peak / 1024)

        # Evaluate immediately so each row uses its own sequence and reference starts.
        _, precision, recall, jaccard, f1 = metrics(
            globals()[accession + "_KnownSpacers"],
            globals()[accession + "_prediction"],
            globals()[accession],
            str(accession),
        )

        # Save this array's divergence and exact-matching F1 for plotting.
        kmer_mismatch_percent.append(mean_mismatch_percent)
        kmer_f1_percent.append(f1 * 100)

        globalPrecisionKMER += precision
        globalRecallKMER += recall
        globalJaccardKMER += jaccard
        globalF1KMER += f1

        # Report progress every 100 arrays; this does not limit how many are processed.
        if processed % 100 == 0 or processed == entries:
            print(
                f"KMER/Hamming: {processed}/{entries} arrays",
                flush=True,
            )

    # ===== Average Metrics Across Arrays =====
    # Each array has equal weight. F1 is averaged independently, rather than
    # being calculated from the already averaged precision and recall.
    globalPrecisionKMER /= entries
    globalRecallKMER /= entries
    globalJaccardKMER /= entries
    globalF1KMER /= entries

    print("\nMetrics for KMER")
    print("Precision: " + str(round(globalPrecisionKMER * 100, 2)) + "%")
    print("Recall: " + str(round(globalRecallKMER * 100, 2)) + "%")
    print("Jaccard Similarity: " + str(round(globalJaccardKMER * 100, 2)) + "%")
    print("F1 Score: " + str(round(globalF1KMER * 100, 2)) + "%\n", flush=True)

    # Average and print each Hamming tolerance separately.
    for mismatchTolerance in range(10):
        globals()["globalPrecisionHD_" + str(mismatchTolerance)] /= entries
        globals()["globalRecallHD_" + str(mismatchTolerance)] /= entries
        globals()["globalJaccardHD_" + str(mismatchTolerance)] /= entries
        globals()["globalF1HD_" + str(mismatchTolerance)] /= entries

        print("Metrics for Hamming Distance with " + str(mismatchTolerance * 10) + "% mismatch tolerance")
        print("Precision: " + str(round(globals()["globalPrecisionHD_" + str(mismatchTolerance)] * 100, 2)) + "%")
        print("Recall: " + str(round(globals()["globalRecallHD_" + str(mismatchTolerance)] * 100, 2)) + "%")
        print("Jaccard Similarity: " + str(round(globals()["globalJaccardHD_" + str(mismatchTolerance)] * 100, 2)) + "%")
        print("F1 Score: " + str(round(globals()["globalF1HD_" + str(mismatchTolerance)] * 100, 2)) + "%\n", flush=True)

    # ===== Report Average Runtime =====
    if args.time:
        print(
            f"Average K-mer time per array: "
            f"{total_kmer_time / entries:.6f} seconds"
        )

        for tolerance in range(0, 100, 10):
            print(
                f"Average Hamming time per array at {tolerance}%: "
                f"{total_hd_time[tolerance] / entries:.6f} seconds"
            )

    # ===== Report Mean Peak Python Memory =====
    if args.space:
        print(
            f"Mean peak K-mer memory per array: "
            f"{sum(kmer_peak_kib) / entries:.2f} KiB"
        )

        for tolerance in range(0, 100, 10):
            print(
                f"Mean peak Hamming memory per array at {tolerance}%: "
                f"{sum(hd_peak_kib[tolerance]) / entries:.2f} KiB"
            )

    # ===== Approximate Matching Method: HMM & Viterbi Decoding =====
    # Keep independent metric totals and plot values for the HMM.
    globalPrecisionVT = 0
    globalRecallVT = 0
    globalJaccardVT = 0
    globalF1VT = 0

    vt_mismatch_percent = []
    vt_f1_percent = []

    # Accumulate HMM runtime and retain each measured memory peak.
    total_vt_time = 0
    vt_peak_kib = []

    entries = len(arrays)

    print("\nRunning HMM/Viterbi...", flush=True)

    # Process the same selected CSV rows; there is no separate HMM row limit.
    for processed, instance in enumerate(arrays, start=1):
        accession = instance["accession number"]
        array_id = int(instance["CRISPR array index"])
        organism = instance["Organism"]
        consensus = instance["Consensus"]
        repeats = instance["List of repeats"].split()
        spacers = instance["List of spacers"].split()

        # Orientation is read but does not change reconstruction order.
        orientation = instance["Array Orientation"]

        # ===== Reconstruct the Array and Reference Spacer Starts =====
        # Use the same annotation-length calculation as the other methods.
        sequence = ""
        sequenceLen = 0
        globals()[accession + "_KnownSpacersVT"] = []

        for i, repeat in enumerate(repeats):
            sequence += repeat
            sequenceLen += len(repeat)

            if i < len(spacers):
                globals()[accession + "_KnownSpacersVT"].append(sequenceLen)
                sequence += spacers[i]
                sequenceLen += len(spacers[i])

        # ===== Measure the HMM/Viterbi Call =====
        # Reconstruction and reference-coordinate generation are outside these measurements.
        if args.space:
            tracemalloc.start()

        if args.time:
            vt_start = time.perf_counter()

        # The HMM receives the sequence and consensus, without reference coordinates.
        globals()[accession + "_prediction"] = hmm_viterbi(
            sequence,
            consensus,
        )

        if args.time:
            vt_elapsed = time.perf_counter() - vt_start
            total_vt_time += vt_elapsed

        if args.space:
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            vt_peak_kib.append(peak / 1024)

        # Evaluate the decoded spacer starts against this array's reference starts.
        _, precision, recall, jaccard, f1 = metrics(
            globals()[accession + "_KnownSpacersVT"],
            globals()[accession + "_prediction"],
            [organism, sequence],
            str(accession),
        )

        # ===== Mean Repeat Mismatch for the HMM Plot =====
        # Use the same literal mismatch calculation as the KMER/Hamming plots.
        total_mismatches = 0

        for repeat in repeats:
            if len(repeat) != len(consensus):
                raise ValueError("Hamming comparison requires equal lengths")

            for observed, expected in zip(repeat, consensus):
                if observed != expected:
                    total_mismatches += 1

        average_normalized_mismatch = (
            total_mismatches / (len(repeats) * len(consensus))
        )

        vt_mismatch_percent.append(average_normalized_mismatch * 100)
        vt_f1_percent.append(f1 * 100)

        # Accumulate each metric independently for averaging across arrays.
        globalPrecisionVT += precision
        globalRecallVT += recall
        globalJaccardVT += jaccard
        globalF1VT += f1

        if processed % 100 == 0 or processed == entries:
            print(
                f"HMM/Viterbi: {processed}/{entries} arrays",
                flush=True,
            )

    # ===== Average and Report HMM/Viterbi Results =====
    globalPrecisionVT /= entries
    globalRecallVT /= entries
    globalJaccardVT /= entries
    globalF1VT /= entries

    print("\nMetrics for VT")
    print("Precision: " + str(round(globalPrecisionVT * 100, 2)) + "%")
    print("Recall: " + str(round(globalRecallVT * 100, 2)) + "%")
    print("Jaccard Similarity: " + str(round(globalJaccardVT * 100, 2)) + "%")
    print("F1 Score: " + str(round(globalF1VT * 100, 2)) + "%\n", flush=True)

    # Report performance measurements only when their flags were supplied.
    if args.time:
        print(
            f"Average HMM/Viterbi time per array: "
            f"{total_vt_time / entries:.6f} seconds"
        )

    if args.space:
        print(
            f"Mean peak HMM/Viterbi memory per array: "
            f"{sum(vt_peak_kib) / entries:.2f} KiB"
        )

    print("Finished all methods.", flush=True)

    # ===== Plotting =====
    # Use Agg before importing pyplot so figures can be saved on KOA
    # without opening a graphical window.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Save plots beside this script. Later runs overwrite the same filenames.
    output_dir = Path(__file__).resolve().parent / "plots"
    output_dir.mkdir(exist_ok=True)

    # ===== Hamming Performance Across Repeat Divergence =====
    # Use shared axes so the ten tolerance panels can be compared directly.
    fig, axes = plt.subplots(
        2, 5,
        figsize=(18, 8),
        sharex=True,
        sharey=True,
    )

    # Each point represents one array's mean repeat mismatch and spacer-start F1.
    for ax, tolerance in zip(axes.flat, range(0, 100, 10)):
        ax.scatter(
            hd_mismatch_percent[tolerance],
            hd_f1_percent[tolerance],
            s=12,
            alpha=0.3,
        )

        ax.set_title(f"{tolerance}% tolerance")
        ax.set_ylim(-2, 102)
        ax.grid(alpha=0.3)

    for ax in axes[:, 0]:
        ax.set_ylabel("Per-array spacer-start F1 (%)")

    for ax in axes[-1, :]:
        ax.set_xlabel("Mean repeat mismatch (%)")

    fig.suptitle("Hamming performance across repeat divergence")
    fig.tight_layout()

    # Save the figure, then close it to release its plotting resources.
    fig.savefig(
        output_dir / "hamming_repeat_divergence.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # ===== KMER and Viterbi Performance Across Repeat Divergence =====
    # Use the same plot settings for the exact and HMM results.
    for mismatch_values, f1_values, title, filename in [
        (
            kmer_mismatch_percent,
            kmer_f1_percent,
            "K-mer exact matching accuracy versus repeat divergence",
            "kmer_repeat_divergence.png",
        ),
        (
            vt_mismatch_percent,
            vt_f1_percent,
            "Viterbi accuracy versus repeat divergence",
            "viterbi_repeat_divergence.png",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(9, 6))

        ax.scatter(
            mismatch_values,
            f1_values,
            s=12,
            alpha=0.3,
        )

        ax.set_xlabel("Mean repeat mismatch (%)")
        ax.set_ylabel("Per-array spacer-start F1 (%)")
        ax.set_title(title)
        ax.set_ylim(-2, 102)
        ax.grid(alpha=0.3)

        fig.tight_layout()
        fig.savefig(
            output_dir / filename,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

    # ===== Effect of Mismatch Tolerance =====
    # Use the metric averages from this run rather than fixed result values.
    tolerances = list(range(0, 100, 10))

    hamming_precision = [
        globals()["globalPrecisionHD_" + str(i)] * 100
        for i in range(10)
    ]

    hamming_recall = [
        globals()["globalRecallHD_" + str(i)] * 100
        for i in range(10)
    ]

    hamming_f1 = [
        globals()["globalF1HD_" + str(i)] * 100
        for i in range(10)
    ]

    # Save both the full tolerance range and a closer view of 10% through 40%.
    # The zoomed figure shows only scores within its specified y-axis range.
    for indices, filename, title, limits in [
        (
            list(range(10)),
            "tolerance_plot.png",
            "Effect of mismatch tolerance on CRISPR spacer-start detection",
            (0, 102),
        ),
        (
            [1, 2, 3, 4],
            "zoomed_tolerance_plot.png",
            "Moderate mismatch tolerances — expanded y-axis",
            (97, 100.1),
        ),
    ]:
        fig, ax = plt.subplots(figsize=(10, 6))

        x = [tolerances[i] for i in indices]

        ax.plot(
            x,
            [hamming_precision[i] for i in indices],
            "o-",
            label="Hamming precision",
        )

        ax.plot(
            x,
            [hamming_recall[i] for i in indices],
            "s-",
            label="Hamming recall",
        )

        ax.plot(
            x,
            [hamming_f1[i] for i in indices],
            "^-",
            label="Hamming F1",
        )

        # Show exact-matching F1 as a reference across all displayed tolerances.
        ax.axhline(
            globalF1KMER * 100,
            color="gray",
            linestyle="--",
            label="Exact k-mer F1",
        )

        # Show HMM/Viterbi F1 as the second reference line.
        ax.axhline(
            globalF1VT * 100,
            color="purple",
            linestyle=":",
            label="Viterbi F1",
        )

        ax.set_xlabel("Hamming mismatch tolerance (%)")
        ax.set_ylabel("Score (%)")
        ax.set_title(title)
        ax.set_xticks(x)
        ax.set_ylim(*limits)
        ax.grid(alpha=0.3)
        ax.legend()

        fig.tight_layout()
        fig.savefig(
            output_dir / filename,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

    print(f"Saved five plots to {output_dir}", flush=True)