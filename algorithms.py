import math
import time
import tracemalloc

# ===== Metric Computing =====
# Compare reference and predicted spacer starts using exact coordinates.
# accession contains [organism, sequence]; name is used for debug output.

def metrics(reference, predicted, accession, name, debug=False):
    length = len(accession[1])

    # Sets ensure that a spacer start is counted only once within an array.
    reference = set(reference)
    predicted = set(predicted)
    union = predicted.union(reference)
    precision = recall = 0

    # The intersection contains correct predictions. Empty denominators return 0.0.
    precision = len(predicted.intersection(reference)) / len(predicted) if predicted else 0.0
    recall = len(predicted.intersection(reference)) / len(reference) if reference else 0.0
    jaccard = len(predicted.intersection(reference)) / len(union) if union else 0.0
    f1 = (2 * precision * recall) / (precision + recall) if (precision + recall) else 0.0

    # Print individual-array metrics only when debug is enabled.
    if debug:
        print("Metrics for " + str(name))
        print("Length in Bases: " + str(length))
        print("Precision: " + str(round(precision * 100, 2)) + "%")
        print("Recall: " + str(round(recall * 100, 2)) + "%")
        print("Jaccard Similarity: " + str(round(jaccard * 100, 2)) + "%")
        print("F1 Score: " + str(round(f1 * 100, 2)) + "%")
        print("")

    # Return the sequence length and the four evaluation metrics.
    return length, precision, recall, jaccard, f1


# ===== Exact Matching Method: K-mer Indexing =====
# Build a dictionary mapping each overlapping k-mer to its start indices.
# dataset contains [organism, sequence]. TS enables timing and memory output.

def build_kmer_index(dataset, k, access, TS=False):
    # Keep elapsed at zero when measurement is disabled.
    elapsed = 0
    if (k < 1):
        raise ValueError("K less than one")
    if TS:
        print("Runtime & Space for KMER Table of: " + str(access))
        tracemalloc.start()
        start = time.perf_counter()

    organism, sequence = dataset[0:2]
    kmertable = {}

    # Store every occurrence so repeated k-mers do not overwrite earlier positions.
    for position in range(len(sequence) - k + 1):
        kmer = sequence[position : position+k]
        kmertable.setdefault(kmer, []).append(position)

    if TS:
        elapsed = time.perf_counter() - start
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(f"Time: {elapsed:.6f} seconds")
        print(f"Peak Python memory: {peak / 1024:.1f} KiB \n")

    # Return the index and its measured construction time.
    return kmertable, elapsed


# Search an index built from this dataset using the same value of k.
# Return the repeat-match count, predicted spacer starts, and elapsed time.

def kmerindexing(dataset, repeat, k, access, kmertable, TS=False):
    elapsed = 0
    if (k > len(repeat)):
        raise ValueError("K exceeds repeat length")
    elif (k < 1):
        raise ValueError("K less than one")
    if TS:
        print("Runtime & Space for " + str(access))
        tracemalloc.start()
        start = time.perf_counter()

    organism, sequence = dataset[0:2]

    count = 0
    prediction = []

    # The first k bases restrict full-repeat comparisons to matching candidates.
    # If this k-mer is absent, the empty list produces no predictions.
    for position in kmertable.get(repeat[0:k], []):
        # Verify the entire repeat because a matching k-mer alone is insufficient.
        # Require a following base so the terminal repeat adds no spacer start.
        if (repeat == sequence[position:position+len(repeat)]) and ((position + len(repeat)) < len (sequence)):
            prediction.append(position + len(repeat))
            count += 1

    if TS:
        elapsed = time.perf_counter() - start
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(f"Time: {elapsed:.6f} seconds")
        print(f"Peak Python memory: {peak / 1024:.1f} KiB \n")

    return count, prediction, elapsed


# ===== Approximate Matching Method: Hamming Distance =====
# Slide the repeat across the sequence and accept substitution mismatches
# within the given percentage tolerance. Return count, starts, and elapsed time.

def hamming_distance(dataset, repeat, terminalrepeat, access, tolerance=10, TS=False):
    elapsed = 0
    if TS:
        print("Runtime & Space for " + str(access))
        tracemalloc.start()
        start = time.perf_counter()

    metadata, sequence = dataset[0:2]
    prediction = []

    # n is the sequence length; m_repeat is the consensus repeat length.
    n = len(sequence)
    m_repeat = len(repeat)

    # The terminal-repeat length, threshold, and window are retained,
    # but this version does not use them to decide predictions.
    m_terminal = len(terminalrepeat)

    # Convert the percentage tolerance into an allowed mismatch count.
    repeat_threshold = tolerance/100 * m_repeat
    terminal_threshold = tolerance/100 * m_terminal

    for p in range(n):
        window_repeat = sequence[p:p+m_repeat]
        window_terminal = sequence[p:p+m_terminal]

        # A complete repeat window must leave at least one following base.
        if p + m_repeat < n:
            repeat_count = 0
            for i in range(m_repeat):
                if repeat[i] != window_repeat[i]:
                    repeat_count += 1

                    # Stop comparing once this window can no longer meet the threshold.
                    if repeat_count > repeat_threshold:
                        break

            # Include equality: a window at the threshold is still accepted.
            # Add the repeat length to obtain the following spacer start.
            if repeat_count <= repeat_threshold:
                prediction.append(p + m_repeat)
                continue

    if TS:
            elapsed = time.perf_counter() - start
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            print(f"Time: {elapsed:.6f} seconds")
            print(f"Peak Python memory: {peak / 1024:.1f} KiB \n")

    return len(prediction), prediction, elapsed


# ===== Approximate Matching Method: HMM & Viterbi Decoding =====
# Return zero-based spacer starts from the highest-scoring allowed state path.
# Assumes nonempty inputs and a valid path from the first to last repeat state.

def hmm_viterbi(sequence, consensus):
    # Assign most emission probability to the expected consensus base.
    # Distribute the remaining probability equally among the other symbols.
    def repeat_emission(observed_base, expected_base, mismatch_probability, baseNum):
        if observed_base == expected_base:
            return 1 - mismatch_probability
        else:
            return mismatch_probability / (baseNum - 1)

    # ===== HMM Emissions & Transitions =====
    # Use one state per consensus position and one state for spacer bases.
    repeat_states = []
    for i in range(len(consensus)):
        repeat_states.append(f"R{i+1}")
    states = repeat_states + ["S"]

    # Include observed non-ACGT symbols so each symbol has an emission entry.
    # These symbols are treated literally, rather than as IUPAC alternatives.
    bases = sorted(set("ACGT") | set(sequence) | set(consensus))
    baseNum = len(bases)

    # This probability scores mismatches; it is not a hard 10% mismatch limit.
    mismatch_probability = 0.10
    emissions = {}
    emissions["S"] = {}
    transitions = {}

    # Each repeat state uses the consensus base at its corresponding position.
    for i, state in enumerate(repeat_states):
        expected_base = consensus[i]
        emissions[state] = {}

        for observed_base in bases:
            emissions[state][observed_base] = repeat_emission(
                observed_base,
                expected_base,
                mismatch_probability,
                baseNum
            )

    # Use uniform emissions because no specific spacer sequence is supplied.
    for observed_base in bases:
        emissions["S"][observed_base] = 1 / baseNum

    # Repeat states advance in order, fixing each repeat to the consensus length.
    # There are no insertion or deletion states within a repeat.
    for i in range(len(repeat_states) - 1):
        current_state = repeat_states[i]
        next_state = repeat_states[i+1]

        transitions[current_state] = {}
        transitions[current_state][next_state] = 1.0

    # After the last repeat base, the next base must enter the spacer state.
    last_repeat_state = repeat_states[-1]

    transitions[last_repeat_state] = {}
    transitions[last_repeat_state]["S"] = 1.0

    # Set the spacer exit probability so the expected spacer length is 35 bases.
    expected_spacer_length = 35.0

    leave_spacer_probability = 1 / expected_spacer_length

    # A spacer can continue or transition into the first state of the next repeat.
    transitions["S"] = {}
    transitions["S"]["S"] = 1 - leave_spacer_probability
    transitions["S"]["R1"] = leave_spacer_probability

    # ===== Viterbi Scores & Backpointers =====
    scores = []
    backpointers = []

    # Store a score and predecessor for every position and state.
    # Unreachable states start at negative infinity and have no predecessor.
    # Keeping both full tables uses O(nm) space for sequence n and repeat m.
    for position in range(len(sequence)):
        score_at_position = {}
        previous_states = {}

        for state in states:
            score_at_position[state] = float("-inf")
            previous_states[state] = None

        scores.append(score_at_position)
        backpointers.append(previous_states)

    # The reconstructed array is assumed to start with a complete repeat.
    # Only R1 can emit the first base.
    first_base = sequence[0]
    scores[0]["R1"] = math.log(emissions["R1"][first_base])

    # Use log probabilities so path scores can be added without multiplying
    # many small probabilities. Each state has at most two outgoing transitions,
    # so processing all positions takes O(nm) time.
    for position in range(1, len(sequence)):
        base = sequence[position]

        for previous_state in states:
            previous_score = scores[position - 1][previous_state]

            # An unreachable previous state cannot contribute a valid path.
            if previous_score == float("-inf"):
                continue

            # Consider only transitions allowed by the repeat-spacer structure.
            for current_state, transition_probability in transitions[previous_state].items():
                candidate_score = (
                    previous_score
                    + math.log(transition_probability)
                    + math.log(emissions[current_state][base])
                )

                # Keep the best score and the predecessor needed to recover its path.
                if candidate_score > scores[position][current_state]:
                    scores[position][current_state] = candidate_score
                    backpointers[position][current_state] = previous_state

    # ===== Viterbi Traceback =====
    # Require the array to end at the last state of a complete repeat.
    # This version assumes that state is reachable; it does not guard a missing path.
    final_position = len(sequence) - 1
    final_state = repeat_states[-1]

    # Keep the final path score, although this function returns only the starts.
    best_log_score = scores[final_position][final_state]

    decoded_states = [final_state]
    current_state = final_state

    # Follow predecessors backward, then reverse the path into sequence order.
    for position in range(final_position, 0, -1):
        previous_state = backpointers[position][current_state]

        decoded_states.append(previous_state)
        current_state = previous_state

    decoded_states.reverse()

    # ===== Extract Predicted Spacer Starts =====
    prediction = []

    # Record only the first base of each spacer run, rather than every S state.
    for position, state in enumerate(decoded_states):
        if state == "S":
            if position == 0 or decoded_states[position - 1] != "S":
                prediction.append(position)

    return prediction