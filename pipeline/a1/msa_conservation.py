import json
import math
import os


def needleman_wunsch(seq1: str, seq2: str, match: int = 2, mismatch: int = -1, gap: int = -2):
    """Pure-Python global pairwise sequence alignment returning (score, aligned_seq1, aligned_seq2)."""
    n, m = len(seq1), len(seq2)
    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        dp[i][0] = i * gap
    for j in range(1, m + 1):
        dp[0][j] = j * gap

    for i in range(1, n + 1):
        s1_char = seq1[i - 1]
        row_prev = dp[i - 1]
        row_curr = dp[i]
        for j in range(1, m + 1):
            s = match if s1_char == seq2[j - 1] else mismatch
            diag = row_prev[j - 1] + s
            up = row_prev[j] + gap
            left = row_curr[j - 1] + gap
            row_curr[j] = diag if (diag >= up and diag >= left) else (up if up >= left else left)

    aligned1, aligned2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                aligned1.append(seq1[i - 1])
                aligned2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return dp[n][m], "".join(reversed(aligned1)), "".join(reversed(aligned2))


def build_msa(sequences: list[str]) -> list[str]:
    """Build a multiple sequence alignment using Centre-Star alignment with custom Needleman-Wunsch."""
    k = len(sequences)
    if k == 0:
        return []
    if k == 1:
        return [sequences[0]]

    # 1. Compute all pairwise alignments and select the highest-scoring centre sequence
    pairwise_cache = {}
    total_scores = [0] * k
    for i in range(k):
        for j in range(i + 1, k):
            score, aln_i, aln_j = needleman_wunsch(sequences[i], sequences[j])
            pairwise_cache[(i, j)] = (aln_i, aln_j)
            pairwise_cache[(j, i)] = (aln_j, aln_i)
            total_scores[i] += score
            total_scores[j] += score

    center_idx = max(range(k), key=lambda idx: total_scores[idx])
    center_seq = sequences[center_idx]

    # 2. Track the maximum gaps inserted before each residue position of the centre sequence
    other_indices = [i for i in range(k) if i != center_idx]
    max_gaps_before = [0] * (len(center_seq) + 1)
    pair_alignments = {}

    for idx in other_indices:
        aln_center, aln_other = pairwise_cache[(center_idx, idx)]
        pair_alignments[idx] = (aln_center, aln_other)
        pos = 0
        gap_run = 0
        for ch in aln_center:
            if ch == "-":
                gap_run += 1
            else:
                if gap_run > max_gaps_before[pos]:
                    max_gaps_before[pos] = gap_run
                gap_run = 0
                pos += 1
        if gap_run > max_gaps_before[pos]:
            max_gaps_before[pos] = gap_run

    # 3. Build the unified master centre template and pad all aligned sequences to equal length
    master_center = []
    for pos, ch in enumerate(center_seq):
        master_center.append("-" * max_gaps_before[pos])
        master_center.append(ch)
    master_center.append("-" * max_gaps_before[len(center_seq)])

    final_msa = [None] * k
    final_msa[center_idx] = "".join(master_center)

    for idx in other_indices:
        aln_center, aln_other = pair_alignments[idx]
        slots = [[] for _ in range(len(center_seq) + 1)]
        aligned_chars = []
        pos = 0
        for c_ch, o_ch in zip(aln_center, aln_other):
            if c_ch == "-":
                slots[pos].append(o_ch)
            else:
                aligned_chars.append(o_ch)
                pos += 1

        rebuilt = []
        for pos in range(len(center_seq)):
            rebuilt.extend(slots[pos])
            rebuilt.append("-" * (max_gaps_before[pos] - len(slots[pos])))
            rebuilt.append(aligned_chars[pos])
        rebuilt.extend(slots[len(center_seq)])
        rebuilt.append("-" * (max_gaps_before[len(center_seq)] - len(slots[len(center_seq)])))
        final_msa[idx] = "".join(rebuilt)

    return final_msa


def sp_score(alignment: list[str], match: int = 2, mismatch: int = -1, gap: int = -2) -> int:
    """Compute the Sum-of-Pairs (SP) score across all columns of an alignment."""
    if not alignment:
        return 0
    num_seqs = len(alignment)
    aln_len = len(alignment[0])
    total = 0

    for col in range(aln_len):
        for i in range(num_seqs):
            for j in range(i + 1, num_seqs):
                a, b = alignment[i][col], alignment[j][col]
                if a == "-" and b == "-":
                    continue
                elif a == "-" or b == "-":
                    total += gap
                elif a == b:
                    total += match
                else:
                    total += mismatch
    return total


def column_entropy(column: list[str] | str) -> float:
    """Compute Shannon entropy of one alignment column in bits, ignoring gaps ('-')."""
    residues = [ch for ch in column if ch != "-"]
    n = len(residues)
    if n == 0:
        return 0.0

    counts = {}
    for r in residues:
        counts[r] = counts.get(r, 0) + 1

    entropy = 0.0
    for count in counts.values():
        p = count / n
        entropy -= p * math.log2(p)
    return entropy


def per_column_conservation(alignment: list[str]) -> list[float | None]:
    """Return log2(20) - entropy for columns with <= 50% gaps, and None for gap-heavy columns."""
    if not alignment:
        return []
    num_seqs = len(alignment)
    aln_len = len(alignment[0])
    max_entropy = math.log2(20)

    col_scores = []
    for col in range(aln_len):
        chars = [seq[col] for seq in alignment]
        if chars.count("-") / num_seqs <= 0.5:
            col_scores.append(max_entropy - column_entropy(chars))
        else:
            col_scores.append(None)
    return col_scores


def conservation_score(alignment: list[str]) -> float:
    """Compute family conservation score: mean of (log2(20) - entropy) over columns with <= 50% gaps."""
    scores = [s for s in per_column_conservation(alignment) if s is not None]
    return sum(scores) / len(scores) if scores else 0.0


def read_fasta_records(filepath: str) -> tuple[list[str], list[str]]:
    """Read headers and sequences from a local FASTA file."""
    headers, sequences = [], []
    curr_seq = []
    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr_seq:
                    sequences.append("".join(curr_seq))
                    curr_seq = []
                headers.append(line[1:])
            else:
                curr_seq.append(line)
        if curr_seq:
            sequences.append("".join(curr_seq))
    return headers, sequences


def run_task2_and_cache():
    # Verify lecture exercise benchmarks
    assert sp_score(["GA-TT", "GACTT", "GA-TA"]) == 14, "SP Score benchmark failed!"
    assert abs(column_entropy(["K", "K", "V", "E"]) - 1.5) < 1e-9, "Column Entropy benchmark failed!"
    print("[PASS] Lecture exercise benchmarks verified: sp_score = 14, column_entropy = 1.5\n")

    data_dir = "data/a1"
    with open(os.path.join(data_dir, "metadata.json"), "r", encoding="utf-8") as f:
        meta = json.load(f)

    results = {}
    for idx, prot in enumerate(meta["proteins"], start=1):
        fasta_path = os.path.join(data_dir, "families", f"{prot}.fasta")
        headers, seqs = read_fasta_records(fasta_path)
        print(f"[{idx:02d}/21] Aligning {prot:<10} ({len(seqs)} species)...", end=" ", flush=True)
        aligned = build_msa(seqs)
        sp = sp_score(aligned)
        cons = conservation_score(aligned)
        col_cons = per_column_conservation(aligned)

        results[prot] = {
            "headers": headers,
            "aligned_sequences": aligned,
            "num_species": len(seqs),
            "alignment_length": len(aligned[0]) if aligned else 0,
            "sp_score": sp,
            "conservation_score": cons,
            "per_column_conservation": col_cons,
        }
        print(f"Done | Length: {len(aligned[0])} | Conservation: {cons:.4f} | SP: {sp}")

    out_path = os.path.join(data_dir, "conservation_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nAll 21 families aligned and cached to {out_path}!")


if __name__ == "__main__":
    run_task2_and_cache()