"""Sequence Matching Page (SECB3103 Bioinformatics II).

Three-tab Streamlit page:
1. Genome   - Retrieve a reference genome from NCBI E-utilities (FASTA).
2. Matching - Match FASTQ reads (forward & reverse complement) using
              pure-Python Naive and Boyer-Moore (bad character rule).
3. Report   - Summary metrics, execution times, and CSV download.

Author: LEE HUI ZHEN (A24CS0259)
"""

from __future__ import annotations

import html
import time

import pandas as pd
import requests
import streamlit as st
from ui_theme import STRETCH, footer, get_palette, hero, inject_css, section

st.set_page_config(
    page_title="Sequence Matching - LEE HUI ZHEN",
    page_icon="🔎",
    layout="wide",
)
inject_css()
palette = get_palette()
hero("Lab · Sequence Matching (Naive & Boyer-Moore)")

NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

SAMPLE_GENOMES: dict[str, str] = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


# ---------------------------------------------------------------------------
# Core Functions (implemented from scratch)
# ---------------------------------------------------------------------------

@st.cache_data(show_spinner=False)
def fetch_genome(accession: str) -> tuple[str, str]:
    """Fetch a nucleotide genome in FASTA format from NCBI nuccore."""
    clean_acc = accession.strip()
    if not clean_acc:
        raise ValueError("Please enter a valid NCBI accession (e.g., NC_001416.1).")

    params = {
        "db": "nuccore",
        "id": clean_acc,
        "rettype": "fasta",
        "retmode": "text",
    }
    try:
        response = requests.get(NCBI_EFETCH_URL, params=params, timeout=20)
    except requests.RequestException as exc:
        raise ConnectionError(f"Could not reach NCBI servers: {exc}") from exc

    if response.status_code != 200:
        raise ValueError(
            f"Accession '{clean_acc}' was not found or the NCBI request failed "
            f"(HTTP {response.status_code})."
        )

    lines = [line.strip() for line in response.text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError(
            f"Accession '{clean_acc}' does not exist or did not return a valid FASTA record."
        )

    description = lines[0][1:].strip()
    sequence = "".join(lines[1:]).upper()
    if not sequence:
        raise ValueError(f"Accession '{clean_acc}' returned an empty sequence.")

    return description, sequence


def gc_content(seq: str) -> float:
    """Calculate GC content percentage (0-100)."""
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq) * 100.0


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1]


def naive(p: str, t: str) -> list[int]:
    """Naive exact pattern matching. Returns 0-based start offsets of p in t."""
    offsets: list[int] = []
    m, n = len(p), len(t)
    if m == 0 or m > n:
        return offsets
    for i in range(n - m + 1):
        match = True
        for j in range(m):
            if t[i + j] != p[j]:
                match = False
                break
        if match:
            offsets.append(i)
    return offsets


def boyer_moore(p: str, t: str) -> list[int]:
    """Boyer-Moore exact pattern matching using the bad character rule."""
    offsets: list[int] = []
    m, n = len(p), len(t)
    if m == 0 or m > n:
        return offsets

    # For each pattern position j, store rightmost occurrence strictly before j
    last_seen: dict[str, int] = {}
    bc_table: list[dict[str, int]] = []
    for j in range(m):
        bc_table.append(last_seen.copy())
        last_seen[p[j]] = j

    s = 0
    while s <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[s + j]:
            j -= 1
        if j < 0:
            offsets.append(s)
            s += 1  # Safe shift so overlapping matches are never missed
        else:
            prev_idx = bc_table[j].get(t[s + j], -1)
            s += j - prev_idx
    return offsets


def parse_fastq(content: str) -> list[tuple[str, str]]:
    """Parse 4-line FASTQ records into a list of (read_name, sequence)."""
    lines = [line.strip() for line in content.splitlines() if line.strip()]
    reads: list[tuple[str, str]] = []
    for i in range(0, len(lines) - 3, 4):
        header, seq, sep = lines[i], lines[i + 1], lines[i + 2]
        if not header.startswith("@") or not sep.startswith("+"):
            raise ValueError(f"Invalid FASTQ record near line {i + 1}: {header}")
        read_name = header[1:].split()[0]
        reads.append((read_name, seq.upper()))
    return reads


def match_reads(
    reads: list[tuple[str, str]],
    genome: str,
    algo_fn,
) -> tuple[list[dict], float]:
    """Run an exact matcher on both forward and reverse-complement strands."""
    results: list[dict] = []
    t0 = time.perf_counter()

    for name, seq in reads:
        fwd_offsets = algo_fn(seq, genome)
        rc_seq = revcomp(seq)
        rev_offsets = algo_fn(rc_seq, genome)

        if fwd_offsets and rev_offsets:
            strand = "both"
            all_offsets = sorted(set(fwd_offsets + rev_offsets))
        elif fwd_offsets:
            strand = "forward"
            all_offsets = fwd_offsets
        elif rev_offsets:
            strand = "reverse"
            all_offsets = rev_offsets
        else:
            strand = "none"
            all_offsets = []

        results.append(
            {
                "name": name,
                "seq": seq,
                "rc_seq": rc_seq,
                "matched": bool(all_offsets),
                "count": len(fwd_offsets) + len(rev_offsets),
                "strand": strand,
                "fwd_offsets": fwd_offsets,
                "rev_offsets": rev_offsets,
                "offsets": ", ".join(str(x) for x in all_offsets),
            }
        )

    elapsed = time.perf_counter() - t0
    return results, elapsed


def rows_to_df(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Read": r["name"],
                "Matched": "Yes" if r["matched"] else "No",
                "Count": r["count"],
                "Strand": r["strand"],
                "Offsets": r["offsets"] if r["offsets"] else "-",
            }
            for r in rows
        ]
    )


def alignment_block_html(genome: str, pattern: str, offset: int, flank: int = 8) -> str:
    """Render the matched read directly beneath its reference genome window."""
    start = max(0, offset - flank)
    end = min(len(genome), offset + len(pattern) + flank)
    left_pad = offset - start

    g_slice = html.escape(genome[start:end])
    bars = (" " * left_pad) + ("|" * len(pattern))
    r_line = (" " * left_pad) + html.escape(pattern)
    header = html.escape(
        f"Genome [{start}:{end}]  (offset = {offset}, read length = {len(pattern)} bp)"
    )

    return (
        '<div class="aln-block" style="white-space:pre;font-size:0.84rem">'
        f'<div class="lbl" style="margin-bottom:.45rem">{header}</div>'
        f'<div><span class="lbl">Ref  </span>{g_slice}</div>'
        f'<div><span class="lbl">     </span><span style="color:#34d399">{bars}</span></div>'
        f'<div><span class="lbl">Read </span><span style="color:#34d399">{r_line}</span></div>'
        "</div>"
    )


# ---------------------------------------------------------------------------
# Page Tabs (strictly in order: Genome, Matching, Report)
# ---------------------------------------------------------------------------

tab_genome, tab_match, tab_report = st.tabs(
    ["🧬 Genome", "🔎 Matching", "📊 Report"]
)


# ===========================================================================
# Tab 1: Genome
# ===========================================================================
with tab_genome:
    section(
        "Genome Retrieval",
        "Select one of the sample phage genomes or enter any NCBI nuccore accession "
        "to fetch its FASTA record and save it in session state.",
    )

    with st.container(border=True):
        source_choice = st.radio(
            "Reference Genome Source",
            options=list(SAMPLE_GENOMES.keys()) + ["Custom NCBI accession"],
            horizontal=False,
        )

        if source_choice == "Custom NCBI accession":
            in_col, btn_col = st.columns([4, 1], vertical_alignment="bottom")
            accession_input = in_col.text_input(
                "NCBI nuccore accession",
                value="",
                placeholder="e.g., NC_001416.1",
            )
            fetch_clicked = btn_col.button("Fetch Genome", type="primary", **STRETCH)
        else:
            accession_input = SAMPLE_GENOMES[source_choice]
            c_info, c_btn = st.columns([4, 1], vertical_alignment="center")
            c_info.caption(f"Selected accession: `{accession_input}`")
            fetch_clicked = c_btn.button("Fetch Genome", type="primary", **STRETCH)

    if fetch_clicked:
        with st.spinner(f"Fetching {accession_input} from NCBI..."):
            try:
                desc, seq = fetch_genome(accession_input)
                st.session_state["sm_genome"] = {
                    "accession": accession_input.strip(),
                    "description": desc,
                    "sequence": seq,
                    "length": len(seq),
                    "gc": gc_content(seq),
                }
                # Clear stale matching results whenever the genome changes
                st.session_state.pop("sm_last_run", None)
                st.success(f"Loaded `{accession_input.strip()}` ({len(seq):,} bp) into session state.")
            except (ValueError, ConnectionError) as err:
                st.error(str(err))

    genome_info = st.session_state.get("sm_genome")
    if genome_info:
        m1, m2, m3 = st.columns(3, gap="large")
        m1.metric("Accession", genome_info["accession"])
        m2.metric("Length (bases)", f"{genome_info['length']:,}")
        m3.metric("GC Content", f"{genome_info['gc']:.2f}%")

        with st.container(border=True):
            st.markdown(f"**Description:** {genome_info['description']}")
            with st.expander("Preview first 500 bases"):
                st.code(genome_info["sequence"][:500], language=None)
    else:
        st.markdown(
            '<p class="muted">Select a sample genome or enter an NCBI accession, '
            "then click <b>Fetch Genome</b> before moving to the Matching tab.</p>",
            unsafe_allow_html=True,
        )


# ===========================================================================
# Tab 2: Matching
# ===========================================================================
with tab_match:
    section(
        "Read Matching (Forward & Reverse Complement)",
        "Upload a FASTQ file, choose how many reads to match, and compare pure-Python "
        "Naive and Boyer-Moore (bad character rule) exact matching.",
    )

    genome_info = st.session_state.get("sm_genome")

    if not genome_info:
        st.info("No genome loaded yet. Please retrieve a genome in the **Genome** tab first.")
    else:
        genome_seq = genome_info["sequence"]
        st.caption(
            f"Active genome: **{genome_info['description']}** "
            f"(`{genome_info['accession']}`, {genome_info['length']:,} bp)"
        )

        with st.expander("Quick algorithm self-check"):
            rc_demo = revcomp("CTGTCGA")
            demo_text = "GTCTAAGCTAGGCGTA"
            n_demo = naive("GCGTA", demo_text)
            bm_demo = boyer_moore("GCGTA", demo_text)
            st.write(f"- `revcomp('CTGTCGA')` → `{rc_demo}` (expected: `TCGACAG`)")
            st.write(
                f"- `GCGTA` in `{demo_text}` → Naive: `{n_demo}`, "
                f"Boyer-Moore: `{bm_demo}` (expected: `[11]`)"
            )
            if st.button("Check GAATTC in current genome"):
                n_eco = naive("GAATTC", genome_seq)
                bm_eco = boyer_moore("GAATTC", genome_seq)
                st.write(f"Naive offsets: `{n_eco}`")
                st.write(f"Boyer-Moore offsets: `{bm_eco}`")
                st.write(
                    f"Exact match between algorithms: `{n_eco == bm_eco}` "
                    "(lambda expected: `[21225, 26103, 31746, 39167, 44971]`)"
                )

        with st.container(border=True):
            uploaded_file = st.file_uploader(
                "Upload FASTQ reads file",
                type=["fastq", "fq", "txt"],
            )

            all_reads: list[tuple[str, str]] = []
            if uploaded_file is not None:
                try:
                    raw_text = uploaded_file.getvalue().decode("utf-8")
                    all_reads = parse_fastq(raw_text)
                except (UnicodeDecodeError, ValueError) as err:
                    st.error(f"Could not parse FASTQ file: {err}")

            if all_reads:
                c_num, c_algo, c_run = st.columns([1.4, 1.4, 0.9], vertical_alignment="bottom")
                num_reads = c_num.number_input(
                    f"Number of reads to match ({len(all_reads):,} total)",
                    min_value=1,
                    max_value=len(all_reads),
                    value=min(100, len(all_reads)),
                    step=10,
                )
                algo_choice = c_algo.selectbox(
                    "Matching algorithm",
                    options=["Naive", "Boyer-Moore", "Both"],
                    index=2,
                )
                run_clicked = c_run.button("Run Matching", type="primary", **STRETCH)
            else:
                run_clicked = False

        if all_reads and run_clicked:
            subset = all_reads[: int(num_reads)]
            algo_outputs: dict[str, dict] = {}
            with st.spinner("Matching reads on forward and reverse-complement strands..."):
                if algo_choice in ("Naive", "Both"):
                    n_rows, n_time = match_reads(subset, genome_seq, naive)
                    algo_outputs["Naive"] = {"rows": n_rows, "time": n_time}
                if algo_choice in ("Boyer-Moore", "Both"):
                    bm_rows, bm_time = match_reads(subset, genome_seq, boyer_moore)
                    algo_outputs["Boyer-Moore"] = {"rows": bm_rows, "time": bm_time}

            st.session_state["sm_last_run"] = {
                "genome": genome_info,
                "num_reads": len(subset),
                "algo_choice": algo_choice,
                "filename": uploaded_file.name,
                "outputs": algo_outputs,
            }

        last_run = st.session_state.get("sm_last_run")
        if last_run and last_run["genome"]["accession"] == genome_info["accession"]:
            outputs = last_run["outputs"]

            if last_run["algo_choice"] == "Both":
                n_rows = outputs["Naive"]["rows"]
                bm_rows = outputs["Boyer-Moore"]["rows"]
                consistent = all(
                    a["fwd_offsets"] == b["fwd_offsets"]
                    and a["rev_offsets"] == b["rev_offsets"]
                    for a, b in zip(n_rows, bm_rows)
                )
                if consistent:
                    st.success(
                        "Verification passed: Naive and Boyer-Moore returned identical offsets for every read."
                    )
                else:
                    st.warning("Mismatch detected between Naive and Boyer-Moore offsets.")

                col_l, col_r = st.columns(2, gap="large")
                with col_l:
                    st.subheader("Naive")
                    st.metric("Execution Time", f"{outputs['Naive']['time']:.4f} s")
                    st.dataframe(rows_to_df(n_rows), hide_index=True, height=320, **STRETCH)
                with col_r:
                    st.subheader("Boyer-Moore (Bad Character)")
                    st.metric("Execution Time", f"{outputs['Boyer-Moore']['time']:.4f} s")
                    st.dataframe(rows_to_df(bm_rows), hide_index=True, height=320, **STRETCH)
                primary_rows = bm_rows
            else:
                algo_name = last_run["algo_choice"]
                primary_rows = outputs[algo_name]["rows"]
                st.metric(f"{algo_name} Execution Time", f"{outputs[algo_name]['time']:.4f} s")
                st.dataframe(rows_to_df(primary_rows), hide_index=True, height=320, **STRETCH)

            with st.container(border=True):
                st.subheader("Read Alignment View")
                sel_col1, sel_col2 = st.columns(2, gap="large")
                read_names = [r["name"] for r in primary_rows]
                chosen_name = sel_col1.selectbox("Select a read to inspect", options=read_names)
                chosen = next(r for r in primary_rows if r["name"] == chosen_name)

                if not chosen["matched"]:
                    st.warning(f"Read `{chosen['name']}` did not match either strand of the genome.")
                else:
                    candidates: list[tuple[str, int, str]] = []
                    for off in chosen["fwd_offsets"]:
                        candidates.append(("forward", off, chosen["seq"]))
                    for off in chosen["rev_offsets"]:
                        candidates.append(("reverse", off, chosen["rc_seq"]))

                    labels = [f"{s} strand @ offset {o}" for s, o, _ in candidates]
                    picked_label = sel_col2.selectbox("Select match position", options=labels)
                    strand_label, offset_val, aligned_seq = candidates[labels.index(picked_label)]

                    if strand_label == "reverse":
                        st.caption(
                            f"Matched as the **reverse complement** of `{chosen['name']}` "
                            f"(original starts with `{chosen['seq'][:25]}...`)."
                        )
                    st.markdown(
                        alignment_block_html(genome_seq, aligned_seq, offset_val),
                        unsafe_allow_html=True,
                    )


# ===========================================================================
# Tab 3: Report
# ===========================================================================
with tab_report:
    section(
        "Matching Summary Report",
        "Overview of read mapping outcomes, strand breakdown, algorithm timings, and downloadable per-read results.",
    )

    last_run = st.session_state.get("sm_last_run")

    if not last_run:
        st.info("Run a search in the **Matching** tab first to generate the summary report.")
    else:
        g_info = last_run["genome"]
        total = last_run["num_reads"]
        outputs = last_run["outputs"]
        ref_algo = "Boyer-Moore" if "Boyer-Moore" in outputs else "Naive"
        rows = outputs[ref_algo]["rows"]

        matched_count = sum(1 for r in rows if r["matched"])
        unmatched_count = total - matched_count
        fwd_count = sum(1 for r in rows if r["fwd_offsets"])
        rev_only_count = sum(1 for r in rows if not r["fwd_offsets"] and r["rev_offsets"])

        with st.container(border=True):
            st.markdown(
                f"**Genome:** {g_info['description']} (`{g_info['accession']}`, {g_info['length']:,} bp)  \n"
                f"**Reads:** `{last_run['filename']}` ({total:,} reads matched)  \n"
                f"**Algorithm Used:** {last_run['algo_choice']}"
            )

        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Matched", f"{matched_count} ({matched_count / total * 100:.1f}%)")
        m2.metric("Not Matched", f"{unmatched_count} ({unmatched_count / total * 100:.1f}%)")
        m3.metric("Forward Strand", f"{fwd_count} ({fwd_count / total * 100:.1f}%)")
        m4.metric("Reverse Complement Only", f"{rev_only_count} ({rev_only_count / total * 100:.1f}%)")

        st.markdown("##### Execution Time")
        if len(outputs) == 2:
            t1, t2, t3 = st.columns(3)
            naive_t = outputs["Naive"]["time"]
            bm_t = outputs["Boyer-Moore"]["time"]
            speedup = naive_t / bm_t if bm_t > 0 else 0.0
            t1.metric("Naive", f"{naive_t:.4f} s")
            t2.metric("Boyer-Moore", f"{bm_t:.4f} s")
            t3.metric("Boyer-Moore Speedup", f"{speedup:.2f}×")
        else:
            algo_name, info = next(iter(outputs.items()))
            st.metric(algo_name, f"{info['time']:.4f} s")

        st.markdown("##### Per-Read Results")
        report_df = pd.DataFrame(
            [
                {
                    "name": r["name"],
                    "strand": r["strand"],
                    "offsets": r["offsets"],
                }
                for r in rows
            ]
        )
        st.dataframe(report_df, hide_index=True, height=280, **STRETCH)

        csv_bytes = report_df.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="Download Report (.csv)",
            data=csv_bytes,
            file_name=f"sequence_matching_{g_info['accession']}_{total}reads.csv",
            mime="text/csv",
            type="primary",
        )

footer()