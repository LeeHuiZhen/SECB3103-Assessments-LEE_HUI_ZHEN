import streamlit as st
from ui_theme import footer, get_palette, hero, inject_css, section

st.set_page_config(
    page_title="SECB3103 Bioinformatics II Assessments",
    page_icon="🧬",
    layout="wide",
)
inject_css()
palette = get_palette()
hero("LEE HUI ZHEN · Matric: A24CS0259")

section(
    "Course Workbench Overview",
    "Hover over any card to gently flip it and view technical highlights, or select a module from the sidebar.",
)

st.markdown(
    f"""
<style>
.flip-grid {{
    display: grid;
    grid-template-columns: repeat(2, 1fr);
    gap: 1.25rem;
    margin-top: 0.75rem;
}}
@media (max-width: 768px) {{
    .flip-grid {{
        grid-template-columns: 1fr;
    }}
}}
.flip-card {{
    background-color: transparent;
    height: 255px;
    perspective: 1200px;
}}
.flip-card-inner {{
    position: relative;
    width: 100%;
    height: 100%;
    transition: transform 1.15s cubic-bezier(0.25, 0.8, 0.25, 1);
    transform-style: preserve-3d;
}}
.flip-card:hover .flip-card-inner {{
    transition-delay: 0.08s;
    transform: rotateY(180deg);
}}
.flip-front, .flip-back {{
    position: absolute;
    inset: 0;
    width: 100%;
    height: 100%;
    box-sizing: border-box;
    -webkit-backface-visibility: hidden;
    backface-visibility: hidden;
    border-radius: 16px;
    padding: 1.4rem;
    border: 1.5px solid {palette['BORDER']};
    box-shadow: {palette['SHADOW']};
    display: flex;
    flex-direction: column;
    justify-content: space-between;
}}
.flip-front {{
    background: {palette['SURFACE2']};
    color: {palette['TEXT']};
}}
.flip-back {{
    background: {palette['GRAD']};
    color: #ffffff !important;
    transform: rotateY(180deg);
    border-color: {palette['ACCENT']};
}}
.flip-title {{
    font-size: 1.35rem;
    font-weight: 750;
    margin: 0.3rem 0;
    color: {palette['TEXT']};
}}
.flip-back-title {{
    font-size: 1.3rem;
    font-weight: 750;
    margin: 0.2rem 0 0.55rem 0;
    color: #ffffff !important;
}}
.flip-sub {{
    font-weight: 650;
    font-size: 0.95rem;
    margin-bottom: 0.45rem;
    color: {palette['TEXT']};
}}
.flip-desc {{
    font-size: 0.88rem;
    color: {palette['MUTED']};
    line-height: 1.45;
}}
.flip-tag {{
    display: inline-block;
    align-self: flex-start;
    font-size: 0.78rem;
    font-weight: 650;
    color: {palette['ACCENT']};
    background: {palette['ACCENT_SOFT']};
    border: 1px solid {palette['ACCENT_LINE']};
    padding: 0.24rem 0.68rem;
    border-radius: 999px;
}}
.flip-back code {{
    background: rgba(255, 255, 255, 0.18) !important;
    color: #ffffff !important;
    padding: 1px 5px;
    border-radius: 5px;
}}
.flip-btn {{
    display: block;
    text-align: center;
    padding: 0.55rem 0.9rem;
    border-radius: 10px;
    background: rgba(255, 255, 255, 0.20);
    color: #ffffff !important;
    text-decoration: none !important;
    font-weight: 700;
    border: 1px solid rgba(255, 255, 255, 0.48);
    transition: background 0.25s ease;
}}
.flip-btn:hover {{
    background: rgba(255, 255, 255, 0.34);
}}
</style>

<div class="flip-grid">
  <div class="flip-card">
    <div class="flip-card-inner">
      <div class="flip-front">
        <div>
          <div style="font-size:1.85rem;">🧬</div>
          <div class="flip-title">Lab 1</div>
          <div class="flip-sub">Protein Retrieval &amp; Analysis</div>
          <div class="flip-desc">Retrieve protein sequences by UniProt ID and inspect basic biochemical properties.</div>
        </div>
        <span class="flip-tag">NCBI Entrez · Sequence Properties</span>
      </div>
      <div class="flip-back">
        <div>
          <div class="flip-back-title">🧬 Lab 1 Highlights</div>
          <p style="font-size:0.88rem;line-height:1.58;color:rgba(255,255,255,0.95);margin:0;">
            • Custom <code>retrieve_data()</code> &amp; <code>get_basic_analysis()</code><br>
            • Full FASTA sequence &amp; description view<br>
            • Length, MW, pI &amp; amino acid composition
          </p>
        </div>
        <a class="flip-btn" href="/lab1-LEE_HUI_ZHEN" target="_self">Open Lab 1 →</a>
      </div>
    </div>
  </div>

  <div class="flip-card">
    <div class="flip-card-inner">
      <div class="flip-front">
        <div>
          <div style="font-size:1.85rem;">🔬</div>
          <div class="flip-title">Lab 2</div>
          <div class="flip-sub">Pairwise Sequence Alignment</div>
          <div class="flip-desc">Global (Needleman-Wunsch) and local (Smith-Waterman) alignment with matrix backtrace.</div>
        </div>
        <span class="flip-tag">Global &amp; Local Dynamic Programming</span>
      </div>
      <div class="flip-back">
        <div>
          <div class="flip-back-title">🔬 Lab 2 Highlights</div>
          <p style="font-size:0.88rem;line-height:1.58;color:rgba(255,255,255,0.95);margin:0;">
            • Pure-Python DP matrix &amp; traceback<br>
            • Custom match, mismatch &amp; gap scores<br>
            • Interactive heatmap &amp; CSV export
          </p>
        </div>
        <a class="flip-btn" href="/lab2-LEE_HUI_ZHEN" target="_self">Open Lab 2 →</a>
      </div>
    </div>
  </div>

  <div class="flip-card">
    <div class="flip-card-inner">
      <div class="flip-front">
        <div>
          <div style="font-size:1.85rem;">🕸️</div>
          <div class="flip-title">Assignment 1</div>
          <div class="flip-sub">Conservation &amp; Connectivity</div>
          <div class="flip-desc">GSK3B PPI network, centrality metrics, family MSA, and evolutionary conservation.</div>
        </div>
        <span class="flip-tag">PPI Network · Centre-Star MSA</span>
      </div>
      <div class="flip-back">
        <div>
          <div class="flip-back-title">🕸️ Assignment 1 Highlights</div>
          <p style="font-size:0.88rem;line-height:1.58;color:rgba(255,255,255,0.95);margin:0;">
            • 21 proteins &amp; 78 STRING edges (GSK3B)<br>
            • Pure-Python Centre-Star MSA &amp; entropy<br>
            • 5 centralities &amp; Spearman correlation
          </p>
        </div>
        <a class="flip-btn" href="/assignment1-LEE_HUI_ZHEN" target="_self">Open Assignment 1 →</a>
      </div>
    </div>
  </div>

  <div class="flip-card">
    <div class="flip-card-inner">
      <div class="flip-front">
        <div>
          <div style="font-size:1.85rem;">🔎</div>
          <div class="flip-title">Lab: Sequence Matching</div>
          <div class="flip-sub">Exact Read Mapping to Phage Genomes</div>
          <div class="flip-desc">Fetch NCBI genomes and match FASTQ reads on both strands with Naive and Boyer-Moore.</div>
        </div>
        <span class="flip-tag">NCBI E-utilities · Boyer-Moore</span>
      </div>
      <div class="flip-back">
        <div>
          <div class="flip-back-title">🔎 Sequence Matching Highlights</div>
          <p style="font-size:0.88rem;line-height:1.58;color:rgba(255,255,255,0.95);margin:0;">
            • Live <code>fetch_genome()</code> for lambda &amp; phiX174<br>
            • Pure-Python <code>naive()</code>, <code>boyer_moore()</code> &amp; <code>revcomp()</code><br>
            • Read alignment view, timings &amp; CSV report
          </p>
        </div>
        <a class="flip-btn" href="/sequence_matching-LEE_HUI_ZHEN" target="_self">Open Sequence Matching →</a>
      </div>
    </div>
  </div>
</div>
""",
    unsafe_allow_html=True,
)

footer()