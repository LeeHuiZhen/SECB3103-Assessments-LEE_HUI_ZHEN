import urllib.request
import pandas as pd
import streamlit as st
from ui_theme import PALETTE, STRETCH, footer, hero, inject_css, section

try:
    from Bio import Entrez, SeqIO
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    BIO_AVAILABLE = True
    BIO_IMPORT_ERROR = ""
except Exception as exc:
    BIO_AVAILABLE = False
    BIO_IMPORT_ERROR = str(exc)

st.set_page_config(
    page_title="Lab 1 - Protein Retrieval",
    page_icon="🧬",
    layout="wide",
)
inject_css()
hero("Lab 1 · Protein Retrieval & Basic Analysis")

ENTREZ_EMAIL = "leehuizhen@graduate.utm.my"


def retrieve_data(id: str):
    if not BIO_AVAILABLE:
        raise RuntimeError(
            f"Biopython is not installed ({BIO_IMPORT_ERROR}). Run: pip install biopython"
        )
    Entrez.email = ENTREZ_EMAIL
    handle = Entrez.efetch(db="protein", id=id.strip(), rettype="fasta", retmode="text")
    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()
    if not len(record.seq):
        raise ValueError(f"Empty sequence returned for '{id}'.")
    return record


def get_basic_analysis(sequence):
    if not BIO_AVAILABLE:
        raise RuntimeError(
            f"Biopython is not installed ({BIO_IMPORT_ERROR}). Run: pip install biopython"
        )
    seq_str = str(sequence)
    seq_length = len(seq_str)
    seq_analysis = ProteinAnalysis(seq_str)
    aa_comp = seq_analysis.count_amino_acids()
    mw = seq_analysis.molecular_weight()
    pi = seq_analysis.isoelectric_point()
    return seq_length, aa_comp, mw, pi


@st.cache_data(show_spinner=False)
def fetch_uniprot_rest(accession: str) -> tuple[str, str, str]:
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    request = urllib.request.Request(url, headers={"User-Agent": "SECB3103-protein-analysis/1.0"})
    with urllib.request.urlopen(request, timeout=25) as response:
        text = response.read().decode("utf-8")
    lines = text.splitlines()
    if not lines:
        raise ValueError("Empty response from UniProt.")
    header = lines[0]
    sequence = "".join(line.strip() for line in lines[1:])
    if not sequence:
        raise ValueError("UniProt returned an empty sequence for this accession.")
    description = header.lstrip(">").strip()
    name = description.split()[0] if description else accession
    return name, description, sequence


@st.cache_data(show_spinner=False)
def cached_record(uniprot_id: str) -> tuple[str, str, str]:
    record = retrieve_data(uniprot_id)
    return record.name, record.description, str(record.seq)


def send_to_aligner(sequence: str) -> None:
    st.session_state["seq_a_text"] = sequence
    st.session_state["saved_seq_a"] = sequence
    st.session_state["handoff"] = True


section(
    "Protein Retrieval & Analysis",
    "Retrieve a protein sequence by UniProt ID and inspect its length, amino-acid "
    "composition, molecular weight, and isoelectric point.",
)

with st.form("retrieve_form"):
    input_col, button_col = st.columns([5, 1], vertical_alignment="bottom")
    protein_id = input_col.text_input("Enter UniProt ID", placeholder="e.g. P04637")
    submitted = button_col.form_submit_button("Retrieve", type="primary", **STRETCH)

if submitted:
    if protein_id.strip() == "":
        st.warning("Please enter a UniProt ID.")
    else:
        accession = protein_id.strip()
        if not BIO_AVAILABLE:
            st.error(
                f"Biopython is required for protein analysis (`pip install biopython`). "
                f"Details: {BIO_IMPORT_ERROR}"
            )
            st.stop()
        try:
            with st.spinner("Retrieving protein record..."):
                record_name, description, sequence = cached_record(accession)
                length, composition, molecular_weight, isoelectric = get_basic_analysis(sequence)
        except Exception:
            try:
                with st.spinner("Trying UniProt REST API..."):
                    record_name, description, sequence = fetch_uniprot_rest(accession)
                    length, composition, molecular_weight, isoelectric = get_basic_analysis(sequence)
            except Exception as exc:
                st.error(
                    f"Could not retrieve '{accession}'. Please check the UniProt ID and try again. ({exc})"
                )
                st.stop()
        st.session_state["lab1_result"] = {
            "id": record_name,
            "description": description,
            "sequence": sequence,
            "length": length,
            "composition": composition,
            "molecular_weight": molecular_weight,
            "isoelectric": isoelectric,
        }

result = st.session_state.get("lab1_result")
if not result:
    st.markdown(
        '<p class="muted">Enter a UniProt ID such as <code>P04637</code> or '
        "<code>P02144</code> and click <b>Retrieve</b>.</p>",
        unsafe_allow_html=True,
    )
else:
    metrics = st.columns(3, gap="large")
    metrics[0].metric("Sequence Length", f"{result['length']} aa")
    metrics[1].metric("Molecular Weight", f"{result['molecular_weight']:,.2f} Da")
    metrics[2].metric("Isoelectric Point (pI)", f"{result['isoelectric']:.2f}")

    left, right = st.columns([1.15, 1], gap="large")

    with left:
        with st.container(border=True):
            st.subheader("Retrieved Protein")
            st.write(f"**Name:** {result['id']}")
            st.write(f"**Description:** {result['description']}")
            st.write("**Sequence:**")
            st.text_area(
                "Sequence",
                value=result["sequence"],
                height=300,
                label_visibility="collapsed",
                key="lab1_sequence_box",
            )

    with right:
        with st.container(border=True):
            st.subheader("Basic Protein Analysis")
            composition_frame = pd.DataFrame(
                list(result["composition"].items()),
                columns=["Amino Acid", "Count"],
            )
            try:
                st.bar_chart(
                    composition_frame.set_index("Amino Acid"),
                    height=240,
                    color=PALETTE["ACCENT"],
                )
            except TypeError:
                st.bar_chart(composition_frame.set_index("Amino Acid"), height=240)
            st.dataframe(composition_frame, hide_index=True, height=210, **STRETCH)

    if st.button("Use sequence as Sequence A →", type="secondary"):
        send_to_aligner(result["sequence"])
        try:
            st.switch_page("pages/lab2-LEE_HUI_ZHEN.py")
        except Exception:
            st.success("Copied into **Sequence A**. Open **lab2-LEE_HUI_ZHEN** from the sidebar.")

footer()