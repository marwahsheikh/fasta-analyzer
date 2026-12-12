"""FASTA Sequence Analyzer - Streamlit app (MPL Class Project)."""
import io
import re
from collections import Counter
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

# ----------------------------------------------------------------------
# Core bioinformatics functions
# ----------------------------------------------------------------------
VALID_BASES = set("ACGT")
IUPAC = set("ACGTRYSWKMBDHVN")
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N",
              "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
              "B": "V", "V": "B", "D": "H", "H": "D"}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
STOP_CODONS = ("TAA", "TAG", "TGA")


def parse_fasta(text):
    """Parse FASTA text -> list of dicts (id, description, sequence)."""
    records, header, chunks = [], None, []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append(_make_record(header, chunks))
            header, chunks = line[1:].strip(), []
        else:
            if header is None:
                raise ValueError("File does not start with a '>' header line.")
            chunks.append(re.sub(r"\s+", "", line).upper())
    if header is not None:
        records.append(_make_record(header, chunks))
    if not records:
        raise ValueError("No FASTA records found.")
    return records


def _make_record(header, chunks):
    parts = header.split(None, 1)
    return {"id": parts[0] if parts else "unnamed",
            "description": parts[1] if len(parts) > 1 else "",
            "sequence": "".join(chunks)}


def validate(seq):
    """Return (is_valid, invalid_characters)."""
    invalid = sorted(set(seq) - IUPAC)
    return (len(invalid) == 0 and len(seq) > 0), invalid


def is_strict_dna(seq):
    return set(seq) <= VALID_BASES and len(seq) > 0


def composition(seq):
    c = Counter(seq)
    return {b: c.get(b, 0) for b in "ACGT"} | {"Other": sum(v for k, v in c.items() if k not in VALID_BASES)}


def gc_content(seq):
    return 100 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def at_content(seq):
    return 100 * (seq.count("A") + seq.count("T")) / len(seq) if seq else 0.0


def complement(seq):
    return "".join(COMPLEMENT.get(b, "N") for b in seq)


def reverse_complement(seq):
    return complement(seq)[::-1]


def transcribe(seq):
    return seq.replace("T", "U")


def translate(seq, frame=0, to_stop=False):
    prot = []
    for i in range(frame, len(seq) - 2, 3):
        aa = CODON_TABLE.get(seq[i:i + 3], "X")
        if aa == "*" and to_stop:
            break
        prot.append(aa)
    return "".join(prot)


def find_codons(seq, codons):
    """Return 1-based positions of the given codons in all positions (any frame)."""
    out = []
    for i in range(len(seq) - 2):
        if seq[i:i + 3] in codons:
            out.append(i + 1)
    return out


def find_orfs(seq, min_len_aa=30):
    """Simple ORFs on forward strand: ATG ... stop."""
    orfs = []
    for frame in range(3):
        i = frame
        while i < len(seq) - 2:
            if seq[i:i + 3] == "ATG":
                for j in range(i, len(seq) - 2, 3):
                    if seq[j:j + 3] in STOP_CODONS:
                        aa_len = (j - i) // 3
                        if aa_len >= min_len_aa:
                            orfs.append({"frame": frame + 1, "start": i + 1,
                                         "end": j + 3, "length_aa": aa_len})
                        i = j
                        break
            i += 3
    return orfs


def find_motif(seq, motif, allow_regex=False):
    """Return 1-based start positions (overlapping matches)."""
    motif = motif.upper().strip()
    if not motif:
        return []
    pattern = motif if allow_regex else re.escape(motif)
    return [m.start() + 1 for m in re.finditer(f"(?=({pattern}))", seq)]


def compare_sequences(a, b):
    """Pairwise comparison metrics for two sequences."""
    n = min(len(a), len(b))
    matches = sum(1 for i in range(n) if a[i] == b[i])
    identity = 100 * matches / n if n else 0.0

    def kmers(s, k=4):
        return {s[i:i + k] for i in range(len(s) - k + 1)}

    ka, kb = kmers(a), kmers(b)
    jacc = 100 * len(ka & kb) / len(ka | kb) if (ka | kb) else 0.0
    return {"len_a": len(a), "len_b": len(b),
            "identity_over_shorter_%": round(identity, 2),
            "shared_4mer_similarity_%": round(jacc, 2),
            "GC_difference_%": round(abs(gc_content(a) - gc_content(b)), 2)}


# ----------------------------------------------------------------------
# Plot helpers
# ----------------------------------------------------------------------
def fig_composition(summary_df):
    fig, ax = plt.subplots(figsize=(8, 4))
    summary_df.set_index("ID")[["A", "C", "G", "T"]].plot(kind="bar", ax=ax)
    ax.set_ylabel("Count")
    ax.set_title("Nucleotide Composition")
    ax.legend(title="Base")
    plt.xticks(rotation=45, ha="right")
    fig.tight_layout()
    return fig


def fig_bar(summary_df, col, title, color):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(summary_df["ID"], summary_df[col], color=color)
    ax.set_ylabel("%")
    ax.set_title(title)
    ax.set_ylim(0, 100)
    plt.xticks(rotation=45, ha="right")
    fig.tight_layout()
    return fig


def fig_length(summary_df):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].bar(summary_df["ID"], summary_df["Length"], color="#8e44ad")
    axes[0].set_title("Sequence Lengths")
    axes[0].set_ylabel("bp")
    axes[0].tick_params(axis="x", rotation=45)
    axes[1].hist(summary_df["Length"], bins=max(1, min(10, len(summary_df))),
                 color="#16a085", edgecolor="white")
    axes[1].set_title("Length Distribution")
    axes[1].set_xlabel("bp")
    axes[1].set_ylabel("Number of sequences")
    fig.tight_layout()
    return fig


def fig_to_png(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150)
    return buf.getvalue()


# ----------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------
def build_report(filename, records, summary_df, motif, motif_hits, frame):
    lines = ["FASTA SEQUENCE ANALYSIS REPORT",
             "=" * 60,
             f"Generated      : {datetime.now():%Y-%m-%d %H:%M}",
             f"FASTA file     : {filename}",
             f"Number of seqs : {len(records)}",
             "",
             "SEQUENCE SUMMARY", "-" * 60]
    for r, (_, row) in zip(records, summary_df.iterrows()):
        lines += [f"ID: {row['ID']}",
                  f"  Description : {r['description'] or '-'}",
                  f"  Valid       : {row['Valid']}",
                  f"  Length      : {row['Length']} bp",
                  f"  GC / AT     : {row['GC %']}% / {row['AT %']}%",
                  f"  Composition : A={row['A']} C={row['C']} G={row['G']} "
                  f"T={row['T']} Other={row['Other']}", ""]
    lines += ["MOTIF ANALYSIS", "-" * 60]
    if motif:
        lines.append(f"Motif searched: {motif}")
        for sid, hits in motif_hits.items():
            lines.append(f"  {sid}: {len(hits)} hit(s) at {hits if hits else '-'}")
    else:
        lines.append("No motif searched.")
    lines += ["", f"TRANSCRIPTION AND TRANSLATION (frame {frame + 1})", "-" * 60]
    for r in records:
        s = r["sequence"]
        lines += [f">{r['id']}", f"RNA    : {transcribe(s)}",
                  f"Protein: {translate(s, frame)}", ""]
    lines.append("Summary visualizations are available in the app (PNG download).")
    return "\n".join(lines)


# ----------------------------------------------------------------------
# Streamlit UI
# ----------------------------------------------------------------------
st.set_page_config(page_title="FASTA Sequence Analyzer", page_icon="🧬", layout="wide")
st.title("🧬 FASTA Sequence Analyzer")
st.caption("Upload a FASTA file with one or more DNA sequences, then pick an analysis.")

with st.sidebar:
    st.header("1. Input")
    uploaded = st.file_uploader("Upload FASTA file", type=["fa", "fasta", "fna", "txt"])
    use_sample = st.checkbox("Use sample data")
    st.header("2. Options")
    frame = st.selectbox("Reading frame", [1, 2, 3], index=0) - 1

SAMPLE = """>seq1 Sample gene A
ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG
>seq2 Sample gene B
ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGA
>seq3 Sample gene C
ATGGGGCCCAAATTTGGGCCCATGCCCGGGTTTAAATAA
"""

if uploaded is not None:
    text, fname = uploaded.getvalue().decode("utf-8", errors="replace"), uploaded.name
elif use_sample:
    text, fname = SAMPLE, "sample.fasta"
else:
    st.info("Upload a FASTA file (or tick 'Use sample data') in the sidebar to begin.")
    st.stop()

try:
    records = parse_fasta(text)
except ValueError as e:
    st.error(f"Could not parse file: {e}")
    st.stop()

rows = []
for r in records:
    s = r["sequence"]
    ok, bad = validate(s)
    comp = composition(s)
    rows.append({"ID": r["id"], "Description": r["description"],
                 "Valid": "Yes" if ok else f"No ({','.join(bad) or 'empty'})",
                 "Length": len(s), "GC %": round(gc_content(s), 2),
                 "AT %": round(at_content(s), 2), **comp})
summary_df = pd.DataFrame(rows)

tabs = st.tabs(["Overview", "Sequence Tools", "Codons & ORFs", "Motif Search",
                "Compare", "Charts", "Report & Export"])

# --- Overview ---
with tabs[0]:
    c1, c2, c3 = st.columns(3)
    c1.metric("File", fname)
    c2.metric("Sequences", len(records))
    c3.metric("Total bp", int(summary_df["Length"].sum()))
    st.dataframe(summary_df, use_container_width=True)
    invalid = summary_df[summary_df["Valid"] != "Yes"]
    if len(invalid):
        st.warning(f"{len(invalid)} sequence(s) contain non-IUPAC characters or are empty.")

# --- Sequence tools ---
with tabs[1]:
    sid = st.selectbox("Select sequence", [r["id"] for r in records], key="tool_seq")
    rec = next(r for r in records if r["id"] == sid)
    s = rec["sequence"]
    st.text(f"Description: {rec['description'] or '-'}")
    st.subheader("Complement")
    st.code(complement(s), language=None)
    st.subheader("Reverse complement")
    st.code(reverse_complement(s), language=None)
    st.subheader("RNA (transcription)")
    st.code(transcribe(s), language=None)
    st.subheader(f"Protein (translation, frame {frame + 1})")
    st.code(translate(s, frame), language=None)
    st.caption("'*' marks a stop codon, 'X' an unknown codon.")

# --- Codons / ORFs ---
with tabs[2]:
    sid = st.selectbox("Select sequence", [r["id"] for r in records], key="codon_seq")
    s = next(r for r in records if r["id"] == sid)["sequence"]
    starts = find_codons(s, ("ATG",))
    stops = find_codons(s, STOP_CODONS)
    c1, c2 = st.columns(2)
    c1.metric("Start codons (ATG)", len(starts))
    c1.write(starts or "None")
    c2.metric("Stop codons (TAA/TAG/TGA)", len(stops))
    c2.write(stops or "None")
    st.subheader("Open reading frames (forward strand)")
    min_aa = st.slider("Minimum ORF length (amino acids)", 1, 200, 10)
    orfs = find_orfs(s, min_aa)
    if orfs:
        st.dataframe(pd.DataFrame(orfs), use_container_width=True)
    else:
        st.write("No ORFs found with this threshold.")

# --- Motif search ---
with tabs[3]:
    motif = st.text_input("Motif (e.g. GAATTC)", value="")
    use_regex = st.checkbox("Treat motif as regular expression (e.g. TA[AG]GG)")
    motif_hits = {}
    if motif:
        try:
            for r in records:
                motif_hits[r["id"]] = find_motif(r["sequence"], motif, use_regex)
            st.dataframe(pd.DataFrame(
                [{"ID": k, "Hits": len(v), "Positions (1-based)": ", ".join(map(str, v)) or "-"}
                 for k, v in motif_hits.items()]), use_container_width=True)
        except re.error as e:
            st.error(f"Invalid regular expression: {e}")
            motif_hits = {}
    else:
        st.info("Enter a motif to search all sequences.")

# --- Compare ---
with tabs[4]:
    ids = [r["id"] for r in records]
    if len(ids) < 2:
        st.info("Upload a file with at least two sequences to compare.")
    else:
        picked = st.multiselect("Choose two or more sequences", ids, default=ids[:2])
        if len(picked) >= 2:
            seqs = {r["id"]: r["sequence"] for r in records}
            pair_rows = []
            for i in range(len(picked)):
                for j in range(i + 1, len(picked)):
                    m = compare_sequences(seqs[picked[i]], seqs[picked[j]])
                    pair_rows.append({"Seq A": picked[i], "Seq B": picked[j], **m})
            st.dataframe(pd.DataFrame(pair_rows), use_container_width=True)
            st.caption("Identity compares position-by-position (no alignment). "
                       "4-mer similarity is the Jaccard index of shared 4-mers.")

# --- Charts ---
with tabs[5]:
    figs = {"nucleotide_composition.png": fig_composition(summary_df),
            "gc_content.png": fig_bar(summary_df, "GC %", "GC Content Comparison", "#e67e22"),
            "at_content.png": fig_bar(summary_df, "AT %", "AT Content Comparison", "#2980b9"),
            "length_distribution.png": fig_length(summary_df)}
    for name, fig in figs.items():
        st.pyplot(fig)
        st.download_button(f"Download {name}", fig_to_png(fig), file_name=name,
                           mime="image/png", key=name)

# --- Report & export ---
with tabs[6]:
    report = build_report(fname, records, summary_df, motif, motif_hits, frame)
    st.text_area("Summary report", report, height=350)
    c1, c2 = st.columns(2)
    c1.download_button("Download report (.txt)", report, file_name="fasta_report.txt")
    c2.download_button("Download summary (.csv)", summary_df.to_csv(index=False),
                       file_name="fasta_summary.csv", mime="text/csv")
    if motif_hits:
        mdf = pd.DataFrame([{"ID": k, "Motif": motif, "Hits": len(v),
                             "Positions": ";".join(map(str, v))} for k, v in motif_hits.items()])
        st.download_button("Download motif results (.csv)", mdf.to_csv(index=False),
                           file_name="motif_results.csv", mime="text/csv")
