import io
import re
import difflib
from collections import Counter

import pandas as pd
import streamlit as st
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen import canvas
from reportlab.lib.units import cm
from reportlab.lib.utils import simpleSplit


# =========================================================
# PAGE CONFIG
# =========================================================
st.set_page_config(
    page_title="Mini DNA Variant Annotation Tool",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)


# =========================================================
# CUSTOM CSS
# =========================================================
st.markdown(
    """
    <style>
    .stApp {
        background: #F6F8FC;
        color: #0F172A;
    }

    section[data-testid="stSidebar"] {
        background: #FFFFFF;
        border-right: 1px solid #E5E7EB;
    }

    .main .block-container {
        padding-top: 1.6rem;
        padding-bottom: 3rem;
        max-width: 1180px;
    }

    .hero {
        padding: 2rem 2.1rem;
        border-radius: 28px;
        background: linear-gradient(135deg, #0F172A 0%, #1E3A8A 56%, #2563EB 100%);
        border: 1px solid rgba(255,255,255,0.10);
        margin-bottom: 1.2rem;
        box-shadow: 0 20px 55px rgba(15, 23, 42, 0.18);
    }

    .hero h1 {
        font-size: 2.55rem;
        line-height: 1.08;
        letter-spacing: -0.04em;
        margin-bottom: .55rem;
        color: #FFFFFF;
    }

    .hero p {
        color: #DBEAFE;
        font-size: 1.03rem;
        line-height: 1.65;
        margin-bottom: 0;
        max-width: 850px;
    }

    .hero-badge {
        display: inline-block;
        background: rgba(255,255,255,0.14);
        color: #E0F2FE;
        border: 1px solid rgba(255,255,255,0.22);
        border-radius: 999px;
        padding: .35rem .75rem;
        font-size: .78rem;
        font-weight: 800;
        letter-spacing: .08em;
        margin-bottom: .75rem;
    }

    .chip-row {
        display: flex;
        flex-wrap: wrap;
        gap: .55rem;
        margin-top: 1.1rem;
    }

    .chip {
        background: rgba(255,255,255,0.14);
        border: 1px solid rgba(255,255,255,0.18);
        color: #FFFFFF;
        border-radius: 999px;
        padding: .42rem .72rem;
        font-size: .86rem;
        font-weight: 700;
    }

    .soft-card, .mini-card {
        background: #FFFFFF;
        border: 1px solid #E5E7EB;
        border-radius: 20px;
        padding: 1rem 1.05rem;
        box-shadow: 0 10px 30px rgba(15, 23, 42, 0.045);
        margin-bottom: 1rem;
        color: #0F172A;
    }

    .mini-card {
        min-height: 126px;
    }

    .mini-icon {
        width: 38px;
        height: 38px;
        border-radius: 13px;
        background: #EFF6FF;
        color: #1D4ED8;
        display: flex;
        align-items: center;
        justify-content: center;
        font-size: 1.18rem;
        font-weight: 900;
        margin-bottom: .65rem;
    }

    .mini-title {
        font-weight: 850;
        color: #0F172A;
        margin-bottom: .25rem;
        font-size: 1rem;
    }

    .mini-desc {
        color: #64748B;
        font-size: .91rem;
        line-height: 1.48;
    }

    .section-title {
        font-size: 1.32rem;
        font-weight: 900;
        letter-spacing: -0.02em;
        margin: .9rem 0 .25rem 0;
        color: #0F172A;
    }

    .section-kicker {
        color: #2563EB;
        font-size: .78rem;
        font-weight: 900;
        letter-spacing: .08em;
        text-transform: uppercase;
        margin-top: 1rem;
        margin-bottom: .1rem;
    }

    .small-muted {
        color: #64748B;
        font-size: .92rem;
        line-height: 1.55;
    }

    .status-good, .status-warn, .status-bad {
        padding: .9rem 1rem;
        border-radius: 16px;
        font-weight: 750;
        line-height: 1.45;
        box-shadow: 0 8px 22px rgba(15, 23, 42, 0.035);
    }

    .status-good {
        background: #ECFDF5;
        border: 1px solid #A7F3D0;
        color: #065F46;
    }

    .status-warn {
        background: #FFFBEB;
        border: 1px solid #FDE68A;
        color: #92400E;
    }

    .status-bad {
        background: #FEF2F2;
        border: 1px solid #FECACA;
        color: #991B1B;
    }

    .seq-box {
        font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", monospace;
        background: #0B1120;
        color: #E5E7EB;
        border-radius: 20px;
        padding: 1rem 1.1rem;
        line-height: 1.85;
        word-break: break-all;
        overflow-x: auto;
        border: 1px solid #1E293B;
        box-shadow: 0 14px 35px rgba(15, 23, 42, 0.18);
    }

    .seq-label {
        color: #93C5FD;
        font-weight: 900;
        margin-right: .45rem;
    }

    .mut-base {
        background: #FACC15;
        color: #111827;
        border-radius: 6px;
        padding: 1px 4px;
        font-weight: 900;
        margin: 0 1px;
    }

    .case-ok, .case-clear {
        padding: 1rem 1.05rem;
        border-radius: 18px;
        font-weight: 700;
        line-height: 1.5;
        box-shadow: 0 8px 24px rgba(15, 23, 42, 0.04);
        min-height: 128px;
    }

    .case-ok {
        background: #FFF7ED;
        border: 1px solid #FDBA74;
        color: #9A3412;
    }

    .case-clear {
        background: #F8FAFC;
        border: 1px solid #CBD5E1;
        color: #334155;
    }

    .helper-note {
        background: #EFF6FF;
        border: 1px solid #BFDBFE;
        color: #1E3A8A;
        border-radius: 16px;
        padding: .85rem .95rem;
        font-size: .92rem;
        line-height: 1.55;
        margin-bottom: 1rem;
    }

    div[data-testid="stMetric"] {
        background: #FFFFFF;
        border: 1px solid #E5E7EB;
        border-radius: 18px;
        padding: .95rem 1rem;
        box-shadow: 0 8px 24px rgba(15, 23, 42, 0.04);
    }

    div[data-testid="stMetricValue"] {
        color: #0F172A;
        font-size: 1.55rem;
        font-weight: 900;
    }

    div[data-testid="stMetricLabel"] {
        color: #475569;
        font-weight: 750;
    }

    .stButton > button {
        border-radius: 14px;
        min-height: 2.85rem;
        font-weight: 850;
    }

    .stDownloadButton > button {
        border-radius: 14px;
        min-height: 2.75rem;
        font-weight: 850;
    }

    div[data-testid="stTabs"] button {
        font-weight: 750;
    }

    div[data-testid="stDataFrame"] {
        background: #FFFFFF;
        border-radius: 16px;
    }
    </style>
    """,
    unsafe_allow_html=True,
)



# =========================================================
# CODON TABLE
# Input DNA is assumed as coding strand, then T is converted to U.
# =========================================================
CODON_TABLE = {
    # Phenylalanine / Leucine
    "UUU": "Phenylalanine", "UUC": "Phenylalanine",
    "UUA": "Leucine", "UUG": "Leucine",
    "CUU": "Leucine", "CUC": "Leucine", "CUA": "Leucine", "CUG": "Leucine",

    # Isoleucine / Methionine
    "AUU": "Isoleucine", "AUC": "Isoleucine", "AUA": "Isoleucine",
    "AUG": "Methionine",

    # Valine
    "GUU": "Valine", "GUC": "Valine", "GUA": "Valine", "GUG": "Valine",

    # Serine
    "UCU": "Serine", "UCC": "Serine", "UCA": "Serine", "UCG": "Serine",
    "AGU": "Serine", "AGC": "Serine",

    # Proline
    "CCU": "Proline", "CCC": "Proline", "CCA": "Proline", "CCG": "Proline",

    # Threonine
    "ACU": "Threonine", "ACC": "Threonine", "ACA": "Threonine", "ACG": "Threonine",

    # Alanine
    "GCU": "Alanine", "GCC": "Alanine", "GCA": "Alanine", "GCG": "Alanine",

    # Tyrosine / Stop
    "UAU": "Tyrosine", "UAC": "Tyrosine",
    "UAA": "Stop", "UAG": "Stop",

    # Histidine / Glutamine
    "CAU": "Histidine", "CAC": "Histidine",
    "CAA": "Glutamine", "CAG": "Glutamine",

    # Asparagine / Lysine
    "AAU": "Asparagine", "AAC": "Asparagine",
    "AAA": "Lysine", "AAG": "Lysine",

    # Aspartic Acid / Glutamic Acid
    "GAU": "Aspartic Acid", "GAC": "Aspartic Acid",
    "GAA": "Glutamic Acid", "GAG": "Glutamic Acid",

    # Cysteine / Tryptophan / Stop
    "UGU": "Cysteine", "UGC": "Cysteine",
    "UGA": "Stop",
    "UGG": "Tryptophan",

    # Arginine
    "CGU": "Arginine", "CGC": "Arginine", "CGA": "Arginine", "CGG": "Arginine",
    "AGA": "Arginine", "AGG": "Arginine",

    # Glycine
    "GGU": "Glycine", "GGC": "Glycine", "GGA": "Glycine", "GGG": "Glycine",
}


SAMPLE_CASES = {
    "Pilih contoh kasus": {
        "ref": "",
        "sample": "",
        "description": "Gunakan input manual atau pilih salah satu contoh di bawah."
    },
    "Silent mutation - GAA → GAG": {
        "ref": "ATGGAATTT",
        "sample": "ATGGAGTTT",
        "description": "Kodon berubah, tetapi asam amino tetap Glutamic Acid."
    },
    "Missense mutation / Sickle Cell pattern - GAG → GTG": {
        "ref": "ATGGAGTTT",
        "sample": "ATGGTGTTT",
        "description": "Glutamic Acid berubah menjadi Valine."
    },
    "Nonsense mutation - TGG → TGA": {
        "ref": "ATGTGGTTT",
        "sample": "ATGTGATTT",
        "description": "Tryptophan berubah menjadi Stop codon."
    },
    "Frameshift insertion - tambah 1 basa": {
        "ref": "ATGGAGTTT",
        "sample": "ATGGGAGTTT",
        "description": "Insertion 1 basa menyebabkan panjang berubah dan berpotensi frameshift."
    },
    "Frameshift deletion - hilang 1 basa": {
        "ref": "ATGGAGTTT",
        "sample": "ATGGAGTT",
        "description": "Deletion 1 basa menyebabkan panjang berubah dan berpotensi frameshift."
    },
    "Huntington pattern - CAG repeat expansion": {
        "ref": "ATG" + ("CAG" * 20) + "TAA",
        "sample": "ATG" + ("CAG" * 40) + "TAA",
        "description": "Sample memiliki pengulangan CAG lebih dari 36 kali."
    },
}


# =========================================================
# HELPER FUNCTIONS
# =========================================================
def normalize_sequence(seq: str) -> str:
    """Normalize DNA sequence: remove FASTA headers, spaces, and non-visible whitespace."""
    if not seq:
        return ""
    lines = []
    for line in seq.splitlines():
        line = line.strip()
        if not line or line.startswith(">"):
            continue
        lines.append(line)
    seq = "".join(lines)
    seq = re.sub(r"\s+", "", seq)
    return seq.upper()


def validate_dna(seq: str) -> tuple[bool, list[str]]:
    """Validate DNA sequence. Only A, T, C, G are accepted."""
    if not seq:
        return False, []
    invalid = sorted(set([base for base in seq if base not in {"A", "T", "C", "G"}]))
    return len(invalid) == 0, invalid


def split_invalid_characters(invalid_chars: list[str]) -> tuple[list[str], list[str]]:
    """
    Separate ambiguous nucleotide codes from truly invalid characters.
    Ambiguous codes are common in biological FASTA files but are outside this tool scope.
    """
    ambiguity_codes = {"N", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V"}
    ambiguous = [char for char in invalid_chars if char in ambiguity_codes]
    other_invalid = [char for char in invalid_chars if char not in ambiguity_codes]
    return ambiguous, other_invalid


def build_validation_message(label: str, seq: str, invalid_chars: list[str]) -> str:
    """Create a clearer validation message for invalid DNA input."""
    if not seq:
        return f"{label} masih kosong."

    ambiguous, other_invalid = split_invalid_characters(invalid_chars)
    messages = []

    if ambiguous:
        messages.append(
            "ditemukan kode basa ambigu "
            + ", ".join(ambiguous)
            + ". Sistem saat ini hanya menerima basa standar A, T, C, dan G"
        )

    if other_invalid:
        messages.append(
            "ditemukan karakter tidak valid "
            + ", ".join(other_invalid)
        )

    return "; ".join(messages) + "." if messages else "Sekuens tidak valid."


def get_sequence_warnings(seq: str, label: str) -> list[str]:
    """Return non-blocking warnings for sequence quality and translation assumption."""
    warnings = []

    if not seq:
        return warnings

    if len(seq) % 3 != 0:
        warnings.append(
            f"{label}: panjang sekuens {len(seq)} bp tidak habis dibagi 3, sehingga dapat menghasilkan kodon tidak lengkap di akhir sekuens."
        )

    start_pos = seq.find("ATG")
    if start_pos == -1:
        warnings.append(
            f"{label}: start codon ATG tidak ditemukan. Translasi akan dimulai dari awal sekuens sebagai penyederhanaan sistem."
        )
    else:
        warnings.append(
            f"{label}: start codon ATG ditemukan pada posisi basa ke-{start_pos + 1}."
        )

    return warnings


def build_interpretation(summary: dict, mutation_df: pd.DataFrame, case_results: list[dict]) -> str:
    """Build a short automatic interpretation for non-technical users."""
    if mutation_df.empty:
        interpretation = (
            "Tidak ditemukan perbedaan antara DNA referensi dan DNA sampel pada analisis sekuens yang dilakukan."
        )
    else:
        mutation_count = len(mutation_df)
        change_counts = Counter(mutation_df["Jenis Perubahan"].astype(str).tolist())
        impact_counts = Counter(mutation_df["Dampak"].astype(str).tolist())

        dominant_change = change_counts.most_common(1)[0][0]
        dominant_impact = impact_counts.most_common(1)[0][0]

        interpretation = (
            f"Sistem menemukan {mutation_count} baris perubahan sekuens. "
            f"Perubahan yang paling dominan adalah {dominant_change}, "
            f"dengan dampak utama berupa {dominant_impact}."
        )

    detected_cases = [
        item["Studi Kasus"] for item in case_results if item["Status"] == "Pola terdeteksi"
    ]

    if detected_cases:
        interpretation += (
            " Selain itu, ditemukan pola yang berkaitan dengan indikasi "
            + ", ".join(detected_cases)
            + "."
        )
    else:
        interpretation += " Tidak ditemukan pola studi kasus yang terpenuhi."

    interpretation += " Hasil ini bersifat indikatif dan tidak digunakan sebagai diagnosis medis."
    return interpretation


def parse_fasta(content: str) -> list[dict]:
    """Parse a FASTA text and return list of sequences with headers."""
    records = []
    current_header = None
    current_seq = []

    for raw_line in content.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header is not None:
                records.append({
                    "header": current_header,
                    "sequence": normalize_sequence("".join(current_seq))
                })
            current_header = line[1:].strip() or f"sequence_{len(records) + 1}"
            current_seq = []
        else:
            current_seq.append(line)

    if current_header is not None:
        records.append({
            "header": current_header,
            "sequence": normalize_sequence("".join(current_seq))
        })

    # If plain text has no FASTA header, treat it as one sequence.
    if not records and content.strip():
        records.append({
            "header": "uploaded_sequence",
            "sequence": normalize_sequence(content)
        })

    return records


def dna_to_mrna(codon: str) -> str:
    return codon.upper().replace("T", "U")


def translate_codon(codon: str) -> str:
    if len(codon) != 3:
        return "Incomplete codon"
    mrna = dna_to_mrna(codon)
    return CODON_TABLE.get(mrna, "Unknown")


def split_codons(seq: str) -> list[str]:
    return [seq[i:i + 3] for i in range(0, len(seq), 3)]


def translate_sequence(seq: str) -> pd.DataFrame:
    rows = []
    for idx, codon in enumerate(split_codons(seq), start=1):
        mrna = dna_to_mrna(codon) if len(codon) == 3 else "-"
        aa = translate_codon(codon)
        rows.append({
            "No. Kodon": idx,
            "DNA Kodon": codon,
            "mRNA Kodon": mrna,
            "Asam Amino": aa,
        })
    return pd.DataFrame(rows)


def hamming_distance(a: str, b: str) -> int | None:
    if len(a) != len(b):
        return None
    return sum(ch1 != ch2 for ch1, ch2 in zip(a, b))


def classify_codon_impact(ref_codon: str, sample_codon: str) -> str:
    if len(ref_codon) != 3 or len(sample_codon) != 3:
        return "Incomplete codon"
    if ref_codon == sample_codon:
        return "No mutation"

    ref_aa = translate_codon(ref_codon)
    sample_aa = translate_codon(sample_codon)

    if ref_aa == sample_aa:
        return "Silent mutation"
    if sample_aa == "Stop" and ref_aa != "Stop":
        return "Nonsense mutation"
    return "Missense mutation"


def detect_mutations(ref_seq: str, sample_seq: str) -> pd.DataFrame:
    rows = []

    if not ref_seq or not sample_seq:
        return pd.DataFrame(rows)

    if len(ref_seq) == len(sample_seq):
        max_complete_codons = min(len(ref_seq), len(sample_seq)) // 3

        for codon_index in range(max_complete_codons):
            start = codon_index * 3
            end = start + 3
            ref_codon = ref_seq[start:end]
            sample_codon = sample_seq[start:end]

            if ref_codon != sample_codon:
                rows.append({
                    "Posisi": f"{start + 1}-{end}",
                    "No. Kodon": codon_index + 1,
                    "Jenis Perubahan": "Substitution",
                    "DNA Referensi": ref_codon,
                    "DNA Sampel": sample_codon,
                    "Asam Amino Referensi": translate_codon(ref_codon),
                    "Asam Amino Sampel": translate_codon(sample_codon),
                    "Dampak": classify_codon_impact(ref_codon, sample_codon),
                    "Hamming Distance": hamming_distance(ref_codon, sample_codon),
                })

        # Handle trailing incomplete codon if any.
        trailing_start = max_complete_codons * 3
        if trailing_start < len(ref_seq):
            ref_tail = ref_seq[trailing_start:]
            sample_tail = sample_seq[trailing_start:]
            if ref_tail != sample_tail:
                rows.append({
                    "Posisi": f"{trailing_start + 1}-{len(ref_seq)}",
                    "No. Kodon": max_complete_codons + 1,
                    "Jenis Perubahan": "Substitution / incomplete codon",
                    "DNA Referensi": ref_tail,
                    "DNA Sampel": sample_tail,
                    "Asam Amino Referensi": "Incomplete codon",
                    "Asam Amino Sampel": "Incomplete codon",
                    "Dampak": "Incomplete codon",
                    "Hamming Distance": hamming_distance(ref_tail, sample_tail),
                })

    else:
        matcher = difflib.SequenceMatcher(None, ref_seq, sample_seq)
        for tag, i1, i2, j1, j2 in matcher.get_opcodes():
            if tag == "equal":
                continue

            ref_part = ref_seq[i1:i2] if i1 != i2 else "-"
            sample_part = sample_seq[j1:j2] if j1 != j2 else "-"
            delta = (j2 - j1) - (i2 - i1)

            if tag == "insert":
                change_type = "Insertion"
            elif tag == "delete":
                change_type = "Deletion"
            elif tag == "replace" and (i2 - i1) == (j2 - j1):
                change_type = "Substitution"
            else:
                change_type = "Replacement / indel"

            if delta != 0 and abs(delta) % 3 != 0:
                impact = "Frameshift mutation"
            elif delta != 0 and abs(delta) % 3 == 0:
                impact = "In-frame insertion/deletion"
            else:
                impact = "Sequence alteration"

            codon_no = (i1 // 3) + 1
            ref_codon_start = (codon_no - 1) * 3
            ref_codon = ref_seq[ref_codon_start:ref_codon_start + 3]
            sample_codon = sample_seq[ref_codon_start:ref_codon_start + 3]

            rows.append({
                "Posisi": f"Ref {i1 + 1}-{i2} / Sample {j1 + 1}-{j2}",
                "No. Kodon": codon_no,
                "Jenis Perubahan": change_type,
                "DNA Referensi": ref_part,
                "DNA Sampel": sample_part,
                "Asam Amino Referensi": translate_codon(ref_codon) if len(ref_codon) == 3 else "Incomplete codon",
                "Asam Amino Sampel": translate_codon(sample_codon) if len(sample_codon) == 3 else "Incomplete codon",
                "Dampak": impact,
                "Hamming Distance": "-",
            })

    return pd.DataFrame(rows)


def max_consecutive_repeat(seq: str, motif: str = "CAG") -> int:
    """Find maximum consecutive motif repeats in a sequence."""
    max_count = 0
    motif_len = len(motif)

    for i in range(len(seq)):
        count = 0
        pos = i
        while seq[pos:pos + motif_len] == motif:
            count += 1
            pos += motif_len
        max_count = max(max_count, count)

    return max_count


def analyze_case_patterns(ref_seq: str, sample_seq: str) -> list[dict]:
    cases = []

    # Sickle Cell Disease pattern: scan raw position so real FASTA with UTR still can be checked.
    found_scd_positions = []
    for pos in range(max(0, min(len(ref_seq), len(sample_seq)) - 2)):
        ref_codon = ref_seq[pos:pos + 3]
        sample_codon = sample_seq[pos:pos + 3]
        if ref_codon == "GAG" and sample_codon == "GTG":
            found_scd_positions.append(pos + 1)

    if found_scd_positions:
        cases.append({
            "Studi Kasus": "Sickle Cell Disease",
            "Status": "Pola terdeteksi",
            "Detail": f"Ditemukan perubahan GAG → GTG pada posisi basa ke-{', '.join(map(str, found_scd_positions))}.",
            "Catatan": "Output bersifat indikatif, bukan diagnosis medis.",
        })
    else:
        cases.append({
            "Studi Kasus": "Sickle Cell Disease",
            "Status": "Tidak terdeteksi",
            "Detail": "Tidak ditemukan pola perubahan GAG → GTG.",
            "Catatan": "Output bersifat indikatif, bukan diagnosis medis.",
        })

    # Huntington Disease pattern: CAG repeat > 36
    sample_cag = max_consecutive_repeat(sample_seq, "CAG")
    if sample_cag > 36:
        cases.append({
            "Studi Kasus": "Huntington Disease",
            "Status": "Pola terdeteksi",
            "Detail": f"Ditemukan CAG repeat sebanyak {sample_cag} kali pada DNA sampel.",
            "Catatan": "Threshold sistem: CAG repeat > 36. Output bersifat indikatif.",
        })
    else:
        cases.append({
            "Studi Kasus": "Huntington Disease",
            "Status": "Tidak terdeteksi",
            "Detail": f"CAG repeat maksimum pada sampel: {sample_cag} kali.",
            "Catatan": "Threshold sistem: CAG repeat > 36. Output bersifat indikatif.",
        })

    return cases


def highlight_pair(ref_seq: str, sample_seq: str, limit: int = 900) -> tuple[str, str, bool]:
    """Create HTML-highlighted reference and sample sequences."""
    trimmed = False
    if max(len(ref_seq), len(sample_seq)) > limit:
        ref_display = ref_seq[:limit]
        sample_display = sample_seq[:limit]
        trimmed = True
    else:
        ref_display = ref_seq
        sample_display = sample_seq

    if len(ref_display) == len(sample_display):
        ref_html = []
        sample_html = []
        for a, b in zip(ref_display, sample_display):
            if a != b:
                ref_html.append(f"<span class='mut-base'>{a}</span>")
                sample_html.append(f"<span class='mut-base'>{b}</span>")
            else:
                ref_html.append(a)
                sample_html.append(b)
        return "".join(ref_html), "".join(sample_html), trimmed

    matcher = difflib.SequenceMatcher(None, ref_display, sample_display)
    ref_html = []
    sample_html = []

    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        ref_part = ref_display[i1:i2]
        sample_part = sample_display[j1:j2]
        if tag == "equal":
            ref_html.append(ref_part)
            sample_html.append(sample_part)
        else:
            ref_html.append(f"<span class='mut-base'>{ref_part or '-'}</span>")
            sample_html.append(f"<span class='mut-base'>{sample_part or '-'}</span>")

    return "".join(ref_html), "".join(sample_html), trimmed


def make_summary(ref_seq: str, sample_seq: str, mutation_df: pd.DataFrame, case_results: list[dict]) -> dict:
    hd = hamming_distance(ref_seq, sample_seq)
    return {
        "Panjang DNA Referensi": len(ref_seq),
        "Panjang DNA Sampel": len(sample_seq),
        "Selisih Panjang": len(sample_seq) - len(ref_seq),
        "Hamming Distance": hd if hd is not None else "Tidak dihitung karena panjang berbeda",
        "Jumlah Baris Mutasi": 0 if mutation_df.empty else len(mutation_df),
        "Maksimum CAG Repeat Sampel": max_consecutive_repeat(sample_seq, "CAG"),
        "Indikasi Pola": ", ".join(
            [item["Studi Kasus"] for item in case_results if item["Status"] == "Pola terdeteksi"]
        ) or "Tidak ada pola studi kasus yang terdeteksi",
    }


def df_to_csv_bytes(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False).encode("utf-8")


def build_pdf_report(summary: dict, mutation_df: pd.DataFrame, case_results: list[dict], interpretation: str = "") -> bytes:
    """
    Membuat PDF menggunakan ReportLab.
    Versi ini lebih stabil untuk Streamlit karena memakai ReportLab.
    """
    buffer = io.BytesIO()
    pdf = canvas.Canvas(buffer, pagesize=A4)

    page_width, page_height = A4
    left_margin = 2 * cm
    right_margin = 2 * cm
    top_margin = 2 * cm
    bottom_margin = 2 * cm
    usable_width = page_width - left_margin - right_margin

    y = page_height - top_margin

    def clean_text(value):
        text = str(value)
        replacements = {
            "→": "->",
            "≤": "<=",
            "≥": ">=",
            "–": "-",
            "—": "-",
            "’": "'",
            "“": '"',
            "”": '"',
            "\n": " ",
            "\t": " ",
        }
        for old, new in replacements.items():
            text = text.replace(old, new)
        return text

    def new_page():
        nonlocal y
        pdf.showPage()
        y = page_height - top_margin

    def write_wrapped(text, font_name="Helvetica", font_size=10, leading=14, space_after=4):
        nonlocal y
        text = clean_text(text)
        pdf.setFont(font_name, font_size)

        lines = simpleSplit(text, font_name, font_size, usable_width)

        # If any line is still too long because it has a long unbroken token,
        # split it manually as a fallback.
        safe_lines = []
        for line in lines:
            if pdf.stringWidth(line, font_name, font_size) <= usable_width:
                safe_lines.append(line)
            else:
                chunk = ""
                for ch in line:
                    if pdf.stringWidth(chunk + ch, font_name, font_size) <= usable_width:
                        chunk += ch
                    else:
                        safe_lines.append(chunk)
                        chunk = ch
                if chunk:
                    safe_lines.append(chunk)

        for line in safe_lines:
            if y < bottom_margin:
                new_page()
                pdf.setFont(font_name, font_size)
            pdf.drawString(left_margin, y, line)
            y -= leading

        y -= space_after

    def write_heading(text):
        write_wrapped(text, font_name="Helvetica-Bold", font_size=13, leading=16, space_after=6)

    # Title
    write_wrapped("Mini DNA Variant Annotation Tool", font_name="Helvetica-Bold", font_size=16, leading=20, space_after=8)
    write_wrapped(
        "Laporan ringkas hasil analisis mutasi DNA. Output sistem bersifat indikatif dan bukan diagnosis medis.",
        font_name="Helvetica",
        font_size=10,
        leading=14,
        space_after=10,
    )

    # Summary
    write_heading("Ringkasan Analisis")
    for key, value in summary.items():
        write_wrapped(f"- {key}: {value}", font_size=10, leading=13, space_after=1)

    if interpretation:
        y -= 6
        write_heading("Interpretasi Otomatis")
        write_wrapped(interpretation, font_size=10, leading=13, space_after=2)

    y -= 6

    # Case patterns
    write_heading("Studi Kasus")
    for item in case_results:
        write_wrapped(
            f"- {item['Studi Kasus']}: {item['Status']} | {item['Detail']}",
            font_size=10,
            leading=13,
            space_after=2,
        )
        write_wrapped(
            f"  Catatan: {item['Catatan']}",
            font_size=9,
            leading=12,
            space_after=4,
        )

    y -= 6

    # Mutation table
    write_heading("Tabel Mutasi")
    if mutation_df.empty:
        write_wrapped("Tidak ditemukan perubahan pada sekuens yang dianalisis.", font_size=10)
    else:
        for idx, row in mutation_df.head(30).iterrows():
            line = (
                f"{idx + 1}. Posisi: {row.get('Posisi', '-')}; "
                f"Kodon: {row.get('No. Kodon', '-')}; "
                f"Jenis: {row.get('Jenis Perubahan', '-')}; "
                f"Ref: {row.get('DNA Referensi', '-')}; "
                f"Sample: {row.get('DNA Sampel', '-')}; "
                f"Dampak: {row.get('Dampak', '-')}"
            )
            write_wrapped(line, font_size=9, leading=12, space_after=2)

        if len(mutation_df) > 30:
            write_wrapped(f"... {len(mutation_df) - 30} baris lainnya tersedia pada file CSV.", font_size=9)

    pdf.save()
    buffer.seek(0)
    return buffer.getvalue()

def render_case_card(case: dict):
    if case["Status"] == "Pola terdeteksi":
        st.markdown(
            f"""
            <div class="case-ok">
                🧬 <b>{case['Studi Kasus']}</b><br>
                {case['Status']}<br>
                <span style="font-weight:500;">{case['Detail']}</span><br>
                <span class="small-muted">{case['Catatan']}</span>
            </div>
            """,
            unsafe_allow_html=True,
        )
    else:
        st.markdown(
            f"""
            <div class="case-clear">
                ✅ <b>{case['Studi Kasus']}</b><br>
                {case['Status']}<br>
                <span style="font-weight:500;">{case['Detail']}</span><br>
                <span class="small-muted">{case['Catatan']}</span>
            </div>
            """,
            unsafe_allow_html=True,
        )




# =========================================================
# FINAL VISUAL OVERRIDE: DARK SIDEBAR + LIGHT HEADER
# =========================================================
st.markdown(
    """
    <style>
    /* Make Streamlit top header blend with the page */
    header[data-testid="stHeader"] {
        background: #F6F8FC !important;
        box-shadow: none !important;
    }

    div[data-testid="stDecoration"] {
        display: none !important;
    }

    /* Use a dark sidebar to avoid white-on-white issues in dark browser theme */
    section[data-testid="stSidebar"] {
        background: linear-gradient(180deg, #0F172A 0%, #111827 100%) !important;
        border-right: 1px solid #1F2937 !important;
    }

    section[data-testid="stSidebar"] * {
        color: #E5E7EB !important;
        opacity: 1 !important;
    }

    section[data-testid="stSidebar"] h1,
    section[data-testid="stSidebar"] h2,
    section[data-testid="stSidebar"] h3,
    section[data-testid="stSidebar"] h4,
    section[data-testid="stSidebar"] strong {
        color: #FFFFFF !important;
    }

    section[data-testid="stSidebar"] .stCaption,
    section[data-testid="stSidebar"] small,
    section[data-testid="stSidebar"] p {
        color: #CBD5E1 !important;
    }

    section[data-testid="stSidebar"] hr {
        border-color: #334155 !important;
    }

    /* Sidebar info box must not become unreadable */
    section[data-testid="stSidebar"] .stAlert,
    section[data-testid="stSidebar"] div[data-testid="stAlert"] {
        background: #1E293B !important;
        border: 1px solid #334155 !important;
        color: #E5E7EB !important;
    }

    section[data-testid="stSidebar"] .stAlert *,
    section[data-testid="stSidebar"] div[data-testid="stAlert"] * {
        color: #E5E7EB !important;
    }

    /* Main area stays light and readable */
    .stApp,
    .main,
    .block-container {
        background: #F6F8FC !important;
    }

    /* Main labels and controls */
    .main label,
    .main p,
    .main span,
    .main li,
    .main div[data-testid="stMarkdownContainer"] {
        color: #0F172A !important;
        opacity: 1 !important;
    }

    /* Muted text classes */
    .mini-desc,
    .small-muted,
    .section-desc {
        color: #64748B !important;
    }

    /* Preserve white text only inside hero/chips */
    .hero,
    .hero *,
    .chip,
    .chip *,
    .hero-badge,
    .hero-badge * {
        color: #FFFFFF !important;
    }

    .hero p {
        color: #DBEAFE !important;
    }

    /* Make radio and tab text readable */
    div[data-testid="stRadio"] label,
    div[data-testid="stRadio"] label *,
    button[data-baseweb="tab"],
    button[data-baseweb="tab"] * {
        color: #0F172A !important;
        opacity: 1 !important;
        font-weight: 700 !important;
    }

    button[data-baseweb="tab"][aria-selected="true"],
    button[data-baseweb="tab"][aria-selected="true"] * {
        color: #2563EB !important;
    }

    /* Selectbox/text area labels */
    div[data-testid="stSelectbox"] label,
    div[data-testid="stSelectbox"] label *,
    div[data-testid="stTextArea"] label,
    div[data-testid="stTextArea"] label *,
    div[data-testid="stFileUploader"] label,
    div[data-testid="stFileUploader"] label * {
        color: #0F172A !important;
        opacity: 1 !important;
        font-weight: 750 !important;
    }

    /* Notes/cards keep their intended colors */
    .helper-note,
    .helper-note * {
        color: #1E3A8A !important;
    }

    .status-good,
    .status-good * {
        color: #065F46 !important;
    }

    .status-warn,
    .status-warn * {
        color: #92400E !important;
    }

    .status-bad,
    .status-bad * {
        color: #991B1B !important;
    }

    .case-ok,
    .case-ok * {
        color: #9A3412 !important;
    }

    .case-clear,
    .case-clear * {
        color: #334155 !important;
    }

    .seq-box,
    .seq-box * {
        color: #E5E7EB !important;
    }

    .seq-label {
        color: #93C5FD !important;
    }

    .mut-base {
        color: #111827 !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
)




# =========================================================
# FINAL UI THEME: FUTURISTIC BIOINFORMATICS
# =========================================================
st.markdown(
    """
    <style>
    /* ====== PAGE BASE ====== */
    .stApp {
        background:
            radial-gradient(circle at 18% 8%, rgba(34, 211, 238, 0.18), transparent 28%),
            radial-gradient(circle at 85% 18%, rgba(99, 102, 241, 0.18), transparent 30%),
            radial-gradient(circle at 50% 95%, rgba(16, 185, 129, 0.12), transparent 34%),
            linear-gradient(135deg, #06111F 0%, #091827 48%, #0A1020 100%) !important;
        color: #EAF6FF !important;
    }

    .main .block-container {
        padding-top: 1.9rem;
        padding-bottom: 3.5rem;
        max-width: 1180px;
        background: transparent !important;
    }

    header[data-testid="stHeader"] {
        background: rgba(6, 17, 31, 0.86) !important;
        backdrop-filter: blur(14px);
        border-bottom: 1px solid rgba(125, 211, 252, 0.12);
        box-shadow: none !important;
    }

    div[data-testid="stDecoration"] {
        display: none !important;
    }

    /* ====== GLOBAL TEXT ====== */
    .main,
    .main p,
    .main li,
    .main span,
    .main label,
    .main div[data-testid="stMarkdownContainer"] {
        color: #DDEFFF !important;
        opacity: 1 !important;
    }

    .main h1,
    .main h2,
    .main h3,
    .main h4,
    .main h5,
    .main h6 {
        color: #F8FCFF !important;
    }

    .small-muted,
    .mini-desc,
    .section-desc,
    .metric-note,
    .main .stCaption,
    .main caption {
        color: #A9C2D8 !important;
    }

    /* ====== SIDEBAR ====== */
    section[data-testid="stSidebar"] {
        background:
            radial-gradient(circle at 25% 5%, rgba(34, 211, 238, 0.15), transparent 28%),
            linear-gradient(180deg, #071421 0%, #08111E 100%) !important;
        border-right: 1px solid rgba(125, 211, 252, 0.16) !important;
    }

    section[data-testid="stSidebar"] * {
        color: #DDEFFF !important;
        opacity: 1 !important;
    }

    section[data-testid="stSidebar"] h1,
    section[data-testid="stSidebar"] h2,
    section[data-testid="stSidebar"] h3,
    section[data-testid="stSidebar"] h4,
    section[data-testid="stSidebar"] strong {
        color: #FFFFFF !important;
    }

    section[data-testid="stSidebar"] p,
    section[data-testid="stSidebar"] li,
    section[data-testid="stSidebar"] .stCaption {
        color: #B7CDE3 !important;
    }

    section[data-testid="stSidebar"] hr {
        border-color: rgba(125, 211, 252, 0.16) !important;
    }

    section[data-testid="stSidebar"] div[data-testid="stAlert"],
    section[data-testid="stSidebar"] .stAlert {
        background: rgba(15, 35, 55, 0.92) !important;
        border: 1px solid rgba(34, 211, 238, 0.22) !important;
        border-radius: 16px !important;
    }

    /* ====== HERO ====== */
    .hero {
        padding: 2.15rem 2.25rem !important;
        border-radius: 30px !important;
        background:
            linear-gradient(135deg, rgba(8, 20, 38, 0.98) 0%, rgba(14, 52, 96, 0.95) 52%, rgba(6, 182, 212, 0.75) 100%) !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        box-shadow:
            0 24px 70px rgba(0, 0, 0, 0.34),
            inset 0 0 0 1px rgba(255,255,255,0.05) !important;
    }

    .hero,
    .hero *,
    .hero h1,
    .hero p {
        color: #FFFFFF !important;
    }

    .hero p {
        color: #D8F3FF !important;
    }

    .hero-badge {
        background: rgba(34, 211, 238, 0.13) !important;
        color: #BFF7FF !important;
        border: 1px solid rgba(103, 232, 249, 0.28) !important;
    }

    .chip {
        background: rgba(15, 23, 42, 0.38) !important;
        border: 1px solid rgba(125, 211, 252, 0.25) !important;
        color: #EFFFFF !important;
    }

    /* ====== CARDS ====== */
    .soft-card,
    .mini-card,
    div[data-testid="stMetric"],
    .metric-wrap {
        background: rgba(9, 25, 43, 0.86) !important;
        border: 1px solid rgba(125, 211, 252, 0.16) !important;
        border-radius: 22px !important;
        color: #EAF6FF !important;
        box-shadow:
            0 16px 40px rgba(0, 0, 0, 0.24),
            inset 0 1px 0 rgba(255,255,255,0.04) !important;
    }

    .mini-title,
    .metric-value,
    .metric-label {
        color: #F8FCFF !important;
    }

    .mini-desc,
    .metric-note {
        color: #B4CADF !important;
    }

    .mini-icon {
        background: rgba(34, 211, 238, 0.12) !important;
        color: #67E8F9 !important;
        border: 1px solid rgba(103, 232, 249, 0.20);
    }

    .section-kicker {
        color: #67E8F9 !important;
    }

    .section-title {
        color: #F8FCFF !important;
    }

    /* ====== NOTES ====== */
    .helper-note {
        background: rgba(8, 47, 73, 0.74) !important;
        border: 1px solid rgba(56, 189, 248, 0.28) !important;
        color: #DDF7FF !important;
    }

    .helper-note * {
        color: #DDF7FF !important;
    }

    .status-good {
        background: rgba(6, 78, 59, 0.60) !important;
        border: 1px solid rgba(52, 211, 153, 0.34) !important;
        color: #D1FAE5 !important;
    }

    .status-good * {
        color: #D1FAE5 !important;
    }

    .status-warn {
        background: rgba(113, 63, 18, 0.58) !important;
        border: 1px solid rgba(251, 191, 36, 0.32) !important;
        color: #FEF3C7 !important;
    }

    .status-warn * {
        color: #FEF3C7 !important;
    }

    .status-bad {
        background: rgba(127, 29, 29, 0.58) !important;
        border: 1px solid rgba(248, 113, 113, 0.32) !important;
        color: #FEE2E2 !important;
    }

    .status-bad * {
        color: #FEE2E2 !important;
    }

    .case-ok {
        background: rgba(124, 45, 18, 0.60) !important;
        border: 1px solid rgba(251, 146, 60, 0.32) !important;
        color: #FFEDD5 !important;
    }

    .case-ok * {
        color: #FFEDD5 !important;
    }

    .case-clear {
        background: rgba(15, 35, 55, 0.86) !important;
        border: 1px solid rgba(148, 163, 184, 0.20) !important;
        color: #E2E8F0 !important;
    }

    .case-clear * {
        color: #E2E8F0 !important;
    }

    /* ====== FORM CONTROLS ====== */
    div[data-testid="stRadio"] label,
    div[data-testid="stRadio"] label *,
    div[data-testid="stSelectbox"] label,
    div[data-testid="stSelectbox"] label *,
    div[data-testid="stTextArea"] label,
    div[data-testid="stTextArea"] label *,
    div[data-testid="stFileUploader"] label,
    div[data-testid="stFileUploader"] label * {
        color: #EAF6FF !important;
        font-weight: 800 !important;
        opacity: 1 !important;
    }

    div[data-baseweb="select"] > div {
        background: rgba(15, 23, 42, 0.92) !important;
        border: 1px solid rgba(125, 211, 252, 0.22) !important;
        border-radius: 14px !important;
        color: #EAF6FF !important;
    }

    div[data-baseweb="select"] * {
        color: #EAF6FF !important;
    }

    textarea {
        background: rgba(15, 23, 42, 0.92) !important;
        color: #EAF6FF !important;
        border: 1px solid rgba(125, 211, 252, 0.22) !important;
        border-radius: 14px !important;
    }

    textarea:focus {
        border-color: #67E8F9 !important;
        box-shadow: 0 0 0 1px rgba(103, 232, 249, 0.45) !important;
    }

    div[data-testid="stFileUploader"] section {
        background: rgba(15, 23, 42, 0.72) !important;
        border: 1px dashed rgba(125, 211, 252, 0.36) !important;
        border-radius: 18px !important;
    }

    div[data-testid="stFileUploader"] section * {
        color: #DDEFFF !important;
    }

    /* ====== BUTTONS ====== */
    .stButton > button {
        background: linear-gradient(135deg, #22D3EE 0%, #2DD4BF 100%) !important;
        color: #031520 !important;
        border: 0 !important;
        border-radius: 16px !important;
        min-height: 3rem !important;
        font-weight: 900 !important;
        box-shadow: 0 14px 30px rgba(34, 211, 238, 0.22) !important;
    }

    .stButton > button:hover {
        background: linear-gradient(135deg, #67E8F9 0%, #5EEAD4 100%) !important;
        color: #031520 !important;
        transform: translateY(-1px);
    }

    .stButton > button p,
    .stButton > button span,
    .stButton > button div {
        color: #031520 !important;
        font-weight: 900 !important;
    }

    .stDownloadButton > button {
        background: rgba(15, 23, 42, 0.82) !important;
        color: #EAF6FF !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        border-radius: 16px !important;
        font-weight: 900 !important;
    }

    .stDownloadButton > button * {
        color: #EAF6FF !important;
    }

    /* ====== TABS ====== */
    button[data-baseweb="tab"] {
        background: transparent !important;
    }

    button[data-baseweb="tab"] p,
    button[data-baseweb="tab"] * {
        color: #B7CDE3 !important;
        font-weight: 850 !important;
    }

    button[data-baseweb="tab"][aria-selected="true"] p,
    button[data-baseweb="tab"][aria-selected="true"] * {
        color: #67E8F9 !important;
    }

    /* ====== DATA TABLE ====== */
    div[data-testid="stDataFrame"] {
        background: rgba(9, 25, 43, 0.86) !important;
        border-radius: 18px !important;
        border: 1px solid rgba(125, 211, 252, 0.16) !important;
        overflow: hidden !important;
    }

    /* ====== SEQUENCE VIEWER ====== */
    .seq-box {
        background: rgba(2, 6, 23, 0.92) !important;
        color: #E5E7EB !important;
        border: 1px solid rgba(125, 211, 252, 0.18) !important;
    }

    .seq-box * {
        color: #E5E7EB !important;
    }

    .seq-label {
        color: #67E8F9 !important;
    }

    .mut-base {
        background: #FACC15 !important;
        color: #111827 !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
)




# =========================================================
# HARD OVERRIDE: FULL DARK FUTURISTIC THEME
# =========================================================
st.markdown(
    """
    <style>
    /* Kill every light default background in Streamlit main area */
    html, body, [data-testid="stAppViewContainer"], .stApp {
        background:
            radial-gradient(circle at 12% 8%, rgba(34, 211, 238, 0.20), transparent 24%),
            radial-gradient(circle at 85% 20%, rgba(99, 102, 241, 0.20), transparent 28%),
            radial-gradient(circle at 50% 100%, rgba(45, 212, 191, 0.12), transparent 34%),
            linear-gradient(135deg, #06111F 0%, #071827 48%, #050816 100%) !important;
        color: #EAF6FF !important;
    }

    [data-testid="stMain"],
    [data-testid="stMainBlockContainer"],
    [data-testid="block-container"],
    .main,
    .main > div,
    .main .block-container,
    section.main,
    section.main > div {
        background: transparent !important;
        color: #EAF6FF !important;
    }

    /* Give content a subtle dark glass panel instead of white area */
    .main .block-container {
        background: rgba(5, 12, 24, 0.42) !important;
        border-left: 1px solid rgba(125, 211, 252, 0.08) !important;
        border-right: 1px solid rgba(125, 211, 252, 0.08) !important;
        box-shadow: inset 0 0 80px rgba(34, 211, 238, 0.04) !important;
        padding-left: 2.2rem !important;
        padding-right: 2.2rem !important;
    }

    header[data-testid="stHeader"] {
        background: rgba(5, 12, 24, 0.92) !important;
        backdrop-filter: blur(14px) !important;
        border-bottom: 1px solid rgba(125, 211, 252, 0.16) !important;
    }

    div[data-testid="stToolbar"] {
        color: #EAF6FF !important;
    }

    /* Sidebar */
    section[data-testid="stSidebar"] {
        background:
            radial-gradient(circle at 20% 10%, rgba(34, 211, 238, 0.16), transparent 30%),
            linear-gradient(180deg, #071421 0%, #050B14 100%) !important;
        border-right: 1px solid rgba(125, 211, 252, 0.18) !important;
    }

    section[data-testid="stSidebar"] * {
        color: #EAF6FF !important;
        opacity: 1 !important;
    }

    /* Main text must be readable */
    .main *,
    [data-testid="stMain"] *,
    [data-testid="stMainBlockContainer"] * {
        color: #EAF6FF !important;
        opacity: 1 !important;
    }

    .small-muted,
    .mini-desc,
    .section-desc,
    .metric-note,
    .stCaption,
    [data-testid="stCaptionContainer"],
    [data-testid="stCaptionContainer"] * {
        color: #AFC7DC !important;
    }

    .section-kicker {
        color: #67E8F9 !important;
    }

    .section-title {
        color: #FFFFFF !important;
    }

    /* Hero */
    .hero {
        background:
            linear-gradient(135deg, rgba(8, 20, 38, 0.98) 0%, rgba(14, 52, 96, 0.96) 52%, rgba(6, 182, 212, 0.78) 100%) !important;
        border: 1px solid rgba(125, 211, 252, 0.30) !important;
        box-shadow:
            0 24px 70px rgba(0, 0, 0, 0.34),
            inset 0 0 0 1px rgba(255,255,255,0.05) !important;
    }

    .hero p {
        color: #D8F3FF !important;
    }

    .hero-badge {
        background: rgba(34, 211, 238, 0.13) !important;
        border: 1px solid rgba(103, 232, 249, 0.30) !important;
        color: #BFF7FF !important;
    }

    .chip {
        background: rgba(15, 23, 42, 0.42) !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        color: #EFFFFF !important;
    }

    /* Cards */
    .mini-card,
    .soft-card,
    div[data-testid="stMetric"] {
        background: rgba(9, 25, 43, 0.88) !important;
        border: 1px solid rgba(125, 211, 252, 0.18) !important;
        box-shadow:
            0 16px 40px rgba(0, 0, 0, 0.26),
            inset 0 1px 0 rgba(255,255,255,0.04) !important;
    }

    .mini-title,
    .metric-value,
    .metric-label {
        color: #FFFFFF !important;
    }

    .mini-desc,
    .metric-note {
        color: #B4CADF !important;
    }

    .mini-icon {
        background: rgba(34, 211, 238, 0.14) !important;
        color: #67E8F9 !important;
        border: 1px solid rgba(103, 232, 249, 0.24) !important;
    }

    /* Forms */
    div[data-testid="stRadio"] *,
    div[data-testid="stSelectbox"] *,
    div[data-testid="stTextArea"] *,
    div[data-testid="stFileUploader"] * {
        color: #EAF6FF !important;
    }

    div[data-baseweb="select"] > div {
        background: rgba(15, 23, 42, 0.96) !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        border-radius: 14px !important;
    }

    textarea {
        background: rgba(15, 23, 42, 0.96) !important;
        color: #EAF6FF !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        border-radius: 14px !important;
    }

    textarea:focus {
        border-color: #67E8F9 !important;
        box-shadow: 0 0 0 1px rgba(103, 232, 249, 0.45) !important;
    }

    /* Notes */
    .helper-note {
        background: rgba(8, 47, 73, 0.78) !important;
        border: 1px solid rgba(56, 189, 248, 0.32) !important;
        color: #DDF7FF !important;
    }

    .helper-note * {
        color: #DDF7FF !important;
    }

    .status-good {
        background: rgba(6, 78, 59, 0.65) !important;
        border: 1px solid rgba(52, 211, 153, 0.38) !important;
    }

    .status-good,
    .status-good * {
        color: #D1FAE5 !important;
    }

    .status-warn {
        background: rgba(113, 63, 18, 0.60) !important;
        border: 1px solid rgba(251, 191, 36, 0.35) !important;
    }

    .status-warn,
    .status-warn * {
        color: #FEF3C7 !important;
    }

    .status-bad {
        background: rgba(127, 29, 29, 0.60) !important;
        border: 1px solid rgba(248, 113, 113, 0.35) !important;
    }

    .status-bad,
    .status-bad * {
        color: #FEE2E2 !important;
    }

    /* Buttons */
    .stButton > button {
        background: linear-gradient(135deg, #22D3EE 0%, #2DD4BF 100%) !important;
        color: #031520 !important;
        border: 0 !important;
        border-radius: 16px !important;
        min-height: 3rem !important;
        font-weight: 900 !important;
        box-shadow: 0 14px 30px rgba(34, 211, 238, 0.22) !important;
    }

    .stButton > button *,
    .stButton > button p,
    .stButton > button span {
        color: #031520 !important;
        font-weight: 900 !important;
    }

    .stButton > button:hover {
        background: linear-gradient(135deg, #67E8F9 0%, #5EEAD4 100%) !important;
        color: #031520 !important;
        transform: translateY(-1px);
    }

    .stDownloadButton > button {
        background: rgba(15, 23, 42, 0.86) !important;
        color: #EAF6FF !important;
        border: 1px solid rgba(125, 211, 252, 0.28) !important;
        border-radius: 16px !important;
        font-weight: 900 !important;
    }

    .stDownloadButton > button * {
        color: #EAF6FF !important;
    }

    /* Tabs */
    button[data-baseweb="tab"] *,
    button[data-baseweb="tab"] p {
        color: #B7CDE3 !important;
        font-weight: 850 !important;
    }

    button[data-baseweb="tab"][aria-selected="true"] *,
    button[data-baseweb="tab"][aria-selected="true"] p {
        color: #67E8F9 !important;
    }

    /* Dataframe + sequence */
    div[data-testid="stDataFrame"] {
        background: rgba(9, 25, 43, 0.90) !important;
        border: 1px solid rgba(125, 211, 252, 0.18) !important;
        border-radius: 18px !important;
        overflow: hidden !important;
    }

    .seq-box {
        background: rgba(2, 6, 23, 0.94) !important;
        color: #E5E7EB !important;
        border: 1px solid rgba(125, 211, 252, 0.20) !important;
    }

    .seq-box * {
        color: #E5E7EB !important;
    }

    .seq-label {
        color: #67E8F9 !important;
    }

    .mut-base {
        background: #FACC15 !important;
        color: #111827 !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
)


# =========================================================
# SIDEBAR
# =========================================================
with st.sidebar:
    st.markdown("## 🧬 DNA Variant Tool")
    st.caption("Mini tool untuk analisis mutasi DNA berbasis pattern matching dan translasi kodon.")

    st.markdown("---")
    st.markdown("### Alur Analisis")
    st.markdown(
        """
        1. Input DNA referensi dan sampel  
        2. Validasi basa DNA  
        3. Deteksi perubahan sekuens  
        4. Translasi kodon  
        5. Klasifikasi dampak mutasi  
        6. Cek pola studi kasus  
        7. Export hasil
        """
    )

    st.markdown("---")
    st.markdown("### Catatan")
    st.info(
        "Sistem ini digunakan sebagai alat bantu pembelajaran bioinformatika. "
        "Hasil analisis bersifat indikatif dan bukan diagnosis medis."
    )


# =========================================================
# HERO
# =========================================================
st.markdown(
    """
    <div class="hero">
        <div class="hero-badge">BIOINFORMATICS MINI TOOL</div>
        <h1>Mini DNA Variant Annotation Tool 🧬</h1>
        <p>
            Bandingkan DNA referensi dan DNA sampel, temukan perubahan sekuens,
            lihat dampaknya terhadap kodon dan asam amino, lalu ekspor hasil analisis
            dalam format CSV atau PDF.
        </p>
        <div class="chip-row">
            <div class="chip">Pattern Matching</div>
            <div class="chip">Hamming Distance</div>
            <div class="chip">Codon Translation</div>
            <div class="chip">FASTA / FNA Upload</div>
            <div class="chip">CSV & PDF Export</div>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)

col_intro1, col_intro2, col_intro3, col_intro4 = st.columns(4)
with col_intro1:
    st.markdown(
        """
        <div class="mini-card">
            <div class="mini-icon">1</div>
            <div class="mini-title">Input Fleksibel</div>
            <div class="mini-desc">Gunakan contoh bawaan, input manual, atau upload file FASTA/FNA.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )
with col_intro2:
    st.markdown(
        """
        <div class="mini-card">
            <div class="mini-icon">2</div>
            <div class="mini-title">Validasi DNA</div>
            <div class="mini-desc">Sistem mengecek karakter sekuens agar hanya berisi A, T, C, dan G.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )
with col_intro3:
    st.markdown(
        """
        <div class="mini-card">
            <div class="mini-icon">3</div>
            <div class="mini-title">Analisis Mutasi</div>
            <div class="mini-desc">Deteksi substitution, insertion, deletion, frameshift, dan repeat expansion.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )
with col_intro4:
    st.markdown(
        """
        <div class="mini-card">
            <div class="mini-icon">4</div>
            <div class="mini-title">Output Siap Demo</div>
            <div class="mini-desc">Hasil tampil sebagai tabel, highlight, studi kasus, CSV, dan PDF.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )

st.markdown("")



# =========================================================
# INPUT SECTION
# =========================================================
st.markdown('<div class="section-kicker">Step 1</div><div class="section-title">Input Data DNA</div>', unsafe_allow_html=True)
st.markdown(
    '<p class="small-muted">Pilih sumber input yang paling sesuai. Untuk demo cepat, gunakan contoh bawaan. Untuk data asli, gunakan FASTA/FNA dari NCBI atau sumber biologis lain.</p>',
    unsafe_allow_html=True,
)

input_mode = st.radio(
    "Pilih metode input",
    ["Built-in sample case", "Input manual", "Upload FASTA / FNA"],
    horizontal=True,
)

ref_raw = ""
sample_raw = ""
selected_sample = None

if input_mode == "Built-in sample case":
    selected_sample = st.selectbox(
        "Pilih contoh kasus",
        list(SAMPLE_CASES.keys()),
        index=1,
    )

    case = SAMPLE_CASES[selected_sample]
    st.caption(case["description"])

    col_ref, col_sample = st.columns(2)
    with col_ref:
        ref_raw = st.text_area(
            "DNA Referensi",
            value=case["ref"],
            height=140,
            help="Sekuens pembanding yang dianggap sebagai kondisi referensi.",
        )
    with col_sample:
        sample_raw = st.text_area(
            "DNA Sampel",
            value=case["sample"],
            height=140,
            help="Sekuens yang akan dibandingkan dengan DNA referensi.",
        )

elif input_mode == "Input manual":
    col_ref, col_sample = st.columns(2)
    with col_ref:
        ref_raw = st.text_area(
            "DNA Referensi",
            placeholder="Contoh: ATGGAGTTT",
            height=160,
            help="Masukkan DNA referensi. Spasi dan baris kosong akan dihapus otomatis.",
        )
    with col_sample:
        sample_raw = st.text_area(
            "DNA Sampel",
            placeholder="Contoh: ATGGTGTTT",
            height=160,
            help="Masukkan DNA sampel yang ingin dianalisis.",
        )

else:
    st.markdown(
        """
        <div class="soft-card">
            <b>Format FASTA/FNA yang didukung:</b><br>
            - Satu file berisi dua sequence FASTA/FNA, atau<br>
            - Dua file terpisah untuk DNA referensi dan DNA sampel.<br><br>
            Contoh format:
            <pre>&gt;reference
ATGGAGTTT
&gt;sample
ATGGTGTTT</pre>
        </div>
        """,
        unsafe_allow_html=True,
    )

    upload_tab1, upload_tab2 = st.tabs(["Satu file FASTA/FNA berisi dua sequence", "Dua file FASTA/FNA terpisah"])

    with upload_tab1:
        one_file = st.file_uploader(
            "Upload satu file FASTA/FNA",
            type=["fasta", "fa", "fna", "txt"],
            key="one_fasta",
        )
        if one_file is not None:
            content = one_file.read().decode("utf-8", errors="ignore")
            records = parse_fasta(content)
            if len(records) >= 2:
                ref_raw = records[0]["sequence"]
                sample_raw = records[1]["sequence"]
                st.success(f"Berhasil membaca: {records[0]['header']} dan {records[1]['header']}")
            elif len(records) == 1:
                st.warning("File hanya berisi satu sequence. Aplikasi membutuhkan DNA referensi dan DNA sampel, jadi upload dua sequence atau gunakan dua file terpisah.")

    with upload_tab2:
        col_u1, col_u2 = st.columns(2)
        with col_u1:
            ref_file = st.file_uploader(
                "Upload DNA Referensi",
                type=["fasta", "fa", "fna", "txt"],
                key="ref_fasta",
            )
        with col_u2:
            sample_file = st.file_uploader(
                "Upload DNA Sampel",
                type=["fasta", "fa", "fna", "txt"],
                key="sample_fasta",
            )

        if ref_file is not None:
            ref_content = ref_file.read().decode("utf-8", errors="ignore")
            ref_records = parse_fasta(ref_content)
            if ref_records:
                ref_raw = ref_records[0]["sequence"]
            else:
                st.error("File DNA referensi tidak berisi sekuens yang dapat dibaca.")

        if sample_file is not None:
            sample_content = sample_file.read().decode("utf-8", errors="ignore")
            sample_records = parse_fasta(sample_content)
            if sample_records:
                sample_raw = sample_records[0]["sequence"]
            else:
                st.error("File DNA sampel tidak berisi sekuens yang dapat dibaca.")

    if ref_raw or sample_raw:
        col_ref, col_sample = st.columns(2)
        with col_ref:
            ref_raw = st.text_area("DNA Referensi dari file", value=ref_raw, height=140)
        with col_sample:
            sample_raw = st.text_area("DNA Sampel dari file", value=sample_raw, height=140)


ref_seq = normalize_sequence(ref_raw)
sample_seq = normalize_sequence(sample_raw)

st.markdown(
    """
    <div class="helper-note">
        Setelah data siap, klik <b>Jalankan Analisis</b>. Hasil akan muncul sebagai ringkasan, tabel mutasi, translasi kodon, highlight posisi mutasi, studi kasus, serta tombol export.
    </div>
    """,
    unsafe_allow_html=True,
)

col_btn1, col_btn2 = st.columns([2, 1])
with col_btn1:
    run_analysis = st.button("🔍 Jalankan Analisis", type="primary", use_container_width=True)
with col_btn2:
    reset_analysis = st.button("Reset Tampilan", use_container_width=True)

if "analysis_ready" not in st.session_state:
    st.session_state.analysis_ready = False

if run_analysis:
    st.session_state.analysis_ready = True

if reset_analysis:
    st.session_state.analysis_ready = False


# =========================================================
# ANALYSIS SECTION
# =========================================================
if st.session_state.analysis_ready:
    st.markdown("---")
    st.markdown('<div class="section-kicker">Step 2</div><div class="section-title">Validasi dan Hasil Analisis</div>', unsafe_allow_html=True)

    if not ref_seq or not sample_seq:
        st.error("DNA referensi dan DNA sampel harus diisi terlebih dahulu.")
        st.stop()

    valid_ref, invalid_ref = validate_dna(ref_seq)
    valid_sample, invalid_sample = validate_dna(sample_seq)

    col_val1, col_val2 = st.columns(2)
    with col_val1:
        if valid_ref:
            st.markdown('<div class="status-good">✅ DNA referensi valid.</div>', unsafe_allow_html=True)
        else:
            st.markdown(
                f'<div class="status-bad">❌ DNA referensi tidak valid: {build_validation_message("DNA referensi", ref_seq, invalid_ref)}</div>',
                unsafe_allow_html=True,
            )

    with col_val2:
        if valid_sample:
            st.markdown('<div class="status-good">✅ DNA sampel valid.</div>', unsafe_allow_html=True)
        else:
            st.markdown(
                f'<div class="status-bad">❌ DNA sampel tidak valid: {build_validation_message("DNA sampel", sample_seq, invalid_sample)}</div>',
                unsafe_allow_html=True,
            )

    if not (valid_ref and valid_sample):
        st.stop()

    st.markdown("")
    st.caption(
        "Asumsi sistem: input DNA diperlakukan sebagai coding strand. "
        "Transkripsi sederhana dilakukan dengan mengganti basa T menjadi U."
    )

    sequence_warnings = get_sequence_warnings(ref_seq, "DNA referensi") + get_sequence_warnings(sample_seq, "DNA sampel")
    if sequence_warnings:
        with st.expander("Catatan validasi lanjutan", expanded=True):
            for warning in sequence_warnings:
                if "tidak habis dibagi 3" in warning or "ATG tidak ditemukan" in warning:
                    st.warning(warning)
                else:
                    st.info(warning)

    mutation_df = detect_mutations(ref_seq, sample_seq)
    case_results = analyze_case_patterns(ref_seq, sample_seq)
    summary = make_summary(ref_seq, sample_seq, mutation_df, case_results)

    st.markdown('<div class="section-title">Ringkasan Analisis</div>', unsafe_allow_html=True)
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Panjang Referensi", f"{len(ref_seq)} bp")
    m2.metric("Panjang Sampel", f"{len(sample_seq)} bp")
    m3.metric("Jumlah Mutasi", "0" if mutation_df.empty else str(len(mutation_df)))
    m4.metric("CAG Repeat Sampel", str(max_consecutive_repeat(sample_seq, "CAG")))

    if len(ref_seq) == len(sample_seq):
        hd_total = hamming_distance(ref_seq, sample_seq)
        st.info(f"Hamming Distance total: {hd_total} perbedaan dari {len(ref_seq)} basa.")
    else:
        st.warning(
            "Hamming Distance total tidak dihitung karena panjang DNA referensi dan DNA sampel berbeda. "
            "Sistem tetap menganalisis kemungkinan insertion, deletion, frameshift, atau repeat expansion."
        )

    interpretation = build_interpretation(summary, mutation_df, case_results)
    st.markdown('<div class="section-title">Interpretasi Otomatis</div>', unsafe_allow_html=True)
    st.markdown(
        f"""
        <div class="helper-note">
            {interpretation}
        </div>
        """,
        unsafe_allow_html=True,
    )

    result_tab1, result_tab2, result_tab3, result_tab4, result_tab5 = st.tabs(
        ["Tabel Mutasi", "Translasi Kodon", "Highlight Mutasi", "Studi Kasus", "Export"]
    )

    with result_tab1:
        st.markdown('<div class="section-title">Tabel Hasil Mutasi</div>', unsafe_allow_html=True)
        if mutation_df.empty:
            st.success("Tidak ditemukan perubahan pada DNA referensi dan DNA sampel.")
        else:
            st.dataframe(mutation_df, use_container_width=True, hide_index=True)

            impact_counts = Counter(mutation_df["Dampak"].tolist())
            impact_df = pd.DataFrame({
                "Dampak Mutasi": list(impact_counts.keys()),
                "Jumlah": list(impact_counts.values()),
            })
            st.markdown("#### Ringkasan Dampak Mutasi")
            st.dataframe(impact_df, use_container_width=True, hide_index=True)

    with result_tab2:
        st.markdown('<div class="section-title">Translasi Kodon</div>', unsafe_allow_html=True)
        col_tr1, col_tr2 = st.columns(2)
        with col_tr1:
            st.markdown("#### DNA Referensi")
            st.dataframe(translate_sequence(ref_seq), use_container_width=True, hide_index=True)
        with col_tr2:
            st.markdown("#### DNA Sampel")
            st.dataframe(translate_sequence(sample_seq), use_container_width=True, hide_index=True)

    with result_tab3:
        st.markdown('<div class="section-title">Highlight Posisi Mutasi</div>', unsafe_allow_html=True)
        ref_html, sample_html, trimmed = highlight_pair(ref_seq, sample_seq)
        if trimmed:
            st.warning("Sekuens terlalu panjang, sehingga highlight hanya menampilkan 900 basa pertama.")

        st.markdown(
            f"""
            <div class="seq-box">
                <span class="seq-label">Reference:</span>{ref_html}<br>
                <span class="seq-label">Sample&nbsp;&nbsp;&nbsp;:</span>{sample_html}
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.caption("Bagian berwarna kuning menunjukkan posisi atau segmen yang berbeda.")

    with result_tab4:
        st.markdown('<div class="section-title">Pencocokan Studi Kasus</div>', unsafe_allow_html=True)
        col_case1, col_case2 = st.columns(2)
        with col_case1:
            render_case_card(case_results[0])
        with col_case2:
            render_case_card(case_results[1])

        st.markdown("")
        st.info(
            "Keterangan: output studi kasus hanya menunjukkan adanya pola yang sesuai dengan aturan sistem. "
            "Hasil ini tidak dapat digunakan sebagai kesimpulan medis."
        )

    with result_tab5:
        st.markdown('<div class="section-title">Export Hasil Analisis</div>', unsafe_allow_html=True)

        export_df = mutation_df.copy()
        if export_df.empty:
            export_df = pd.DataFrame([{
                "Keterangan": "Tidak ditemukan perubahan pada sekuens yang dianalisis."
            }])

        col_exp1, col_exp2 = st.columns(2)
        with col_exp1:
            st.download_button(
                label="⬇️ Download CSV",
                data=df_to_csv_bytes(export_df),
                file_name="hasil_analisis_mutasi_dna.csv",
                mime="text/csv",
                use_container_width=True,
            )

        with col_exp2:
            pdf_bytes = build_pdf_report(summary, mutation_df, case_results, interpretation)
            st.download_button(
                label="⬇️ Download PDF",
                data=pdf_bytes,
                file_name="laporan_analisis_mutasi_dna.pdf",
                mime="application/pdf",
                use_container_width=True,
            )

        st.markdown("#### Ringkasan yang Masuk ke Laporan")
        summary_df = pd.DataFrame([summary])
        st.dataframe(summary_df, use_container_width=True, hide_index=True)

else:
    st.markdown("")
    st.info("Isi DNA referensi dan DNA sampel, lalu klik **Jalankan Analisis** untuk melihat hasil.")
