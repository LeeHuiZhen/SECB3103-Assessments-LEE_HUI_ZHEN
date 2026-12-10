from __future__ import annotations

import html
from dataclasses import dataclass, field
import altair as alt
import pandas as pd
import streamlit as st
from ui_theme import PALETTE, STRETCH, footer, hero, inject_css, section

st.set_page_config(
    page_title="Lab 2 - Pairwise Alignment",
    page_icon="🔬",
    layout="wide",
)
inject_css()
hero("Lab 2 · Pairwise Sequence Alignment")

MOVE_DIAGONAL = "diagonal"
MOVE_UP = "up"
MOVE_LEFT = "left"
MOVE_STOP = "stop"

MOVE_GLYPH = {
    MOVE_DIAGONAL: "\u2196",
    MOVE_UP: "\u2191",
    MOVE_LEFT: "\u2190",
    MOVE_STOP: "\u00b7",
}

MODES = {
    "global": "Needleman-Wunsch (Global)",
    "local": "Smith-Waterman (Local)",
}

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AA = set("BZXOUJ")
ALLOWED_AA = STANDARD_AA | AMBIGUOUS_AA

MAX_LENGTH = 500
MATCH_COLOUR = PALETTE["MATCH"]
MISMATCH_COLOUR = PALETTE["MISMATCH"]
GAP_COLOUR = PALETTE["GAP"]
PATH_LINE_COLOUR = PALETTE["PATH_LINE"]

STYLE_LIMIT = 20_000
CHART_LIMIT = 2_500
CUSTOM_OPTION = "Type my own sequences"

EXAMPLES: dict[str, tuple[str, str, str, str]] = {
    "WHAT / WHEAT - Global alignment (score 6)": (
        "WHAT",
        "WHEAT",
        "global",
        "Global alignment example: one gap, four matches.",
    ),
    "HEAGW / HGAW - Global alignment (score 3)": (
        "HEAGW",
        "HGAW",
        "global",
        "Global alignment example with one gap.",
    ),
    "KWHATS / PWHEAT - Local alignment (score 6)": (
        "KWHATS",
        "PWHEAT",
        "local",
        "Local alignment example: unaligned ends are omitted.",
    ),
    "MWHEATR / DHEATM - Local alignment (score 8)": (
        "MWHEATR",
        "DHEATM",
        "local",
        "Local alignment example: four consecutive matches (HEAT).",
    ),
    "Identical sequences - MKTAYIAKQR": (
        "MKTAYIAKQR",
        "MKTAYIAKQR",
        "global",
        "Identical sequence check (100% identity).",
    ),
}


class AlignmentError(ValueError):
    pass


@dataclass
class Alignment:
    mode: str
    seq_a: str
    seq_b: str
    match_score: float
    mismatch_score: float
    gap_score: float
    values: list[list[float]] = field(repr=False)
    moves: list[list[str]] = field(repr=False)
    candidates: list[list[tuple[float, float, float]]] = field(repr=False)
    path: list[tuple[int, int]] = field(default_factory=list, repr=False)
    aligned_a: str = ""
    aligned_b: str = ""
    score: float = 0.0
    matches: int = 0
    mismatches: int = 0
    gaps: int = 0
    start_a: int = 0
    start_b: int = 0
    end_a: int = 0
    end_b: int = 0

    @property
    def columns(self) -> int:
        return len(self.aligned_a)

    @property
    def identity_pct(self) -> float:
        return 100.0 * self.matches / self.columns if self.columns else 0.0

    @property
    def identity_pct_of_shorter(self) -> float:
        shorter = min(len(self.seq_a), len(self.seq_b))
        return 100.0 * self.matches / shorter if shorter else 0.0

    @property
    def gap_pct(self) -> float:
        return 100.0 * self.gaps / self.columns if self.columns else 0.0

    @property
    def score_is_from_backtrace(self) -> bool:
        return abs(self.score - sum(self._column_scores())) < 1e-9

    def _column_scores(self) -> list[float]:
        out: list[float] = []
        for ca, cb in zip(self.aligned_a, self.aligned_b):
            if ca == "-" or cb == "-":
                out.append(self.gap_score)
            elif ca == cb:
                out.append(self.match_score)
            else:
                out.append(self.mismatch_score)
        return out

    def column_scores(self) -> list[float]:
        return self._column_scores()

    def comparison_line(self) -> str:
        return "".join(
            "|" if ca == cb and ca != "-" else (" " if ca == "-" or cb == "-" else ".")
            for ca, cb in zip(self.aligned_a, self.aligned_b)
        )


def clean_sequence(text: str) -> str:
    if text is None:
        return ""
    kept = []
    for line in str(text).splitlines():
        line = line.strip()
        if not line or line.startswith(">"):
            continue
        for ch in line:
            if ch.isalpha():
                kept.append(ch.upper())
            elif ch.isspace() or ch.isdigit():
                continue
            else:
                raise AlignmentError(
                    f"Unexpected character {ch!r}. Please enter sequence letters only."
                )
    return "".join(kept)


def validate_sequence(text: str, label: str = "Sequence") -> str:
    sequence = clean_sequence(text)
    if not sequence:
        raise AlignmentError(f"{label} is empty. Enter at least one residue.")
    bad = sorted(set(sequence) - ALLOWED_AA)
    if bad:
        raise AlignmentError(f"{label} contains invalid character(s): {', '.join(bad)}.")
    if len(sequence) > MAX_LENGTH:
        raise AlignmentError(
            f"{label} has {len(sequence)} residues; maximum supported length is {MAX_LENGTH}."
        )
    return sequence


def validate_scores(match: float, mismatch: float, gap: float) -> None:
    if gap > 0:
        raise AlignmentError("Gap penalty cannot be positive.")
    if mismatch > match:
        raise AlignmentError("Mismatch score cannot exceed match score.")


def _fill(a: str, b: str, match: float, mismatch: float, gap: float, local: bool):
    n, m = len(a), len(b)
    values = [[0.0] * (m + 1) for _ in range(n + 1)]
    moves = [[MOVE_STOP] * (m + 1) for _ in range(n + 1)]
    candidates = [[(0.0, 0.0, 0.0)] * (m + 1) for _ in range(n + 1)]

    if not local:
        for i in range(1, n + 1):
            values[i][0] = i * gap
            moves[i][0] = MOVE_UP
        for j in range(1, m + 1):
            values[0][j] = j * gap
            moves[0][j] = MOVE_LEFT

    for i in range(1, n + 1):
        ai = a[i - 1]
        for j in range(1, m + 1):
            diag = values[i - 1][j - 1] + (match if ai == b[j - 1] else mismatch)
            up = values[i - 1][j] + gap
            left = values[i][j - 1] + gap
            best = diag
            move = MOVE_DIAGONAL
            if up > best:
                best, move = up, MOVE_UP
            if left > best:
                best, move = left, MOVE_LEFT
            if local and best < 0:
                best, move = 0.0, MOVE_STOP
            values[i][j] = best
            moves[i][j] = move
            candidates[i][j] = (diag, up, left)
    return values, moves, candidates


def _best_cell(values: list[list[float]]) -> tuple[int, int]:
    best_i = best_j = 0
    best = float("-inf")
    for i, row in enumerate(values):
        for j, value in enumerate(row):
            if value > best:
                best, best_i, best_j = value, i, j
    return best_i, best_j


def _traceback(values, moves, local: bool) -> list[tuple[int, int]]:
    if local:
        i, j = _best_cell(values)
        if values[i][j] <= 0:
            return []
    else:
        i, j = len(values) - 1, len(values[0]) - 1

    cells: list[tuple[int, int]] = []
    while True:
        if local and values[i][j] == 0:
            cells.append((i, j))
            break
        cells.append((i, j))
        if i == 0 and j == 0:
            break
        move = moves[i][j]
        if move == MOVE_DIAGONAL:
            i, j = i - 1, j - 1
        elif move == MOVE_UP:
            i -= 1
        elif move == MOVE_LEFT:
            j -= 1
        else:
            break
    cells.reverse()
    return cells


def align(
    a: str,
    b: str,
    mode: str = "global",
    match: float = 2.0,
    mismatch: float = -1.0,
    gap: float = -2.0,
) -> Alignment:
    if mode not in MODES:
        raise AlignmentError(f"Unknown mode {mode!r}; use 'global' or 'local'.")
    a = validate_sequence(a, "Sequence A")
    b = validate_sequence(b, "Sequence B")
    validate_scores(match, mismatch, gap)

    local = mode == "local"
    values, moves, candidates = _fill(a, b, match, mismatch, gap, local)
    path = _traceback(values, moves, local)

    aligned_a: list[str] = []
    aligned_b: list[str] = []
    for (pi, pj), (i, j) in zip(path, path[1:]):
        if i > pi and j > pj:
            aligned_a.append(a[i - 1])
            aligned_b.append(b[j - 1])
        elif i > pi:
            aligned_a.append(a[i - 1])
            aligned_b.append("-")
        else:
            aligned_a.append("-")
            aligned_b.append(b[j - 1])

    if path:
        start_i, start_j = path[0]
        end_i, end_j = path[-1]
    else:
        start_i = start_j = end_i = end_j = 0

    result = Alignment(
        mode=mode,
        seq_a=a,
        seq_b=b,
        match_score=float(match),
        mismatch_score=float(mismatch),
        gap_score=float(gap),
        values=values,
        moves=moves,
        candidates=candidates,
        path=path,
        aligned_a="".join(aligned_a),
        aligned_b="".join(aligned_b),
        start_a=start_i,
        start_b=start_j,
        end_a=end_i,
        end_b=end_j,
    )

    result.matches = sum(
        1 for ca, cb in zip(result.aligned_a, result.aligned_b) if ca == cb and ca != "-"
    )
    result.gaps = sum(
        1 for ca, cb in zip(result.aligned_a, result.aligned_b) if ca == "-" or cb == "-"
    )
    result.mismatches = result.columns - result.matches - result.gaps
    result.score = values[end_i][end_j]
    if not result.score_is_from_backtrace:
        raise AlignmentError(
            f"Traceback and score disagree: columns do not sum to {result.score}."
        )
    return result


def wrap(text: str, width: int = 60) -> list[str]:
    return [text[i : i + width] for i in range(0, len(text), width)] or [""]


def alignment_blocks(
    alignment: Alignment, width: int = 60, label_a: str = "A", label_b: str = "B"
) -> str:
    comparison = alignment.comparison_line()
    if not alignment.columns:
        return "(no alignment)"
    pad = max(len(label_a), len(label_b), 1)
    lines: list[str] = []
    for start in range(0, alignment.columns, width):
        a_chunk = alignment.aligned_a[start : start + width]
        b_chunk = alignment.aligned_b[start : start + width]
        m_chunk = comparison[start : start + width]
        lines.append(f"{label_a:>{pad}} {a_chunk}")
        lines.append(f"{'':>{pad}} {m_chunk}")
        lines.append(f"{label_b:>{pad}} {b_chunk}")
        lines.append("")
    return "\n".join(lines).rstrip()


def report(alignment: Alignment, label_a: str = "A", label_b: str = "B") -> str:
    lines = [
        f"Mode:      {MODES[alignment.mode]}",
        f"Scoring:   match {alignment.match_score:+g}  mismatch {alignment.mismatch_score:+g}  "
        f"gap {alignment.gap_score:+g} per position",
        f"Lengths:   {label_a} {len(alignment.seq_a)} aa, {label_b} {len(alignment.seq_b)} aa",
        "",
        f"Score:     {alignment.score:g}",
        f"Columns:   {alignment.columns}  matches {alignment.matches}  "
        f"mismatches {alignment.mismatches}  gaps {alignment.gaps}",
        f"Identity:  {alignment.identity_pct:.1f}% of aligned columns "
        f"({alignment.identity_pct_of_shorter:.1f}% of shorter sequence)",
    ]
    if alignment.mode == "local":
        lines.append(
            f"Region:    {label_a} {alignment.start_a + 1}-{alignment.end_a}, "
            f"{label_b} {alignment.start_b + 1}-{alignment.end_b}"
        )
    lines += [
        "",
        "Alignment",
        "---------",
        alignment_blocks(alignment, label_a=label_a, label_b=label_b),
    ]
    lines += ["", "Backtrace path", "--------------"]
    lines.append(" ".join(f"({i},{j})" for i, j in alignment.path))
    lines += ["", "Matrix", "------"]
    header = ["-"] + list(alignment.seq_b)
    lines.append("      " + " ".join(f"{token:>5}" for token in header))
    for i, row in enumerate(alignment.values):
        label = "-" if i == 0 else alignment.seq_a[i - 1]
        lines.append(f"{label:>5} " + " ".join(f"{value:>5g}" for value in row))
    return "\n".join(lines) + "\n"


def to_fasta(
    alignment: Alignment, label_a: str = "sequence_a", label_b: str = "sequence_b"
) -> str:
    out = []
    for label, seq in ((label_a, alignment.aligned_a), (label_b, alignment.aligned_b)):
        out.append(f">{label} aligned")
        out.extend(wrap(seq, 60))
    return "\n".join(out) + "\n"


def fmt(value: float) -> str:
    return f"{value:g}"


def load_example() -> None:
    name = st.session_state["example_choice"]
    if name not in EXAMPLES:
        return
    seq_a, seq_b, mode, _ = EXAMPLES[name]
    st.session_state["seq_a_text"] = seq_a
    st.session_state["seq_b_text"] = seq_b
    st.session_state["mode"] = mode


def alignment_html(alignment: Alignment, width: int = 60) -> str:
    if not alignment.columns:
        return "<em>No aligned columns — local alignment found no positive-scoring region.</em>"
    blocks: list[str] = []
    for start in range(0, alignment.columns, width):
        stop = start + width
        a_chunk = alignment.aligned_a[start:stop]
        b_chunk = alignment.aligned_b[start:stop]
        spans_a, spans_b, spans_m = [], [], []
        for ca, cb in zip(a_chunk, b_chunk):
            if ca == "-" or cb == "-":
                colour, mark = GAP_COLOUR, " "
            elif ca == cb:
                colour, mark = MATCH_COLOUR, "|"
            else:
                colour, mark = MISMATCH_COLOUR, "."
            spans_a.append(f'<span style="color:{colour}">{html.escape(ca)}</span>')
            spans_b.append(f'<span style="color:{colour}">{html.escape(cb)}</span>')
            spans_m.append(f'<span style="color:{colour}">{mark}</span>')
        blocks.append(
            '<div style="margin-bottom:0.75rem">'
            f'<div><span class="lbl">A</span> {"".join(spans_a)}</div>'
            f'<div><span class="lbl">&nbsp;</span> {"".join(spans_m)}</div>'
            f'<div><span class="lbl">B</span> {"".join(spans_b)}</div>'
            "</div>"
        )
    return '<div class="aln-block" style="white-space:pre">' + "".join(blocks) + "</div>"


def column_frame(alignment: Alignment) -> pd.DataFrame:
    rows = []
    running = 0.0
    for index, (ca, cb, score) in enumerate(
        zip(alignment.aligned_a, alignment.aligned_b, alignment.column_scores()), start=1
    ):
        running += score
        if ca == "-" or cb == "-":
            kind = "gap"
        elif ca == cb:
            kind = "match"
        else:
            kind = "mismatch"
        rows.append(
            {
                "Column": index,
                "A": ca,
                "B": cb,
                "Type": kind,
                "Score": score,
                "Running Total": running,
            }
        )
    return pd.DataFrame(rows)


def matrix_frame(alignment: Alignment) -> pd.DataFrame:
    return pd.DataFrame(
        [[float(v) for v in row] for row in alignment.values],
        index=["-"] + list(alignment.seq_a),
        columns=["-"] + list(alignment.seq_b),
    )


def matrix_html(alignment: Alignment, kind: str = "values") -> str:
    row_labels = ["-"] + list(alignment.seq_a)
    col_labels = ["-"] + list(alignment.seq_b)
    path = set(alignment.path)
    scoring = alignment.path[-1] if alignment.path else None

    head = "".join(f"<th>{html.escape(label)}</th>" for label in col_labels)
    body: list[str] = []
    for i, row_label in enumerate(row_labels):
        cells: list[str] = []
        for j, col_label in enumerate(col_labels):
            value = alignment.values[i][j]
            text = fmt(value) if kind == "values" else MOVE_GLYPH[alignment.moves[i][j]]
            classes = []
            if (i, j) in path:
                classes.append("matrix-cell-path")
            if scoring == (i, j):
                classes.append("matrix-cell-score")
            diag, up, left = alignment.candidates[i][j]
            tip = (
                f"A {row_label} vs B {col_label}: cell {fmt(value)}; "
                f"diagonal {fmt(diag)}, up {fmt(up)}, left {fmt(left)}"
            )
            cells.append(
                f'<td class="{" ".join(classes)}" title="{html.escape(tip)}">'
                f"{html.escape(text)}</td>"
            )
        body.append(f'<tr><th class="rowlabel">{html.escape(row_label)}</th>{"".join(cells)}</tr>')

    return (
        f'<div class="matrix-wrap"><table class="matrix"><thead><tr>'
        f'<th></th>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'
    )


def matrix_chart(alignment: Alignment) -> alt.Chart | None:
    row_order = ["-"] + list(alignment.seq_a)
    col_order = ["-"] + list(alignment.seq_b)
    row_keys = [f"{i}:{lbl}" for i, lbl in enumerate(row_order)]
    col_keys = [f"{j}:{lbl}" for j, lbl in enumerate(col_order)]
    path_step = {cell: step for step, cell in enumerate(alignment.path)}

    records = []
    for i, row in enumerate(alignment.values):
        for j, value in enumerate(row):
            diag, up, left = alignment.candidates[i][j]
            records.append(
                {
                    "row key": row_keys[i],
                    "col key": col_keys[j],
                    "value": float(value),
                    "residue A": "-" if i == 0 else f"{alignment.seq_a[i - 1]}{i}",
                    "residue B": "-" if j == 0 else f"{alignment.seq_b[j - 1]}{j}",
                    "step": path_step.get((i, j)),
                    "diagonal": diag,
                    "up": up,
                    "left": left,
                }
            )
    frame = pd.DataFrame(records)
    on_path = frame.dropna(subset=["step"]).sort_values("step")
    low, high = float(frame["value"].min()), float(frame["value"].max())

    base = (
        alt.Chart(frame)
        .mark_rect(stroke="#ffffff", strokeWidth=0.6)
        .encode(
            x=alt.X(
                "col key:O",
                sort=col_keys,
                title="Sequence B",
                axis=alt.Axis(labelAngle=0, labelExpr="split(datum.value, ':')[1]"),
            ),
            y=alt.Y(
                "row key:O",
                sort=row_keys,
                title="Sequence A",
                axis=alt.Axis(labelExpr="split(datum.value, ':')[1]"),
            ),
            color=alt.Color(
                "value:Q",
                title="Cell Score",
                scale=alt.Scale(
                    scheme="blues",
                    domain=[
                        low if low < high else low - 1,
                        high if low < high else high + 1,
                    ],
                ),
            ),
            tooltip=[
                alt.Tooltip("residue A", title="A"),
                alt.Tooltip("residue B", title="B"),
                alt.Tooltip("value:Q", title="Cell Value", format=".0f"),
                alt.Tooltip("diagonal:Q", title="From Diagonal", format=".0f"),
                alt.Tooltip("up:Q", title="From Up", format=".0f"),
                alt.Tooltip("left:Q", title="From Left", format=".0f"),
            ],
        )
    )
    if on_path.empty:
        return base.properties(height=320).configure_view(stroke=None)

    line = (
        alt.Chart(on_path)
        .mark_line(
            color=PATH_LINE_COLOUR,
            strokeWidth=2.4,
            point=alt.OverlayMarkDef(color=PATH_LINE_COLOUR, size=34, filled=True),
        )
        .encode(x=alt.X("col key:O", sort=col_keys), y=alt.Y("row key:O", sort=row_keys))
    )
    return (base + line).properties(height=320).configure_view(stroke=None)


def settings_card() -> tuple[str, float, float, float]:
    def saved(key: str, default):
        return st.session_state.get(f"saved_{key}", default)

    names = [CUSTOM_OPTION] + list(EXAMPLES)
    chosen = saved("example", CUSTOM_OPTION)

    with st.container(border=True):
        st.subheader("Alignment Settings")
        row_one = st.columns([1, 1.25], gap="large")
        with row_one[0]:
            modes = ("global", "local")
            mode = st.radio(
                "Alignment Mode",
                modes,
                key="mode",
                horizontal=True,
                index=modes.index(saved("mode", "global")),
                format_func=lambda m: MODES[m],
            )
        with row_one[1]:
            st.selectbox(
                "Preset Examples",
                names,
                key="example_choice",
                index=names.index(chosen) if chosen in names else 0,
                on_change=load_example,
            )

        row_two = st.columns(3, gap="large")
        with row_two[0]:
            match = st.number_input(
                "Match Score",
                min_value=-20.0,
                max_value=20.0,
                value=float(saved("match", 2.0)),
                step=1.0,
                key="match_score",
            )
        with row_two[1]:
            mismatch = st.number_input(
                "Mismatch Score",
                min_value=-20.0,
                max_value=20.0,
                value=float(saved("mismatch", -1.0)),
                step=1.0,
                key="mismatch_score",
            )
        with row_two[2]:
            gap = st.number_input(
                "Gap Penalty",
                min_value=-20.0,
                max_value=0.0,
                value=float(saved("gap", -2.0)),
                step=0.5,
                key="gap_score",
            )

        picked = st.session_state.get("example_choice", CUSTOM_OPTION)
        if picked in EXAMPLES:
            st.caption(EXAMPLES[picked][3])

    for key, value in (
        ("mode", mode),
        ("match", float(match)),
        ("mismatch", float(mismatch)),
        ("gap", float(gap)),
        ("example", st.session_state.get("example_choice", names[0])),
    ):
        st.session_state[f"saved_{key}"] = value
    return mode, float(match), float(mismatch), float(gap)


def render_result(alignment: Alignment) -> None:
    mode_label = MODES[alignment.mode]
    section(
        "Alignment Result",
        f"{mode_label} · Match: {fmt(alignment.match_score)}, "
        f"Mismatch: {fmt(alignment.mismatch_score)}, "
        f"Gap: {fmt(alignment.gap_score)}",
    )

    metrics = st.columns(4)
    metrics[0].metric("Alignment Score", fmt(alignment.score))
    metrics[1].metric("Identity", f"{alignment.identity_pct:.1f}%")
    metrics[2].metric("Gaps", alignment.gaps)
    metrics[3].metric("Aligned Length", alignment.columns)

    if alignment.columns:
        if alignment.mode == "local":
            st.success(
                f"Local alignment score: {fmt(alignment.score)} "
                f"(Sequence A residues {alignment.start_a + 1}–{alignment.end_a}, "
                f"Sequence B residues {alignment.start_b + 1}–{alignment.end_b})."
            )
        else:
            st.success(f"Global alignment score: {fmt(alignment.score)} (end-to-end alignment).")
    else:
        st.warning("Local alignment found no region scoring above zero under these settings.")

    tab_alignment, tab_matrix, tab_table, tab_path, tab_download, tab_method = st.tabs(
        ["Alignment", "Matrix & Path", "Matrix Table", "Backtrace", "Download", "Method"]
    )

    with tab_alignment:
        st.markdown(alignment_html(alignment), unsafe_allow_html=True)
        st.caption("`|` identical residues (green), `.` mismatch (orange), space = gap (grey).")
        if alignment.columns:
            st.subheader("Column-by-Column Score")
            st.dataframe(
                column_frame(alignment),
                hide_index=True,
                **STRETCH,
                column_config={
                    "Column": st.column_config.NumberColumn(width="small"),
                    "Type": st.column_config.TextColumn(width="small"),
                    "Score": st.column_config.NumberColumn(format="%g"),
                    "Running Total": st.column_config.NumberColumn(format="%g"),
                },
            )

    with tab_matrix:
        cells = (len(alignment.seq_a) + 1) * (len(alignment.seq_b) + 1)
        if cells <= CHART_LIMIT:
            chart = matrix_chart(alignment)
            if chart is not None:
                st.altair_chart(chart, **STRETCH)
            st.caption(
                f"{cells:,} cells. Darker shading indicates higher score; orange line traces the optimal backtrace path."
            )
        else:
            st.info(
                f"{cells:,} cells — view the **Matrix Table** tab for large matrices "
                f"(heatmap renders up to {CHART_LIMIT:,} cells)."
            )

    with tab_table:
        cells = (len(alignment.seq_a) + 1) * (len(alignment.seq_b) + 1)
        if cells <= STYLE_LIMIT:
            st.subheader("Scoring Matrix")
            st.markdown(matrix_html(alignment, "values"), unsafe_allow_html=True)
            st.caption("Yellow cells highlight the optimal backtrace path; outlined cell marks the final score.")
            st.subheader("Traceback Directions")
            st.markdown(matrix_html(alignment, "arrows"), unsafe_allow_html=True)
            st.caption("↖ diagonal (match/mismatch) · ↑ up (gap in B) · ← left (gap in A) · `·` stop")
        else:
            st.info(f"{cells:,} cells — table styling skipped for large matrices; see plain-text matrix below.")
        with st.expander("Plain-text matrix"):
            st.code(report(alignment).split("Matrix", 1)[-1], language="text")

    with tab_path:
        steps = []
        for step, (i, j) in enumerate(alignment.path):
            move = MOVE_STOP if step == 0 else alignment.moves[i][j]
            diag, up, left = alignment.candidates[i][j]
            steps.append(
                {
                    "Step": step,
                    "Cell": f"({i}, {j})",
                    "A Residue": "-" if i == 0 else f"{alignment.seq_a[i - 1]}{i}",
                    "B Residue": "-" if j == 0 else f"{alignment.seq_b[j - 1]}{j}",
                    "Direction": MOVE_GLYPH[move],
                    "Value": alignment.values[i][j],
                    "Diagonal": diag,
                    "Up": up,
                    "Left": left,
                }
            )
        if steps:
            st.dataframe(
                pd.DataFrame(steps),
                hide_index=True,
                **STRETCH,
                column_config={
                    "Step": st.column_config.NumberColumn(width="small"),
                    "Value": st.column_config.NumberColumn(format="%g"),
                    "Diagonal": st.column_config.NumberColumn(format="%g"),
                    "Up": st.column_config.NumberColumn(format="%g"),
                    "Left": st.column_config.NumberColumn(format="%g"),
                },
            )
        else:
            st.info("No backtrace path available because the local alignment is empty.")

    with tab_download:
        st.download_button(
            "Download alignment report (.txt)",
            report(alignment),
            file_name="alignment_report.txt",
            mime="text/plain",
            type="primary",
        )
        st.download_button(
            "Download aligned sequences (.fasta)",
            to_fasta(alignment),
            file_name="alignment.fasta",
            mime="text/plain",
        )
        st.download_button(
            "Download matrix (.csv)",
            matrix_frame(alignment).to_csv(),
            file_name="matrix.csv",
            mime="text/csv",
        )

    with tab_method:
        st.markdown(
            "**Dynamic Programming Recurrence**\n\n"
            "$$F(i,j) = \\max\\begin{cases} F(i-1,j-1) + s(a_i,b_j) & \\text{match / mismatch}\\\\ "
            "F(i-1,j) + g & \\text{gap in Sequence B}\\\\ F(i,j-1) + g & \\text{gap in Sequence A}\\end{cases}$$\n\n"
            "* **Global Alignment (Needleman–Wunsch):** First row and column are initialized as multiples of the gap penalty $g$. "
            "Backtrace starts at the bottom-right cell $(n, m)$ and ends at $(0, 0)$.\n"
            "* **Local Alignment (Smith–Waterman):** First row and column are initialized to $0$, negative scores floor at $0$, "
            "and backtrace starts from the highest-scoring cell until reaching $0$.\n"
            "* **Tie-breaking rule:** Diagonal → Up → Left."
        )


section(
    "Pairwise Sequence Alignment",
    "Global (Needleman-Wunsch) and local (Smith-Waterman) alignment with editable "
    "scoring metrics, dynamic programming matrix, and highlighted backtrace path.",
)

mode, match, mismatch, gap = settings_card()

if st.session_state.pop("handoff", False):
    st.success("Retrieved sequence copied into **Sequence A** below.")


def saved(key: str, default):
    return st.session_state.get(f"saved_{key}", default)


st.session_state.setdefault("seq_a_text", saved("seq_a", ""))
st.session_state.setdefault("seq_b_text", saved("seq_b", ""))

input_a, input_b = st.columns(2, gap="large")
with input_a:
    text_a = st.text_area("Sequence A", height=140, key="seq_a_text", placeholder="Enter or paste a sequence")
    st.caption(f"{len(''.join(ch for ch in text_a if ch.isalpha()))} residues")
with input_b:
    text_b = st.text_area("Sequence B", height=140, key="seq_b_text", placeholder="Enter or paste a sequence")
    st.caption(f"{len(''.join(ch for ch in text_b if ch.isalpha()))} residues")

st.session_state["saved_seq_a"], st.session_state["saved_seq_b"] = text_a, text_b

if not text_a.strip() or not text_b.strip():
    missing = [label for label, text in (("A", text_a), ("B", text_b)) if not text.strip()]
    st.info(
        "Enter a sequence in "
        + " and ".join(f"**Sequence {label}**" for label in missing)
        + ", or choose a preset example above."
    )
else:
    try:
        alignment = align(text_a, text_b, mode=mode, match=match, mismatch=mismatch, gap=gap)
        render_result(alignment)
    except AlignmentError as exc:
        st.error(str(exc))

footer()