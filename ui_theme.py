from importlib.metadata import version
import streamlit as st


def is_dark() -> bool:
    try:
        return st.context.theme.type == "dark"
    except Exception:
        return False


def get_palette() -> dict[str, str]:
    if is_dark():
        return {
            "GRAD": "linear-gradient(135deg,#0b3b46 0%,#123a63 55%,#2a1d5e 100%)",
            "ACCENT": "#5eead4",
            "ACCENT_SOFT": "rgba(94,234,212,0.14)",
            "ACCENT_LINE": "rgba(94,234,212,0.50)",
            "SURFACE": "#1e293b",
            "SURFACE2": "rgba(30,41,59,0.60)",
            "BORDER": "rgba(148,163,184,0.32)",
            "TEXT": "#f8fafc",
            "MUTED": "#cbd5e1",
            "PLOT_BG": "#0e1117",
            "PLOT_STROKE": "#0f172a",
            "EDGE_COLOR": "#94a3b8",
            "CODE_BG": "#0b1220",
            "CODE_FG": "#f1f5f9",
            "MATCH": "#34d399",
            "MISMATCH": "#fb923c",
            "GAP": "#94a3b8",
            "PATH_BG": "#6b4e0f",
            "PATH_FG": "#ffe9a8",
            "PATH_LINE": "#f0b429",
            "SHADOW": "0 8px 24px rgba(0,0,0,0.45)",
            "TAB_ACTIVE_BG": "linear-gradient(135deg,#0f766e,#1d4ed8)",
            "TAB_ACTIVE_FG": "#ffffff",
            "HEADER_BG": "#0e1117",
        }
    return {
        "GRAD": "linear-gradient(135deg,#0f766e 0%,#155e75 52%,#1e3a8a 100%)",
        "ACCENT": "#0f766e",
        "ACCENT_SOFT": "rgba(15,118,110,0.09)",
        "ACCENT_LINE": "rgba(15,118,110,0.40)",
        "SURFACE": "#f8fafc",
        "SURFACE2": "rgba(248,250,252,0.92)",
        "BORDER": "rgba(15,23,42,0.14)",
        "TEXT": "#0f172a",
        "MUTED": "#475569",
        "PLOT_BG": "#ffffff",
        "PLOT_STROKE": "#ffffff",
        "EDGE_COLOR": "#64748b",
        "CODE_BG": "#0f172a",
        "CODE_FG": "#f8fafc",
        "MATCH": "#059669",
        "MISMATCH": "#c2410c",
        "GAP": "#64748b",
        "PATH_BG": "#fde68a",
        "PATH_FG": "#3f2d00",
        "PATH_LINE": "#b45309",
        "SHADOW": "0 6px 20px rgba(15,23,42,0.07)",
        "TAB_ACTIVE_BG": "linear-gradient(135deg,#0f766e,#1d4ed8)",
        "TAB_ACTIVE_FG": "#ffffff",
        "HEADER_BG": "#ffffff",
    }


PALETTE = get_palette()


def stretch_kwargs() -> dict:
    try:
        major, minor = (int(part) for part in version("streamlit").split(".")[:2])
    except Exception:
        return {"width": "stretch"}
    return {"width": "stretch"} if (major, minor) >= (1, 49) else {"use_container_width": True}


STRETCH = stretch_kwargs()

CSS_TEMPLATE = """
<style>
.block-container { padding-top: 3.4rem; padding-bottom: 2.2rem; max-width: 1180px; }
[data-testid="stAppDeployButton"] { display: none; }

/* Ensure headings and subheaders always adapt to light/dark theme */
h1, h2, h3, h4, [data-testid="stHeading"] * {
    color: __TEXT__ !important;
}

.stTabs [role="tablist"] { gap: .45rem; border-bottom: 1px solid __BORDER__; padding-bottom: .25rem; }
.stTabs [role="tab"] {
    flex: 0 0 auto !important; width: auto !important; min-width: max-content !important;
    padding: .52rem 1rem !important; border-radius: 12px 12px 0 0;
    background: transparent; border: 1px solid transparent; border-bottom: none;
    white-space: nowrap; box-shadow: none;
}
.stTabs [role="tab"] p { font-weight: 650; font-size: .95rem; letter-spacing: .01em; margin: 0; }
.stTabs [role="tab"][aria-selected="false"] p { color: __MUTED__ !important; }
.stTabs [role="tab"][aria-selected="false"]:hover { background: __ACCENT_SOFT__; }
.stTabs [role="tab"][aria-selected="false"]:hover p { color: __ACCENT__ !important; }
.stTabs [role="tab"][aria-selected="true"] { background: __TAB_ACTIVE_BG__; box-shadow: __SHADOW__; }
.stTabs [role="tab"][aria-selected="true"] p { color: __TAB_ACTIVE_FG__ !important; }
.stTabs [aria-hidden="true"].react-aria-SelectionIndicator,
.stTabs .react-aria-SelectionIndicator { display: none !important; }

[data-testid="stMetric"] {
    background: __SURFACE2__;
    border: 1px solid __BORDER__; border-left: 4px solid __ACCENT__;
    border-radius: 14px; padding: .85rem 1rem .75rem 1rem;
    box-shadow: __SHADOW__;
}
[data-testid="stMetricLabel"] p { font-size: .82rem; letter-spacing: .02em; color: __MUTED__ !important; font-weight: 600; }
[data-testid="stMetricValue"], [data-testid="stMetricValue"] > div { font-size: 1.48rem !important; line-height: 1.3; }
[data-testid="stMetricValue"] { color: __ACCENT__ !important; font-weight: 750; }

/* Clean bordered container styling without forcing column min-heights */
[data-testid="stVerticalBlockBorderWrapper"] {
    background: __SURFACE2__;
    border-radius: 16px;
    border: 1px solid __BORDER__;
    box-shadow: __SHADOW__;
}

/* Page navigation links */
[data-testid="stPageLink-NavLink"],
a[data-testid="stPageLink-NavLink"] {
    border-radius: 10px !important;
    padding: 0.45rem 0.85rem !important;
    border: 1px solid __ACCENT_LINE__ !important;
    background: __SURFACE__ !important;
    color: __TEXT__ !important;
    transition: background 0.18s ease, border-color 0.18s ease;
}
[data-testid="stPageLink-NavLink"] p,
[data-testid="stPageLink-NavLink"] span {
    color: __TEXT__ !important;
    font-weight: 600 !important;
}
[data-testid="stPageLink-NavLink"]:hover,
a[data-testid="stPageLink-NavLink"]:hover {
    border-color: __ACCENT__ !important;
    background: __ACCENT_SOFT__ !important;
}
[data-testid="stPageLink-NavLink"]:hover p,
[data-testid="stPageLink-NavLink"]:hover span {
    color: __ACCENT__ !important;
    font-weight: 700 !important;
}

[data-testid^="stBaseButton-"] { border-radius: 10px; font-weight: 650; }
[data-testid^="stBaseButton-primary"] {
    background: __TAB_ACTIVE_BG__ !important; color: #fff !important;
    border: none !important; box-shadow: __SHADOW__;
}
[data-testid^="stBaseButton-primary"] p { color: #fff !important; }
[data-testid^="stBaseButton-primary"]:hover { filter: brightness(1.08); }
[data-testid^="stBaseButton-secondary"] { border: 1px solid __ACCENT_LINE__ !important; }
[data-testid^="stBaseButton-secondary"]:hover { border-color: __ACCENT__ !important; color: __ACCENT__ !important; }

.stTextArea textarea, .stTextInput input { border-radius: 10px !important; font-size: .92rem !important; }
[data-testid="stForm"] { border: 1px solid __BORDER__; border-radius: 16px; padding: 1.1rem; background: __SURFACE__; }

.aln-block {
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    background: __CODE_BG__; color: __CODE_FG__; border-radius: 14px;
    padding: 1rem 1.15rem; line-height: 1.45; font-size: .95rem;
    overflow-x: auto; box-shadow: __SHADOW__; border: 1px solid __BORDER__;
}
.aln-block .lbl { opacity: .65; }

.matrix-wrap { overflow: auto; max-height: 540px; border: 1px solid __BORDER__; border-radius: 10px; }
table.matrix { border-collapse: separate; border-spacing: 0;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: .84rem; }
table.matrix th, table.matrix td { padding: 3px 8px; text-align: right; min-width: 2.2rem;
    border-bottom: 1px solid __BORDER__; border-right: 1px solid __BORDER__; color: __TEXT__; }
table.matrix th { font-weight: 650; text-align: center; color: __MUTED__; }
table.matrix thead th { position: sticky; top: 0; z-index: 2; background: __HEADER_BG__; }
.matrix-cell-path { background: __PATH_BG__ !important; color: __PATH_FG__ !important; font-weight: 700; }
.matrix-cell-score { outline: 2px solid __PATH_LINE__; outline-offset: -2px; }

.muted { color: __MUTED__; font-size: .88rem; }
</style>
"""


def inject_css() -> None:
    palette = get_palette()
    css = CSS_TEMPLATE
    for key, value in palette.items():
        css = css.replace(f"__{key}__", value)
    st.markdown(css, unsafe_allow_html=True)


def hero(subtitle: str = "LEE HUI ZHEN · A24CS0259") -> None:
    palette = get_palette()
    st.markdown(
        f"""
<div style="background:{palette['GRAD']};border-radius:20px;padding:1.5rem 1.75rem;
            box-shadow:{palette['SHADOW']};margin-bottom:1.1rem">
  <div style="font-size:2rem;line-height:1;margin-bottom:.35rem">🧬</div>
  <div style="color:#ffffff;margin:0 0 .3rem 0;font-size:1.75rem;font-weight:750;letter-spacing:-.01em">
      SECB3103 Bioinformatics II Assessments
  </div>
  <p style="color:rgba(255,255,255,.92);margin:0;font-size:.98rem">
      {subtitle}
  </p>
</div>
""",
        unsafe_allow_html=True,
    )


def section(title: str, subtitle: str = "") -> None:
    palette = get_palette()
    st.markdown(
        f"""
<div style="margin:.2rem 0 .1rem 0">
  <span style="font-size:1.22rem;font-weight:720;color:{palette['TEXT']} !important">{title}</span>
</div>
<div style="height:3px;width:64px;border-radius:3px;background:{palette['ACCENT']};margin:.35rem 0 .55rem 0"></div>
""",
        unsafe_allow_html=True,
    )
    if subtitle:
        st.caption(subtitle)


def footer() -> None:
    palette = get_palette()
    st.markdown(
        f'<div style="margin-top:2rem;padding-top:.8rem;border-top:1px solid {palette["BORDER"]};'
        f'color:{palette["MUTED"]};font-size:.82rem">SECB3103 Bioinformatics II · LEE HUI ZHEN</div>',
        unsafe_allow_html=True,
    )