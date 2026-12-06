"""
Centralized font and figure configuration for manuscript figures.

All plotting helpers should import and call apply_manuscript_style() at module level
to ensure consistent font family, sizes, and SVG text rendering across all figures.

Target: Illustrator artboard 160.8 × 140.1 pt (2.233 × 1.946 in)
Font: Helvetica (swap to Meridian Pro in Illustrator via global replace)
SVG: text rendered as editable <text> elements, not paths
"""

import matplotlib.ticker as _ticker
import matplotlib.pyplot as plt
import math
import os

# Panel dimensions (single regression scatter)
PANEL_WIDTH = 2.233   # inches (160.8 pt)
PANEL_HEIGHT = 1.946  # inches (140.1 pt)
PANEL_SIZE = (PANEL_WIDTH, PANEL_HEIGHT)

# Font sizes (pt) — matched to Illustrator template
FONT_SIZES = {
    'title': 7,
    'axis_label': 6,
    'tick': 4,
    'stats': 6,
    'panel_label': 8,
    'legend': 4,
    'legend_title': 5,
    'caption': 4,
}

# Font family
FONT_FAMILY = 'Helvetica'

# Journal profile: the journal's figure style (Arial, 183 mm page width).
# Panels are drawn at the size they print, so these are the printed sizes.
# Switch on with FIG_STYLE=journal (environment) or use_journal_style().
JOURNAL_SIZES = {
    'title': 5.5,          # plot title
    'section_title': 6.5,  # section / cohort title above a row of panels
    'axis_label': 5.0,
    'tick': 4.5,
    'stats': 4.5,
    'panel_label': 9.3,    # bold, lower case
    'legend': 4.5,
    'legend_title': 4.5,
    'caption': 4.5,
}
# FIG_SIZE_STEP=up: one step larger for dense Extended Data figures (ED2-ED4); panel letters stay 9.3 pt.
JOURNAL_SIZES_UP = {'title': 7.0, 'section_title': 7.0, 'axis_label': 6.5, 'tick': 5.5, 'stats': 5.5,
                    'legend': 5.5, 'legend_title': 5.5, 'caption': 5.5}
if os.environ.get('FIG_SIZE_STEP') == 'up':
    JOURNAL_SIZES.update(JOURNAL_SIZES_UP)
JOURNAL_LINES = {'axes': 0.3, 'ticks': 0.3, 'tick_len': 2.0, 'data': 0.6, 'hairline': 0.12}
# Figure style rules (main and Extended Data figures):
#  - Panels of one figure share one plot-frame size, point size and statistics-label position: draw each
#    panel with journal_axes() (fixed mm margins), never tight_layout / bbox_inches='tight'.
#  - Numbers: three significant figures, trailing zeros kept (Q = 0.0190, not 0.019). β to three decimals,
#    or three significant figures when |β| < 0.01 (0.00934, not 0.009). P/Q as decimals down to 0.001,
#    m.mm × 10⁻ⁿ below (journal_beta / _journal_q).
#  - Signs, as the journal sets the main figures: a negative number (ticks, β) takes the en dash (–0.5);
#    an exponent and an operator take the true minus (10⁻⁵, '−log₁₀', '1 − r'); never a hyphen.
#  - Log axes name their base as a subscript: log_label() -> '−log₁₀(P value)', 'log₂ fibrinogen'.
#  - Sentence case inside labels ('CSF fibrinogen', 'log₂ fibrinogen'); capital only at the start.
#  - The neurogranin SomaScan aptamer is labelled NG36 on every panel; captions say it is the aptamer for NRGN.
#  - Q only for a BH value from a declared family; a single pre-specified test is P. Nominal P values say so
#    in the caption.
#  - Plot titles 5.5 pt, section titles 6.5 pt. A header rule only spans panels that share a cohort (none
#    over a single panel), stops 6 pt short of any text or icon, and an icon sits 2.5 pt from its title.
#    Solid rules mark section titles; dashed rules mark a cohort or shared axis label across panels.
JOURNAL_FONT = 'Arial'
JOURNAL_PAGE_WIDTH_IN = 183 / 25.4
STYLE = 'manuscript'


def use_journal_style():
    """Switch this module to the journal profile in place (FONT_SIZES is mutated,
    so helpers that already imported it see the new sizes) and apply rcParams."""
    global FONT_FAMILY, STYLE
    FONT_SIZES.update(JOURNAL_SIZES)
    FONT_FAMILY = JOURNAL_FONT
    STYLE = 'journal'
    apply_manuscript_style()


def apply_manuscript_style():
    """Apply standardized rcParams for all manuscript figures.

    Call this once at module level in every plotting helper.
    Sets font family, SVG text rendering, and default sizes.
    """
    plt.rcParams.update({
        # Font family
        'font.family': 'sans-serif',
        'font.sans-serif': [FONT_FAMILY, 'Arial', 'DejaVu Sans'],

        # SVG: render text as editable <text> elements, not paths
        'svg.fonttype': 'none',

        # Default sizes (can be overridden per-call)
        'font.size': FONT_SIZES['stats'],
        'axes.titlesize': FONT_SIZES['title'],
        'axes.labelsize': FONT_SIZES['axis_label'],
        'xtick.labelsize': FONT_SIZES['tick'],
        'ytick.labelsize': FONT_SIZES['tick'],
        'legend.fontsize': FONT_SIZES['legend'],
        'legend.title_fontsize': FONT_SIZES['legend_title'],
        'figure.titlesize': FONT_SIZES['title'],

        # High-quality output
        'figure.dpi': 300,
        'savefig.dpi': 600,
        'savefig.bbox': 'standard' if STYLE == 'journal' else 'tight',  # journal panels are sized to print
    })
    if STYLE == 'journal':
        L = JOURNAL_LINES
        plt.rcParams.update({
            'font.sans-serif': [JOURNAL_FONT],
            'pdf.fonttype': 42, 'ps.fonttype': 42,
            'mathtext.fontset': 'custom', 'mathtext.rm': JOURNAL_FONT,
            'mathtext.it': f'{JOURNAL_FONT}:italic', 'mathtext.bf': f'{JOURNAL_FONT}:bold',
            'mathtext.default': 'regular',
            'axes.linewidth': L['axes'], 'axes.edgecolor': 'black',
            'xtick.major.width': L['ticks'], 'ytick.major.width': L['ticks'],
            'xtick.minor.width': L['hairline'], 'ytick.minor.width': L['hairline'],
            'xtick.major.size': L['tick_len'], 'ytick.major.size': L['tick_len'],
            'xtick.color': 'black', 'ytick.color': 'black',
            'axes.labelcolor': 'black', 'text.color': 'black',
            'lines.linewidth': L['data'], 'patch.linewidth': L['axes'],
            'grid.linewidth': L['hairline'], 'grid.color': '0.8',
            'legend.frameon': False,
            'axes.titleweight': 'normal',
            'axes.unicode_minus': True,
        })
        _ticker.Formatter.fix_minus = staticmethod(journal_minus)   # tick labels: en dash for negatives


# Q-value / p-value formatting
# Unicode superscript characters for clean scientific notation
_SUPERSCRIPT_MAP = str.maketrans('0123456789-', '⁰¹²³⁴⁵⁶⁷⁸⁹⁻')


def _to_superscript(s: str) -> str:
    """Convert a string of digits and minus signs to Unicode superscripts."""
    return s.translate(_SUPERSCRIPT_MAP)


def _journal_q(q: float) -> str:
    """Journal number style: 3 significant figures; below 0.001 as
    'm.mm × 10$^{-n}$' (mathtext superscript in Arial, true minus)."""
    if q >= 0.001:
        return f'{q:#.3g}' if q < 1 else f'{q:.3f}'   # '#' keeps trailing zeros: 0.0190
    mantissa, exp = f'{q:.2e}'.split('e')
    return f'{mantissa} × 10$^{{{int(exp)}}}$'.replace('-', '−')


def format_q_value(q: float) -> str:
    """Format a q-value for display on figures.

    - q >= 0.001  → decimal, e.g. "0.04"
    - q < 0.001   → Unicode superscript, e.g. "3.6 × 10⁻³"

    Uses Unicode superscripts so text stays editable in Illustrator SVGs.
    """
    if q is None or math.isnan(q):
        return 'NA'
    if STYLE == 'journal':
        return _journal_q(q)
    if q >= 0.001:
        # Use up to 3 significant figures, strip trailing zeros
        return f'{q:.3f}'.rstrip('0').rstrip('.')
    # Scientific notation with Unicode superscript exponent
    mantissa, exp = f'{q:.1e}'.split('e')
    exp_int = int(exp)
    sup = _to_superscript(str(exp_int))
    return f'{mantissa} × 10{sup}'


def format_stats_line(beta: float, q: float, p_label: str = 'Q', stat: str = 'β') -> str:
    """Format a single stats line: β = 0.294 (Q = 0.04)"""
    q_str = format_q_value(q)
    if STYLE == 'journal':
        lab = 'P' if p_label.lower() == 'p' else p_label
        b = journal_beta(beta)
        return f'$\\mathit{{{stat}}}$ = {b} ($\\mathit{{{lab}}}$ = {q_str})'
    return f'{stat} = {beta:.3f} ({p_label} = {q_str})'


# Scatter-panel layout, as in Fig. 6 (also used by ED5/ED6): plot title 5.0 pt, about 1.2 pt above the
# frame; statistics line inside the frame, its baseline 11.0 pt right of and 10.69 pt below the frame's
# top-left corner.
JOURNAL_PANEL = {'title_pt': 5.0, 'title_pad': 1.2, 'stat_dx': 11.0, 'stat_base': 10.69, 'subtitle_pt': 5.0}
# Extra title pad: matplotlib measures the title from its descender, so this gives the 1.2 pt gap.
_TITLE_PAD_EXTRA = 1.1
if os.environ.get('FIG_SIZE_STEP') == 'up':   # larger ED figures: titles and subtitles follow the step
    JOURNAL_PANEL.update(title_pt=JOURNAL_SIZES_UP['title'], subtitle_pt=JOURNAL_SIZES_UP['axis_label'])


def journal_panel_title(ax, text):
    """Plot title as Fig. 6 sets it (one line, 5.0 pt, just above the frame)."""
    return ax.set_title(text, fontsize=JOURNAL_PANEL['title_pt'], pad=JOURNAL_PANEL['title_pad'] + _TITLE_PAD_EXTRA)


def journal_stats(ax, label, headroom=0.18):
    """Statistics line at Fig. 6's position inside the frame; adds headroom so no point sits under it."""
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + headroom * (hi - lo))
    return ax.annotate(label, xy=(0, 1), xycoords='axes fraction', textcoords='offset points',
                       xytext=(JOURNAL_PANEL['stat_dx'], -JOURNAL_PANEL['stat_base']),
                       va='baseline', ha='left', fontsize=FONT_SIZES['stats'])


def journal_header(width_mm, title, subtitle, height_mm=7.5):
    """Section header bar (title over the cohort subtitle in parentheses), as above the main figures' rows."""
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    fig.text(0.0, 0.88, title, fontsize=FONT_SIZES['section_title'], va='top', ha='left')
    fig.text(0.0, 0.06, subtitle, fontsize=JOURNAL_PANEL['subtitle_pt'], va='bottom', ha='left')
    return fig


def journal_panel_size(width_mm: float, height_mm: float) -> tuple:
    """Figure size in inches for a panel drawn at its printed size."""
    return (width_mm / 25.4, height_mm / 25.4)


def journal_axes(w_mm, h_mm, left=10.5, right=1.5, bottom=8.0, top=6.5):
    """Figure at print size with one axes box at fixed mm margins, so every panel drawn with the same
    arguments has the same plot frame whatever its labels (save with bbox_inches=None)."""
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=journal_panel_size(w_mm, h_mm))
    ax = fig.add_axes([left / w_mm, bottom / h_mm, 1 - (left + right) / w_mm, 1 - (bottom + top) / h_mm])
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=FONT_SIZES['tick'], pad=1.5)
    ax.xaxis.labelpad = 2
    ax.yaxis.labelpad = 2
    return fig, ax


def journal_minus(s):
    """Negative numbers take the journal's en dash; inside mathtext ($…$, exponents) the true minus stays."""
    parts = str(s).split('$')
    return '$'.join(p.replace('-', '–').replace('−', '–') if k % 2 == 0 else p for k, p in enumerate(parts))


def journal_beta(beta):
    """β to three decimals, or three significant figures when 0 < |β| < 0.01; en dash for a negative."""
    b = f'{beta:#.3g}' if 0 < abs(beta) < 0.01 else f'{beta:.3f}'
    return b.replace('-', '–')


def log_label(base: int, what: str, negative: bool = False) -> str:
    """Axis label with the log base as a subscript and a true minus: log_label(10, '(P value)', True)
    -> '−log$_{10}$(P value)'; log_label(2, ' fibrinogen') -> 'log$_{2}$ fibrinogen'."""
    return f"{'−' if negative else ''}log$_{{{base}}}${what}"


if os.environ.get('FIG_STYLE', '').lower() == 'journal':
    use_journal_style()


# Multi-panel grid sizing
def grid_figsize(n_rows: int, n_cols: int,
                 h_spacing: float = 0.3,
                 v_spacing: float = 0.3) -> tuple:
    """Calculate figure size for a multi-panel grid of standard panels."""
    w = n_cols * PANEL_WIDTH + (n_cols - 1) * h_spacing
    h = n_rows * PANEL_HEIGHT + (n_rows - 1) * v_spacing
    return (w, h)
