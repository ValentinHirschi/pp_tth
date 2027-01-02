"""HTML of the tables in notebooks, in the style of pp_hj's, for light and dark themes."""

from __future__ import annotations

import html
import math
from collections.abc import Iterable, Sequence

# How a notebook says that its theme is dark.
DARK = ':is(.dark,[data-theme="dark"])'

CSS = """
.pptth{--ink:#16202e;--ink2:#5a6573;--ink3:#8b95a1;--hair:#e3e7ec;--wash:#f5f7f9;
 --good:#0b7a0b;--good-bg:#e6f4e6;--warn:#9a4a12;--warn-bg:#fcefe4;--bad:#b42323;--bad-bg:#fbe9e9;
 font-family:system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;
 color:var(--ink);font-size:13px;line-height:1.4;max-width:100%;overflow-x:auto}
@dark .pptth{--ink:#e8ebef;--ink2:#a9b2bd;--ink3:#7d8794;--hair:#343a42;
 --wash:#22272e;--good:#5fd35f;--good-bg:#173317;--warn:#f0a36b;--warn-bg:#3a2516;--bad:#ff8a8a;--bad-bg:#3d1c1c}
.pptth .hd{display:flex;align-items:baseline;gap:.55em;flex-wrap:wrap;margin:0 0 .4em}
.pptth .ttl{font-weight:650;font-size:14px}
.pptth .sub{color:var(--ink2);font-size:12px}
.pptth table{border-collapse:collapse;font-variant-numeric:tabular-nums;margin:0}
.pptth th{font-weight:500;color:var(--ink2);font-size:11.5px;text-align:right;padding:3px 10px 4px;
 border-bottom:1px solid var(--hair);white-space:nowrap;vertical-align:bottom}
.pptth td{padding:4px 10px;text-align:right;border-bottom:1px solid var(--hair);white-space:nowrap;vertical-align:top}
.pptth tr:last-child td{border-bottom:none}
.pptth .l{text-align:left}
.pptth .wrap{text-align:left;white-space:normal;max-width:34em}
.pptth .e{display:block;color:var(--ink2);font-size:11px;line-height:1.25}
.pptth .m{color:var(--ink3)}
.pptth .b{display:inline-block;font-size:10.5px;font-weight:650;border-radius:9px;padding:0 6px;margin-left:5px;white-space:nowrap}
.pptth .b.ok{color:var(--good);background:var(--good-bg)}
.pptth .b.miss{color:var(--warn);background:var(--warn-bg)}
.pptth .b.fail{color:var(--bad);background:var(--bad-bg)}
.pptth .b.n{color:var(--ink2);background:var(--wash)}
.pptth .fail{color:var(--bad);text-align:left;white-space:normal;max-width:48em}
.pptth sup{font-size:.72em;line-height:0}
.pptth .note{color:var(--ink2);font-size:11.5px;margin-top:.45em}
""".replace("@dark", DARK)


def esc(text: object) -> str:
    return html.escape(str(text), quote=True)


def page(body: str) -> str:
    """A fragment that stands alone: the style sheet and the body."""
    return f'<div class="pptth"><style>{CSS}</style>{body}</div>'


def header(title: str, subtitle: str = "", badges: str = "") -> str:
    sub = f'<span class="sub">{subtitle}</span>' if subtitle else ""
    return f'<div class="hd"><span class="ttl">{title}</span>{sub}{badges}</div>'


def badge(kind: str, text: str) -> str:
    """``ok``, ``miss``, ``fail`` or ``n`` (neutral): icon and word carry the meaning, the colour supports it."""
    icon = {"ok": "✓ ", "miss": "△ ", "fail": "✗ ", "n": ""}[kind]
    return f'<span class="b {kind}">{icon}{esc(text)}</span>'


def sci(x: float, digits: int = 4) -> str:
    """Plain between 1e-2 and 1e5, else ``m × 10<sup>e</sup>``."""
    x = float(x)
    if math.isnan(x):
        return '<span class="m">nan</span>'
    if math.isinf(x):
        return "∞" if x > 0 else "−∞"
    if x == 0.0:
        return "0"
    mantissa, exponent = f"{abs(x):.{max(digits, 1) - 1}e}".split("e")
    power = int(exponent)
    sign = "−" if x < 0 else ""
    if -2 <= power < 5:
        return f"{sign}{abs(x):.{max(digits - 1 - power, 0)}f}"
    return f"{sign}{mantissa} × 10<sup>{str(power).replace('-', '−')}</sup>"


def eps(power: int) -> str:
    """The head of a column."""
    return "finite" if power == 0 else f"ε<sup>{str(power).replace('-', '−')}</sup>"


def digits_for(value: float, error: float, most: int = 9) -> int:
    """Significant digits that the error leaves, and one more; at least one."""
    if not value or not math.isfinite(error) or abs(error) >= abs(value):
        return 1
    return most if error == 0.0 else max(1, min(most, int(-math.log10(error / abs(value))) + 1))


def table(head: Sequence[str], rows: Iterable[str]) -> str:
    return f"<table><thead><tr>{''.join(head)}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def th(text: str, cls: str = "") -> str:
    return f'<th class="{cls}">{text}</th>' if cls else f"<th>{text}</th>"


def td(text: str, cls: str = "", span: int = 1) -> str:
    attrs = (f' class="{cls}"' if cls else "") + (f' colspan="{span}"' if span > 1 else "")
    return f"<td{attrs}>{text}</td>"


def rows_shown(n: int, most: int = 40) -> list[int | None]:
    """All rows up to ``most``, else the first and the last ones with None for the gap."""
    return list(range(n)) if n <= most else [*range(most - 6), None, *range(n - 5, n)]


def seconds_text(seconds: float) -> str:
    if seconds < 1.0:
        return f"{seconds * 1e3:.0f} ms"
    return f"{seconds:.2f} s" if seconds < 120.0 else f"{seconds / 60.0:.1f} min"
