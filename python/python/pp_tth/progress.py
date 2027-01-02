"""Live displays of a running call, as in pp_hj.

``Calculator.evaluate`` takes ``progress=``: None (that of the calculator, by default none), False (none), True (``default_display``: one
line on a terminal, one every minute in a file, a bar in marimo, a line in Jupyter) or a callable. The callable gets the state about ten times a second, a dict:
``title``, ``status`` (``"running"``, ``"cancelling"`` after an interrupt, then once ``"done"``, ``"failed"`` or ``"cancelled"``),
``finished``, ``detail`` (the calculation begun last), ``points_total``, ``calculations_done`` and ``calculations_total`` (one for each point
and kind of term), ``fraction`` (None at the beginning), ``elapsed`` in seconds and ``left``, the forecast of the seconds left in the
complete two-loop part (None before there is one). An exception of the callable stops the call like Ctrl-C.

>>> log = pp_tth.progress.Recorder()                                                     # doctest: +SKIP
>>> calc.evaluate(points, channel="gg", terms="2Re(1loop tree*)", progress=log)          # doctest: +SKIP
"""

from __future__ import annotations

import shutil
import sys
import time

__all__ = ["JupyterDisplay", "LineDisplay", "MarimoDisplay", "Recorder", "TerminalDisplay", "default_display", "describe", "eta"]

# A display appears only for calls that take longer than this.
DELAY = 0.4


def eta(state: dict) -> float | None:
    """Seconds left: the forecast of a long calculation, else from the share of the calculations done; None if unknown."""
    if state.get("left") is not None:
        return state["left"]
    fraction, elapsed = state.get("fraction"), state.get("elapsed", 0.0)
    if fraction is None or not 0.02 < fraction < 1.0 or elapsed < 1.0:
        return None
    return elapsed * (1.0 - fraction) / fraction


def _duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f} s"
    if seconds < 3600:
        return f"{int(seconds // 60)} min {int(seconds % 60):02d} s"
    return f"{int(seconds // 3600)} h {int(seconds % 3600 // 60):02d} min"


def describe(state: dict) -> str:
    """One line: counts, what runs, the time and an estimate of the time left."""
    parts = []
    if state.get("calculations_total"):
        parts.append(f"{state.get('calculations_done', 0)}/{state['calculations_total']} calculations")
    parts.append(state.get("detail") or "starting")
    parts.append(_duration(state.get("elapsed", 0.0)))
    left = eta(state)
    if left is not None and state.get("status") == "running":
        parts.append(f"about {_duration(left)} left")
    return " · ".join(parts)


def _summary(state: dict) -> str:
    title, elapsed = state.get("title", "pp_tth"), _duration(state.get("elapsed", 0.0))
    return {"done": f"✓ {title} · {elapsed}", "cancelled": f"✗ stopped after {elapsed}: {title}"}.get(
        state.get("status"), f"✗ failed after {elapsed}: {title}"
    )


class Recorder:
    """Keeps every state in ``states``."""

    def __init__(self):
        self.states: list[dict] = []

    def __call__(self, state: dict) -> None:
        self.states.append(dict(state))

    @property
    def last(self) -> dict | None:
        return self.states[-1] if self.states else None


class TerminalDisplay:
    """One line on standard error, drawn again in place, and a closing line."""

    def __init__(self, title: str = "pp_tth", stream=None, delay: float = DELAY, width: int = 18):
        self.title, self.delay, self.width = title, delay, width
        self.stream = stream if stream is not None else sys.stderr
        self.shown = False

    def __call__(self, state: dict) -> None:
        if state.get("finished"):
            if self.shown:
                self.stream.write("\r\x1b[2K" + _summary(state) + "\n")
                self.stream.flush()
            return
        if not self.shown and state.get("elapsed", 0.0) < self.delay:
            return
        self.shown = True
        full = int((state.get("fraction") or 0.0) * self.width)
        hint = "  (stopping…)" if state.get("status") == "cancelling" else "  Ctrl-C stops"
        line = f"pp_tth {'━' * full}{'·' * (self.width - full)}  {describe(state)}{hint}"
        columns = shutil.get_terminal_size((100, 20)).columns
        if len(line) > columns - 1:
            line = line[: max(columns - 2, 10)] + "…"
        self.stream.write("\r\x1b[2K" + line)
        self.stream.flush()


class LineDisplay:
    """For a file or a batch job: a line on standard error after ten seconds and then every minute, and a closing line."""

    def __init__(self, title: str = "pp_tth", stream=None, first: float = 10.0, every: float = 60.0):
        self.title, self.next, self.every = title, first, every
        self.stream = stream if stream is not None else sys.stderr
        self.shown = False

    def __call__(self, state: dict) -> None:
        elapsed = state.get("elapsed", 0.0)
        if state.get("finished"):
            line = _summary(state) if self.shown else None
        else:
            line = f"pp_tth: {describe(state)}" if elapsed >= self.next else None
        if line is not None:
            self.shown, self.next = True, elapsed + self.every
            self.stream.write(line + "\n")
            self.stream.flush()


class MarimoDisplay:
    """A progress bar of marimo, removed when the call returns."""

    def __init__(self, title: str = "pp_tth", delay: float = DELAY):
        self.title, self.delay = title, delay
        self._context = self._bar = None
        self._shown = 0

    def __call__(self, state: dict) -> None:
        import marimo as mo

        if state.get("finished"):
            if self._context is not None:
                self._context.__exit__(None, None, None)
                self._context = None
            return
        if self._context is None:
            if state.get("elapsed", 0.0) < self.delay:
                return
            self._context = mo.status.progress_bar(
                total=1000,
                title=self.title,
                subtitle=describe(state),
                show_rate=False,
                show_eta=False,
                remove_on_exit=True,
            )
            self._bar = self._context.__enter__()
        done = max(self._shown, int(1000 * (state.get("fraction") or 0.0)))
        step, self._shown = done - self._shown, done
        self._bar.update(increment=step, subtitle=describe(state))


class JupyterDisplay:
    """A line of HTML in the output of a Jupyter cell, updated in place."""

    def __init__(self, title: str = "pp_tth", delay: float = DELAY):
        self.title, self.delay = title, delay
        self._handle = None
        self._last = 0.0

    def __call__(self, state: dict) -> None:
        from IPython.display import HTML, display  # type: ignore[import-not-found]

        now = time.monotonic()
        if self._handle is None:
            if not state.get("finished") and state.get("elapsed", 0.0) >= self.delay:
                self._handle, self._last = display(HTML(_progress_html(state)), display_id=True), now
        elif state.get("finished") or now - self._last >= 0.25:
            self._last = now
            self._handle.update(HTML(_progress_html(state)))


def _progress_html(state: dict) -> str:
    from ._html import esc

    finished = state.get("finished")
    text = _summary(state) if finished else describe(state)
    width = 100 * (state.get("fraction") or 0.0)
    bar = (
        ""
        if finished
        else '<div style="height:4px;background:rgba(128,128,128,.28);border-radius:2px;width:260px;margin:3px 0">'
        f'<div style="height:4px;width:{width:.1f}%;background:#2a6cb0;border-radius:2px"></div></div>'
    )
    return (
        '<div style="font-family:system-ui,sans-serif;font-size:12.5px">'
        f'<b>{esc(state.get("title", "pp_tth"))}</b>{bar}<div style="opacity:.72">{esc(text)}</div></div>'
    )


def _in_marimo() -> bool:
    if "marimo" not in sys.modules:
        return False
    try:
        return bool(sys.modules["marimo"].running_in_notebook())
    except Exception:
        return False


def _in_jupyter() -> bool:
    shell = sys.modules.get("IPython")
    try:
        return shell is not None and type(shell.get_ipython()).__name__ == "ZMQInteractiveShell"
    except Exception:
        return False


def default_display(title: str = "pp_tth"):
    """The display for ``progress=True``; None if there is no standard error and no notebook."""
    if _in_marimo():
        return MarimoDisplay(title)
    if _in_jupyter():
        return JupyterDisplay(title)
    stream = sys.stderr
    if stream is None:
        return None
    return TerminalDisplay(title) if hasattr(stream, "isatty") and stream.isatty() else LineDisplay(title)
