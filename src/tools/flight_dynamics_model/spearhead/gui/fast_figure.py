"""Flight Deck plots built as plain Plotly JSON.

``plotly.graph_objects`` validates every property and every point. Building the
twelve SITL flight plots that way took about 0.8 s on a 2.3 GHz core, on the web
server's event loop, every two seconds of flight for every page showing them.
:class:`FastFigure` offers the few ``go.Figure`` methods those plots use and
returns the same JSON as ``go.Figure.to_plotly_json()`` (checked against Plotly
in ``test_fast_figure.py``) in a few milliseconds. Pass it to ``ui.plotly`` as
a dict figure.
"""

from __future__ import annotations

from collections import OrderedDict
from copy import deepcopy
from functools import lru_cache
import json
import threading

from .plotting import _flight_deck_base_figure


def _magic(key, value):
    """Plotly's ``title_text=...`` shorthand as a nested dict."""
    parts = key.split("_")
    if len(parts) > 1 and parts[0] in ("title", "line", "font", "marker"):
        nested = value
        for part in reversed(parts[1:]):
            nested = {part: nested}
        return parts[0], nested
    return key, value


def _merge(target, updates):
    for key, value in updates.items():
        key, value = _magic(key, value)
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            _merge(target[key], value)
        else:
            target[key] = deepcopy(value)


@lru_cache(maxsize=64)
def _base_layout(title):
    layout = _flight_deck_base_figure(title)[1].to_plotly_json()["layout"]
    template = layout.pop("template")
    return layout, template


@lru_cache(maxsize=512)
def _line(kind, value, options):
    """Shapes and annotations Plotly adds for one add_hline/add_vline call."""
    figure = _flight_deck_base_figure("")[1]
    getattr(figure, f"add_{kind}")(value, **json.loads(options))
    layout = figure.to_plotly_json()["layout"]
    return layout.get("shapes", []), layout.get("annotations", [])


class _Traces:
    """Stands in for ``plotly.graph_objects`` inside sitl_figures."""

    @staticmethod
    def Scatter(**properties):  # noqa: N802 - mirrors go.Scatter
        return {**properties, "type": "scatter"}


go = _Traces


class FastFigure:
    """The subset of ``go.Figure`` used by the SITL flight plots, as plain JSON."""

    def __init__(self, title):
        layout, template = _base_layout(title)
        self.layout = deepcopy(layout)
        self.template = template  # Shared, never changed.
        self.data = []

    def add_trace(self, trace):
        self.data.append(trace)

    def update_layout(self, **updates):
        _merge(self.layout, updates)

    def update_xaxes(self, **updates):
        _merge(self.layout.setdefault("xaxis", {}), updates)

    def update_yaxes(self, **updates):
        _merge(self.layout.setdefault("yaxis", {}), updates)

    def _add_line(self, kind, value, options):
        shapes, annotations = _line(kind, value, json.dumps(options, sort_keys=True))
        if shapes:
            self.layout.setdefault("shapes", []).extend(deepcopy(shapes))
        if annotations:
            self.layout.setdefault("annotations", []).extend(deepcopy(annotations))

    def add_hline(self, y, **options):
        self._add_line("hline", y, options)

    def add_vline(self, x, **options):
        self._add_line("vline", x, options)

    def add_annotation(self, **properties):
        self.layout.setdefault("annotations", []).append(deepcopy(properties))

    def to_plotly_json(self):
        return {"data": self.data, "layout": {**self.layout, "template": self.template}}


class FigureCache:
    """Plot JSON shared by every page showing the same flight, at most ``size`` versions.

    Keys come from ``sitl_page.plot_key``, so they name one flight (its run folder) and
    one plot version of it; a visitor only ever asks for the flight on its own
    page, so sharing exposes nothing new. Lookups never hold the FlightPool lock,
    and building happens outside this cache's own lock.
    """

    def __init__(self, size=6):
        self.size, self.builds = size, 0
        self._figures = OrderedDict()
        self._lock = threading.Lock()

    def get_or_build(self, key, build):
        with self._lock:
            figures = self._figures.get(key)
            if figures is not None:
                self._figures.move_to_end(key)
                return figures
        figures = build()
        with self._lock:
            self.builds += 1
            self._figures[key] = figures
            self._figures.move_to_end(key)
            while len(self._figures) > self.size:
                self._figures.popitem(last=False)
        return figures
