"""Assemble the self-contained HTML report.

The page template, stylesheet and script live next to this module as plain
files. They are filled in with plain string replacement of ``<!--RR:...-->``
markers, not string.Template, because the JavaScript uses ``${...}``.
"""

import html
import json
import re
from datetime import datetime, timezone
from importlib import resources

import plotly.offline

from .. import __version__

_HTML_DIR = resources.files(__package__)


def _read(name):
    return (_HTML_DIR / name).read_text(encoding="utf-8")


def _json_for_script(obj):
    """JSON safe inside a <script> element: every "<" is escaped, so neither
    "</script>" nor "<!--" can occur."""
    return json.dumps(obj, separators=(",", ":")).replace("<", "\\u003c")


def render(title, report_data, payloads):
    """report_data: JSON-serialisable dict read by report.js as REPORT.
    payloads: comparison key -> base64 payload string."""
    report_data = {
        **report_data,
        "version": __version__,
        "generated": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
    }
    data_json = _json_for_script(report_data)
    payload_tags = "\n".join(
        f'<script type="application/octet-stream" id="payload-{html.escape(key)}">'
        f"{value}</script>"
        for key, value in payloads.items()
    )
    replacements = {
        "<!--RR:VERSION-->": __version__,
        "<!--RR:TITLE-->": html.escape(title),
        "<!--RR:TABULATOR_CSS-->": _read("vendor/tabulator_simple.min.css"),
        "<!--RR:CSS-->": _read("report.css"),
        "<!--RR:DATA-->": data_json,
        "<!--RR:PAYLOADS-->": payload_tags,
        "<!--RR:PLOTLY_JS-->": plotly.offline.get_plotlyjs(),
        "<!--RR:TABULATOR_JS-->": _read("vendor/tabulator.min.js"),
        "<!--RR:JS-->": _read("report.js"),
    }
    # One pass, so inserted text is never scanned for markers again.
    return re.sub(
        r"<!--RR:[A-Z_]+-->", lambda m: replacements[m.group(0)], _read("report.html")
    )
