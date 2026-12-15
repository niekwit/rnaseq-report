import json
import re

from rnaseq_report import __version__
from rnaseq_report.html.render import render


def report_data(page):
    match = re.search(
        r'<script type="application/json" id="report-data">(.*?)</script>', page, re.S
    )
    return json.loads(match.group(1))


def test_render_fills_every_marker():
    page = render("A <b>title</b>", {"title": "t", "sets": []}, {"k1": "QUJD"})
    assert "<!--RR:" not in page
    assert "<title>A &lt;b&gt;title&lt;/b&gt;</title>" in page
    assert f'content="rnaseq-report {__version__}"' in page
    assert '<script type="application/octet-stream" id="payload-k1">QUJD</script>' in (
        page
    )
    # plotly.js and Tabulator are inlined, so the report works offline
    assert "Plotly" in page and "Tabulator" in page
    assert "<script src=" not in page
    data = report_data(page)
    assert data["version"] == __version__ and data["generated"]


def test_render_escapes_script_end():
    evil = "</script><script>alert(1)</script><!--"
    page = render("t", {"title": evil}, {})
    assert evil not in page
    assert report_data(page)["title"] == evil
