"""Open a fixture report in headless Chrome and drive every view.

Needs Playwright plus either its own Chromium (`playwright install chromium`)
or Google Chrome. Skipped when neither is available.
"""

import shutil

import pytest

from rnaseq_report.cli import main

playwright_api = pytest.importorskip("playwright.sync_api")

pytestmark = pytest.mark.browser


def _launch(p):
    try:
        return p.chromium.launch()
    except Exception:
        if shutil.which("google-chrome"):
            return p.chromium.launch(channel="chrome")
        pytest.skip("no Chromium or Chrome for Playwright")


@pytest.fixture(scope="module")
def report_path(tmp_path_factory, request):
    from conftest import fixture

    out = tmp_path_factory.mktemp("browser") / "report.html"
    star = [fixture("star_deseq2", f"{t}_vs_WT.csv") for t in ("KO", "OE")]
    salmon = [fixture("salmon_transcript", f"{t}_vs_WT.csv") for t in ("KO", "OE")]
    te = [fixture("te", f"{t}_vs_WT_te.csv") for t in ("KO", "OE")]
    viral = [fixture("star_deseq2_viral", f"{t}_vs_WT.csv") for t in ("KO", "OE")]
    viral_vst = fixture("star_deseq2_viral", "vst.csv.gz")
    main(
        ["build", "--samples", fixture("samples.csv"), "--species", "hg38",
         "--lfc", "0.5",
         "--results", "genes", "Genes", *star,
         "--results", "transcripts", "Transcripts", *salmon,
         "--results", "te", "TEs", *te,
         "--results", "infected", "Infected", *viral,
         "--split", "infected", "class",
         "--vst", "all", "All features", viral_vst,
         "--vst", "host", "Host genes", viral_vst,
         "--vst-filter", "host", "^ENS",
         "--mapping-rates", fixture("mapping_rates.csv"),
         "--string", fixture("stringdb", "genes", "KO_vs_WT", "up", "meta.json"),
         "--output", str(out)]
    )  # fmt: skip
    return out


def test_report_in_browser(report_path):
    errors = []
    with playwright_api.sync_playwright() as p:
        browser = _launch(p)
        page = browser.new_page(viewport={"width": 1400, "height": 900})
        page.on("pageerror", lambda e: errors.append(f"pageerror: {e}"))
        page.on(
            "console",
            lambda m: (
                errors.append(f"console: {m.text}") if m.type == "error" else None
            ),
        )
        page.goto(report_path.as_uri())
        page.wait_for_function("window.__rnaseqReportReady === true")

        tabs = page.locator("#tool-tabs .tool-tab")
        assert tabs.all_inner_texts() == [
            "Genes",
            "Transcripts",
            "TEs",
            "Infected: hg38",
            "Infected: Human betaherpesvirus 5",
            "Samples",
        ]

        for t in range(tabs.count()):
            tabs.nth(t).click()
            panel = page.locator(".tool-panel.active")
            if tabs.nth(t).inner_text() == "Samples":
                page.wait_for_selector(
                    ".tool-panel.active .samples-grid .js-plotly-plot"
                )
                # mapping rates, PCA and sample distances
                assert panel.locator(".samples-grid .js-plotly-plot").count() == 3
                data = panel.locator(".samples-bar select").first
                assert data.locator("option").all_inner_texts() == [
                    "All features",
                    "Host genes",
                ]
                data.select_option(index=1)
                page.wait_for_function(
                    "document.querySelector('.tool-panel.active .samples-note')"
                    ".textContent.includes('400 rows')"
                )
                continue
            select = panel.locator(".comparison-bar select")
            for value in select.locator("option").evaluate_all(
                "os => os.map(o => o.value)"
            ):
                select.select_option(value)
                entry = page.locator(f"#entry-{value}")
                entry.locator(".js-plotly-plot").first.wait_for()
                subtabs = entry.locator(".direction-tab")
                for s in range(subtabs.count()):
                    subtabs.nth(s).click()
                    page.wait_for_timeout(150)
                subtabs.first.click()

        # Genes tab, first comparison: search, then click a point
        tabs.nth(0).click()
        page.locator(".tool-panel.active .comparison-bar select").select_option(index=0)
        page.fill("#search-input", "TP53, NOTAGENE")
        page.press("#search-input", "Enter")
        page.wait_for_function(
            "document.getElementById('status').textContent.includes('TP53')"
        )
        status = page.inner_text("#status")
        assert "Labelled: TP53" in status and "NOTAGENE" in status

        entry = page.locator(".tool-panel.active .entry-panel.active")
        entry.locator(".direction-tab").first.click()
        # TP53 has padj = 0: it is drawn just above the largest real
        # -log10(padj) (~29 in the fixture), not at -log10(1e-300) = 300.
        volcano = page.evaluate(
            """() => {
              const gd = document.querySelector(
                '.tool-panel.active .entry-panel.active .js-plotly-plot');
              return {
                top: gd._fullLayout.yaxis.range[1],
                note: gd.layout.annotations.some(a => a.text.includes('padj = 0')),
              };
            }"""
        )
        assert volcano["note"] and 29 < volcano["top"] < 40
        page.evaluate(
            """() => {
              const gd = document.querySelector(
                '.tool-panel.active .entry-panel.active .js-plotly-plot');
              const last = gd.data.length - 1;
              gd.emit('plotly_click', {points: [{curveNumber: last, pointNumber: 0}]});
            }"""
        )
        entry.locator(".counts-plot").wait_for(state="visible")
        page.click("#clear-btn")
        browser.close()

    assert errors == []


def test_samples_tab_with_mapping_rates_only(tmp_path):
    from conftest import fixture

    out = tmp_path / "report.html"
    star = [fixture("star_deseq2", f"{t}_vs_WT.csv") for t in ("KO", "OE")]
    main(
        ["build", "--samples", fixture("samples.csv"),
         "--results", "genes", "Genes", *star,
         "--mapping-rates", fixture("mapping_rates.csv"), "--output", str(out)]
    )  # fmt: skip
    errors = []
    with playwright_api.sync_playwright() as p:
        browser = _launch(p)
        page = browser.new_page()
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto(out.as_uri())
        page.wait_for_function("window.__rnaseqReportReady === true")
        page.locator("#tool-tabs .tool-tab", has_text="Samples").click()
        plot = page.locator(".tool-panel.active .js-plotly-plot")
        plot.wait_for()
        assert plot.count() == 1
        bars = page.evaluate(
            "() => document.querySelector('.tool-panel.active .js-plotly-plot')"
            ".data.map(t => t.x.length)"
        )
        assert bars == [3, 3, 3]  # WT, KO, OE; "Undetermined" is not in the sheet
        browser.close()
    assert errors == []
