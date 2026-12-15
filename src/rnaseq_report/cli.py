"""Command-line interface: `rnaseq-report build` and `rnaseq-report string-db`."""

import argparse
import logging
import sys

from . import __version__
from . import io, report, string_db


def _logging(path):
    handlers = [logging.FileHandler(path)] if path else [logging.StreamHandler()]
    logging.basicConfig(
        format="%(levelname)s:%(asctime)s:%(message)s",
        level=logging.INFO,
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=handlers,
        force=True,
    )


def _build_parser():
    parser = argparse.ArgumentParser(
        prog="rnaseq-report",
        description="Interactive HTML report for DESeq2 results.",
    )
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    b = sub.add_parser(
        "build",
        help="build the HTML report",
        description="Build one self-contained HTML report.",
    )
    b.add_argument("--samples", required=True, help="the workflow's samples.csv")
    b.add_argument(
        "--results",
        nargs="+",
        action="append",
        required=True,
        metavar="SET_ID LABEL CSV",
        help="a result set: an id, a tab label, then its DESeq2 CSVs (one per "
        "comparison); repeat for more sets",
    )
    b.add_argument(
        "--split",
        nargs=2,
        action="append",
        default=[],
        metavar=("SET_ID", "COLUMN"),
        help="show each value of COLUMN (e.g. class: host vs viral genome) as its "
        "own tab; repeatable",
    )
    b.add_argument(
        "--vst",
        nargs=3,
        action="append",
        default=[],
        metavar=("ID", "LABEL", "PATH"),
        help="a VST matrix for the sample QC tab; repeatable",
    )
    b.add_argument(
        "--vst-filter",
        nargs=2,
        action="append",
        default=[],
        metavar=("ID", "REGEX"),
        help="use only the rows of VST matrix ID whose feature id matches REGEX "
        "(e.g. '^ENS' for host genes); repeatable",
    )
    b.add_argument(
        "--string",
        nargs="+",
        action="append",
        default=[],
        metavar="META_JSON",
        help="meta.json files written by `rnaseq-report string-db`",
    )
    b.add_argument(
        "--mapping-rates",
        metavar="CSV",
        help="the workflow's mapping_rates.csv (columns sample, mapping_rate in %%), "
        "plotted in the Samples tab",
    )
    b.add_argument("--species", help="human, mouse or a genome build (hg38, mm39...)")
    b.add_argument("--fdr", type=float, default=0.05, help="padj cut-off")
    b.add_argument("--lfc", type=float, default=0.0, help="|log2FC| cut-off")
    b.add_argument("--title", default="RNA-seq results", help="report title")
    b.add_argument("--output", required=True, help="HTML file to write")
    b.add_argument("--log", help="log file (default: stderr)")

    s = sub.add_parser(
        "string-db",
        help="STRING-db enrichment and network for one comparison",
        description="Query STRING-db for the up- or down-regulated genes of "
        "one DESeq2 comparison.",
    )
    s.add_argument("--results", required=True, help="DESeq2 CSV")
    s.add_argument("--direction", required=True, choices=["up", "down"])
    s.add_argument("--species", required=True)
    s.add_argument("--fdr", type=float, default=0.05)
    s.add_argument("--lfc", type=float, default=0.0)
    s.add_argument(
        "--top-genes", type=int, default=100, help="genes in the network image"
    )
    s.add_argument(
        "--background",
        choices=["tested", "genome"],
        default="tested",
        help="enrichment background: genes DESeq2 tested (default) or the genome",
    )
    s.add_argument("--enrichment-fdr", type=float, default=0.05)
    s.add_argument("--set", default="genes", help="result set id it belongs to")
    s.add_argument(
        "--filter",
        action="append",
        default=[],
        metavar="COLUMN=VALUE",
        help="use only rows where COLUMN equals VALUE (e.g. class=hg38 for host "
        "genes); repeatable",
    )
    s.add_argument("--outdir", required=True)
    s.add_argument("--log", help="log file (default: stderr)")
    return parser


def main(argv=None):
    parser = _build_parser()
    args = parser.parse_args(argv)
    _logging(args.log)

    if args.command == "build":
        result_sets = []
        for values in args.results:
            if len(values) < 3:
                parser.error("--results needs SET_ID LABEL and at least one CSV")
            result_sets.append(
                report.ResultSet(id=values[0], label=values[1], results=values[2:])
            )
        by_id = {rs.id: rs for rs in result_sets}
        for set_id, column in args.split:
            if set_id not in by_id:
                parser.error(f"--split names unknown result set {set_id!r}")
            by_id[set_id].split = column
        vst_sets = [report.VstSet(*v) for v in args.vst]
        vst_by_id = {vs.id: vs for vs in vst_sets}
        for vst_id, pattern in args.vst_filter:
            if vst_id not in vst_by_id:
                parser.error(f"--vst-filter names unknown VST matrix {vst_id!r}")
            vst_by_id[vst_id].id_pattern = pattern
        spec = report.ReportInput(
            samples=args.samples,
            result_sets=result_sets,
            vst_sets=vst_sets,
            string_metas=[p for group in args.string for p in group],
            species=args.species,
            fdr=args.fdr,
            lfc=args.lfc,
            title=args.title,
            mapping_rates=args.mapping_rates,
        )
        report.build(spec, args.output)
    elif args.command == "string-db":
        try:
            filters = [io.parse_filter(f) for f in args.filter]
        except ValueError as e:
            parser.error(str(e))
        string_db.run(
            results=args.results,
            direction=args.direction,
            species=args.species,
            fdr=args.fdr,
            lfc=args.lfc,
            outdir=args.outdir,
            top_genes=args.top_genes,
            set_id=args.set,
            background=args.background,
            enrichment_fdr=args.enrichment_fdr,
            filters=filters,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
