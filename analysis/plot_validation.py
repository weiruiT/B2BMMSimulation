#!/usr/bin/env python3
"""Draw collection and conditional first-arrival distributions from a validation run."""
import argparse
from array import array
import csv
import math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import resolve_existing

import ROOT


def read_events(run, side):
    path = run / "csv" / f"validation_{side}.csv"
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or any(row["side"] != side for row in rows):
        raise ValueError(f"{path}: no events or wrong side")
    counts = [int(row["n_collected"]) for row in rows]
    times = [float(row["t_first_ns"]) for count, row in zip(counts, rows) if count > 0]
    if any(count < 0 for count in counts) or not all(math.isfinite(time) for time in times):
        raise ValueError(f"{path}: invalid collection count or first-arrival time")
    return counts, times


def count_bins(values, bins=24):
    maximum = max(values, default=1)
    upper_decade = max(1, math.ceil(math.log10(maximum + 0.5)))
    return [10 ** (upper_decade * i / bins) for i in range(bins + 1)]


def time_bins(values, bins=64):
    low, high = (min(values), max(values)) if values else (0, 1)
    margin = max(0.05 * (high - low), 0.05)
    low = max(0, low - margin)
    high += margin
    return [low + (high - low) * i / bins for i in range(bins + 1)]


def draw_panel(canvas, limits, key, edges, values, labels, x_label, logarithmic=False):
    canvas.cd()
    pad = ROOT.TPad(key, key, *limits)
    pad.SetLeftMargin(0.13)
    pad.SetRightMargin(0.05)
    pad.SetTopMargin(0.06)
    pad.SetBottomMargin(0.17)
    pad.SetGridy()
    pad.SetTicks(1, 1)
    pad.SetLogx(logarithmic)
    pad.Draw()
    pad.cd()

    colors = [ROOT.TColor.GetColor("#24659d"), ROOT.TColor.GetColor("#bc5a22")]
    series = []
    for side, items, color in zip(("A", "B"), values, colors):
        hist = ROOT.TH1D(f"{key}_{side}", f";{x_label};Events per bin", len(edges) - 1, array("d", edges))
        hist.SetDirectory(0)
        hist.SetStats(False)
        hist.SetLineColor(color)
        hist.SetLineWidth(3)
        if side == "B":
            hist.SetLineStyle(ROOT.kDashed)
        for value in items:
            hist.Fill(value)
        series.append(hist)

    first, second = series
    first.SetMinimum(0)
    first.SetMaximum(max(1.0, 1.40 * max(hist.GetMaximum() for hist in series)))
    for axis in (first.GetXaxis(), first.GetYaxis()):
        axis.SetTitleSize(0.051)
        axis.SetLabelSize(0.043)
        axis.CenterTitle()
    first.GetXaxis().SetTitleOffset(1.25)
    first.GetYaxis().SetTitleOffset(1.12)
    first.GetYaxis().SetNdivisions(506)
    first.Draw("HIST")
    second.Draw("HIST SAME")
    legend = ROOT.TLegend(0.56, 0.76, 0.93, 0.92)
    legend.SetTextFont(42)
    legend.SetTextSize(0.037)
    legend.SetBorderSize(0)
    legend.SetFillColor(ROOT.kWhite)
    legend.SetFillStyle(1001)
    for hist, label in zip(series, labels):
        legend.AddEntry(hist, label, "l")
    legend.Draw()
    return pad, series, legend


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=resolve_existing)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    counts_a, times_a = read_events(args.run, "A")
    counts_b, times_b = read_events(args.run, "B")
    positive = [[count for count in counts if count > 0] for counts in (counts_a, counts_b)]
    zeros = [f"{s}   {c.count(0)}/{len(c)} with zero" for s, c in zip(("A", "B"), (counts_a, counts_b))]
    timed = [f"{s}   {len(t)}/{len(c)} with collection"
             for s, t, c in zip(("A", "B"), (times_a, times_b), (counts_a, counts_b))]

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetGridColor(ROOT.kGray - 9)
    ROOT.gStyle.SetGridStyle(3)
    canvas = ROOT.TCanvas("validation_distributions", "", 1480, 610)
    canvas.SetFillColor(ROOT.kWhite)

    charge_panel = draw_panel(canvas, (0.015, 0.04, 0.505, 0.87), "collection",
                             count_bins(positive[0] + positive[1]), positive, zeros,
                             "Electrons collected per injection (positive counts)", logarithmic=True)
    timing_panel = draw_panel(canvas, (0.505, 0.04, 0.995, 0.87), "arrival",
                             time_bins(times_a + times_b), (times_a, times_b), timed,
                             "First arrival at anode (ns)")
    canvas.cd()
    heading = ROOT.TLatex()
    heading.SetNDC()
    heading.SetTextFont(62)
    heading.SetTextSize(0.040)
    heading.DrawLatex(0.078, 0.925, "B2B Micromegas single-electron validation")
    canvas.Modified()
    canvas.Update()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    canvas.SaveAs(str(args.output))
    if not args.output.is_file() or args.output.stat().st_size == 0:
        raise RuntimeError(f"Cannot write plot: {args.output}")


if __name__ == "__main__":
    main()

