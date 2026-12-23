"""Six ROOT/PNG/SVG figures for the collection-only electronics study."""

import math

import numpy as np
import ROOT

from physics_visualization import Book, COLORS, graphs, overlay


def draw_curves(book, title, x_label, y_label, series, keep, legend_right=True):
    multigraph = ROOT.TMultiGraph()
    multigraph.SetName(book.name("curves"))
    multigraph.SetTitle(f"{title};{x_label};{y_label}")
    left, right = (.59, .88) if legend_right else (.16, .46)
    legend = ROOT.TLegend(left, .70, right, .89)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    for i, (label, x, y, style) in enumerate(series):
        if len(x) == 0:
            continue
        g = ROOT.TGraph(len(x), np.ascontiguousarray(x, dtype="d"), np.ascontiguousarray(y, dtype="d"))
        g.SetName(book.name("curve"))
        g.SetLineColor(COLORS[i % len(COLORS)])
        g.SetLineWidth(2)
        g.SetMarkerColor(COLORS[i % len(COLORS)])
        g.SetMarkerStyle(20 + i % 5)
        g.SetMarkerSize(.95)
        multigraph.Add(g, style)
        legend.AddEntry(g, label, style.lower())
        keep.append(g)
    if multigraph.GetListOfGraphs():
        multigraph.Draw("A")
        legend.Draw()
        keep.extend([multigraph, legend])
    else:
        message = ROOT.TLatex(.2, .5, "No common valid observations")
        message.SetNDC()
        message.Draw()
        keep.append(message)


def make_figures(output, time, responses, metadata, records, examples, summary):
    event, display_tau = metadata["representative_event"], metadata["display_tau_ns"]
    cohort = [r for r in records if r["tau_ns"] == display_tau and r["phase_index"] == 0
              and r["common_complete"]]
    scopes = {"actual_A": "A-only", "actual_B": "B-only", "AB_joint": "AB joint"}
    count = len(metadata["common_complete_event_ids"])
    particle = metadata["incident_particle"]
    book = Book(output, f"{metadata['collection_model']} | {metadata['electronics_model']} | "
                f"{particle['particle']} {particle['momentum_eV_c'] / 1e6:g} MeV/c")
    try:
        canvas = book.canvas("crrc_response", 1, 1)
        keep = []
        book.pad(canvas, 1)
        lag = np.linspace(0, max(responses) * 6, 1201)
        series = [(f"Peak at {tau:g} ns", lag, fn(lag), "L") for tau, fn in responses.items()]
        draw_curves(book, "Unit peak impulse response", "Delay after impulse (ns)", "Normalized response", series, keep)
        book.finish(canvas, keep, "Charge gain 1 normalized unit/fC; response set by the model.")

        canvas = book.canvas("ab_waveform_superposition", 1, 1)
        keep = []
        book.pad(canvas, 1)
        joint_example = examples["AB_joint"]
        pulse_bins = np.flatnonzero(joint_example["charge_fC"])
        visible = np.full(len(time), True)
        if len(pulse_bins):
            lo, hi = time[pulse_bins[[0, -1]]]
            visible = (time >= lo - 20) & (time <= hi + 4 * display_tau)
        series = [(label, time[visible], examples[scope]["response_norm"][visible], "L")
                  for scope, label in (("AB_A", "A with AB powered"), ("AB_B", "B with AB powered"),
                                       ("AB_joint", "AB joint"))]
        draw_curves(book, f"Event {event}: contributions and joint waveform", "HEED event time (ns)",
                    "Normalized amplitude", series, keep)
        book.finish(canvas, keep, f"Peak delay {display_tau:g} ns; joint amplitude is the linear sum at each grid time.")

        canvas = book.canvas("ideal_sampling", 1, 1)
        keep = []
        book.pad(canvas, 1)
        example = examples["AB_joint"]
        row = next(r for r in cohort if r["event"] == event and r["scope"] == "AB_joint")
        ticks = example["sample_time_ns"]
        fit_time = row["fit_t0_ns"]
        mask = (time >= ticks[0]) & (time <= ticks[-1])
        series = [("Continuous grid", time[mask], example["response_norm"][mask], "L"),
                  ("Sampled pulse", ticks, example["sample_norm"], "P")]
        if math.isfinite(fit_time):
            fitted = row["fit_pedestal_norm"] + metadata["polarity"] * row["fit_amplitude_norm"] * (
                responses[display_tau](time[mask] - fit_time))
            series.append(("Fitted template", time[mask], fitted, "L"))
        draw_curves(book, f"Event {event}: ideal sampled AB waveform", "HEED event time (ns)",
                    "Normalized amplitude", series, keep)
        title = (f"Sample period {metadata['sampling']['period_ns']:g} ns; phase {row['phase_ns']:.3g} ns; "
                 f"CFD {row['cfd_ns']:.3f} ns; template onset {fit_time:.3f} ns.")
        book.finish(canvas, keep, title)

        canvas = book.canvas("single_and_joint_timing", 2, 1)
        keep = []
        for pad, (field, name) in enumerate((("cfd_ns", "Continuous CFD"), ("fit_t0_ns", "Sampled template onset")), 1):
            book.pad(canvas, pad)
            series = {label: [r[field] for r in cohort if r["scope"] == scope] for scope, label in scopes.items()}
            values = [v for seq in series.values() for v in seq if math.isfinite(v)]
            lo, hi = (min(values), max(values)) if values else (0.0, 1.0)
            margin = max(.05, .03 * (hi - lo))
            overlay(book, name, "HEED event time (ns)", series, keep, range_=(lo - margin, hi + margin))
        book.finish(canvas, keep, f"{count} common complete events; finite times per estimator; "
                    f"peak delay {display_tau:g} ns, phase index 0.")

        canvas = book.canvas("intrinsic_electronics_correlations", 2, 2)
        keep = []
        joint = [r for r in cohort if r["scope"] == "AB_joint"]
        for pad, (x_key, y_key, x_label, y_label) in enumerate((
            ("first_anode_ns", "cfd_ns", "Joint first electron", "CFD"),
            ("charge_centroid_ns", "cfd_ns", "Joint charge centroid", "CFD"),
            ("first_anode_avg_ns", "fit_t0_ns", "A/B mean first arrival", "Template onset"),
            ("charge_centroid_ns", "fit_t0_ns", "Joint charge centroid", "Template onset"),
        ), 1):
            book.pad(canvas, pad)
            points = [(r[x_key], r[y_key]) for r in joint if all(map(math.isfinite, (r[x_key], r[y_key])))]
            x, y = np.array(points).T if points else ([], [])
            corr = np.corrcoef(x, y)[0, 1] if len(x) > 1 and np.ptp(x) and np.ptp(y) else math.nan
            label = f"AB (n={len(x)}, r={corr:.3f})" if math.isfinite(corr) else f"AB (n={len(x)})"
            draw_curves(book, f"{y_label} vs {x_label}", x_label + " (ns)", y_label + " (ns)",
                        [(label, x, y, "P")], keep, legend_right=False)
        book.finish(canvas, keep, "Pairwise finite times on the same common complete cohort; Pearson r.")

        canvas = book.canvas("shaping_time_comparison", 2, 2)
        keep = []
        for pad, (field, method, efficiency) in enumerate((
            ("cfd_ns", "Continuous CFD", False), ("fit_t0_ns", "Sampled template onset", False),
            ("cfd", "Continuous CFD", True), ("template_fit", "Sampled template onset", True),
        ), 1):
            book.pad(canvas, pad)
            series = {}
            for scope, label in scopes.items():
                points = []
                for tau in responses:
                    group = summary[str(tau)]["0"][scope]
                    if efficiency:
                        stat = group["common_efficiency"][field]
                        y, bounds = stat["estimate"], stat["wilson95"]
                    else:
                        stat = group["common_all_times_valid_all_scopes_and_tau"][field]
                        y = stat["sample_std"]
                        bounds = stat["bootstrap95"]["sample_std"] if stat["bootstrap95"] else None
                    if y is not None:
                        points.append((tau, y, max(0.0, y - bounds[0]), max(0.0, bounds[1] - y))
                                      if bounds is not None else (tau, y))
                series[label] = points
            graphs(book, method, "Shaper peak delay (ns)", "Success fraction" if efficiency else "Sample std (ns)",
                   series, keep)
        book.finish(canvas, keep, "Phase index 0: sample std on shared valid IDs across the scan (bootstrap 95%); "
                    "success on all common complete events (Wilson 95%).")
    finally:
        book.close({"common_events": count, "representative_event": event, "display_tau_ns": display_tau,
                    "collection_model": metadata["collection_model"], "electronics_model": metadata["electronics_model"]})

    f = ROOT.TFile.Open(str(output / "figures.root"), "READ")
    try:
        for item in book.plots:
            name = item["name"]
            canvas = f.Get(name)
            if not canvas or not canvas.InheritsFrom("TCanvas"):
                raise RuntimeError(f"Missing ROOT figure {name}")
            for extension in ("png", "svg"):
                if not (output / f"{name}.{extension}").stat().st_size:
                    raise RuntimeError(f"Empty {extension} figure {name}")
        if len(book.plots) != 6:
            raise RuntimeError("Expected six figure groups")
    finally:
        f.Close()
