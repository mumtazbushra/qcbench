"""Command line interface:  python -m qcbench <command>"""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

from . import __version__
from .core import (limits_from_calibration, limits_from_replicates, read_calibration, read_recovery, read_replicates,
                   summarise_recovery)


def _f(x: float, digits: int = 3) -> str:
    return "n/a" if x != x else f"{x:.{digits}g}"


def lod_markdown(rep, cal) -> str:
    out = ["# Detection and quantification limits", ""]
    if rep:
        out += ["## From replicates of a blank or low-level sample", "",
                "Values in the unit of the input. LOD = 3 s; LOQ = 10 s; MDL = t(0.99, n-1) s.", "",
                "| Analyte | n | Mean | s | LOD (3 s) | LOQ (10 s) | MDL (t s) | t |", "|---|---|---|---|---|---|---|---|"]
        out += [f"| {r.analyte} | {r.n} | {_f(r.mean)} | {_f(r.sd)} | {_f(r.lod_3s)} | {_f(r.loq_10s)} | {_f(r.mdl_t99)} | {r.t99:.3f} |" for r in rep]
        out.append("")
    if cal:
        out += ["## From a linear calibration", "",
                "LOD = 3.3 s / slope; LOQ = 10 s / slope, where s is the residual standard deviation of the regression.", "",
                "| Analyte | Points | Slope | Intercept | r squared | Residual s | LOD | LOQ |", "|---|---|---|---|---|---|---|---|"]
        out += [f"| {c.analyte} | {c.n} | {_f(c.slope, 4)} | {_f(c.intercept, 4)} | {c.r_squared:.4f} | {_f(c.residual_sd)} | {_f(c.lod)} | {_f(c.loq)} |" for c in cal]
        out.append("")
    notes = [(x.analyte, n) for x in list(rep) + list(cal) for n in x.notes]
    if notes:
        out += ["## Notes", ""] + [f"- {a}: {n}." for a, n in notes] + [""]
    return "\n".join(out)


def recovery_markdown(summaries) -> str:
    out = ["# Recovery", "",
           "Spike recovery = (measured - background) / amount added. Reference-material recovery = measured / certified value. "
           "All values in percent. The bias is significant when the 95% confidence interval of the mean recovery does not include 100.", "",
           "| Analyte | Kind | n | Mean % | s | RSD % | Range | 95% CI of mean | Bias | Significant | Outside window |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for s in summaries:
        ci = "n/a" if s.ci_low != s.ci_low else f"{s.ci_low:.1f} to {s.ci_high:.1f}"
        outside = f"{len(s.outside)} of {s.n}" + (f" ({', '.join(s.outside)})" if s.outside else "")
        out.append(f"| {s.analyte} | {s.kind} | {s.n} | {s.mean:.1f} | {_f(s.sd)} | {_f(s.rsd)} | {s.low:.1f} to {s.high:.1f} | {ci} | "
                   f"{s.bias:+.1f} | {'yes' if s.bias_significant else 'no'} | {outside} |")
    w = summaries[0].window if summaries else (80.0, 120.0)
    out += ["", f"Acceptance window: {w[0]:g}% to {w[1]:g}%."]
    notes = [(f"{s.analyte} ({s.kind})", n) for s in summaries for n in s.notes]
    if notes:
        out += ["", "## Notes", ""] + [f"- {a}: {n}." for a, n in notes]
    return "\n".join(out) + "\n"


def synth(kind: str, seed: int) -> str:
    """SYNTHETIC example files. Not real measurements."""
    rng = random.Random(seed)
    head = f"# SYNTHETIC data made by `qcbench synth {kind}`. Not real measurements."
    if kind == "replicates":
        lines = [head, "analyte,value"]
        for analyte, sd in (("Pb", 0.35), ("Cd", 0.12), ("As", 0.50)):
            lines += [f"{analyte},{rng.gauss(0.2, sd):.3f}" for _ in range(10)]
    elif kind == "calibration":
        lines = [head, "analyte,concentration,signal"]
        for analyte, slope in (("Pb", 0.0125), ("Cd", 0.0410)):
            for c in (0, 2, 5, 10, 20, 40):
                lines.append(f"{analyte},{c},{max(0.0, 0.002 + slope * c + rng.gauss(0, 0.004)):.4f}")
    elif kind == "recovery":
        lines = [head, "analyte,kind,sample_id,measured,expected,background"]
        for analyte, bias in (("Pb", 0.97), ("Cd", 1.02), ("As", 0.82)):
            for i in range(1, 9):
                bg = round(rng.uniform(1.0, 6.0), 2)
                lines.append(f"{analyte},spike,SPK-{analyte}-{i:02d},{bg + 10.0 * bias * rng.gauss(1.0, 0.06):.2f},10,{bg}")
            for i in range(1, 5):
                lines.append(f"{analyte},crm,CRM-{analyte}-{i:02d},{25.0 * bias * rng.gauss(1.0, 0.04):.2f},25,")
    else:
        raise ValueError("kind must be replicates, calibration or recovery")
    return "\n".join(lines) + "\n"


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="qcbench", description="Detection limits and recovery checks for an analytical batch.")
    p.add_argument("--version", action="version", version=f"qcbench {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    lod = sub.add_parser("lod", help="detection and quantification limits from replicates and/or a calibration")
    lod.add_argument("--replicates", help="CSV: analyte, value (replicate results of a blank or low-level sample)")
    lod.add_argument("--calibration", help="CSV: analyte, concentration, signal")
    rec = sub.add_parser("recovery", help="spike and reference-material recovery against an acceptance window")
    rec.add_argument("csv", help="CSV: analyte, kind, sample_id, measured, expected, background")
    rec.add_argument("--low", type=float, default=80.0, help="lower acceptance limit in percent (default 80)")
    rec.add_argument("--high", type=float, default=120.0, help="upper acceptance limit in percent (default 120)")
    for c in (lod, rec):
        c.add_argument("--out", help="write the Markdown report to this file")
        c.add_argument("--json", dest="json_out", help="write the result as JSON to this file")
    s = sub.add_parser("synth", help="write a SYNTHETIC example file (not real measurements)")
    s.add_argument("kind", choices=("replicates", "calibration", "recovery"))
    s.add_argument("out")
    s.add_argument("--seed", type=int, default=1)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "synth":
            Path(args.out).write_text(synth(args.kind, args.seed), encoding="utf-8")
            print(f"wrote SYNTHETIC {args.kind} data to {args.out}")
            return 0
        if args.command == "lod":
            if not (args.replicates or args.calibration):
                raise ValueError("give --replicates, --calibration, or both")
            rep = [limits_from_replicates(v, a) for a, v in sorted(read_replicates(args.replicates).items())] if args.replicates else []
            cal = [limits_from_calibration(x, y, a) for a, (x, y) in sorted(read_calibration(args.calibration).items())] if args.calibration else []
            md, payload = lod_markdown(rep, cal), {"replicates": [r.as_dict() for r in rep], "calibration": [c.as_dict() for c in cal]}
        else:
            groups = read_recovery(args.csv)
            summaries = [summarise_recovery(groups[k], k[0], k[1], args.low, args.high) for k in sorted(groups)]
            md, payload = recovery_markdown(summaries), [s.as_dict() for s in summaries]
        if args.out:
            Path(args.out).write_text(md, encoding="utf-8")
        else:
            sys.stdout.write(md)
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(payload, indent=2), encoding="utf-8")
    except (ValueError, OSError, ArithmeticError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
