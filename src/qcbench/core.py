"""Detection limits and recovery checks for an analytical batch.

See docs/method.md for the definitions and the sources of each convention.
"""
from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Sequence

from .dist import t_ppf


def _rows(path: str, need: Sequence[str]) -> List[dict]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(line for line in fh if not line.lstrip().startswith("#"))
        have = {f.strip() for f in (reader.fieldnames or [])}
        if not set(need) <= have:
            raise ValueError("the file needs the columns: " + ", ".join(need))
        rows = []
        for n, rec in enumerate(reader, start=2):
            rec = {k.strip(): (v or "").strip() for k, v in rec.items() if k}
            if any(rec.values()):
                rec["_row"] = n
                rows.append(rec)
    if not rows:
        raise ValueError("the file has no data rows")
    return rows


def _num(rec: dict, key: str, allow_blank: bool = False) -> float:
    text = rec.get(key, "")
    if text == "" and allow_blank:
        return 0.0
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"row {rec['_row']}: {key} is not a number: {text!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"row {rec['_row']}: {key} is not finite")
    return value


def _mean(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs)


def _sd(xs: Sequence[float]) -> float:
    m = _mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


# --------------------------------------------------------------------------- detection limits
@dataclass
class ReplicateLimits:
    """Limits from replicate results of a blank or a low-level sample, in concentration units."""
    analyte: str
    n: int
    mean: float
    sd: float
    lod_3s: float          # 3 * s
    loq_10s: float         # 10 * s
    mdl_t99: float         # t(0.99, n-1) * s
    t99: float
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def limits_from_replicates(values: Sequence[float], analyte: str = "") -> ReplicateLimits:
    n = len(values)
    if n < 2:
        raise ValueError(f"{analyte or 'analyte'}: at least two replicates are needed")
    s = _sd(values)
    t = t_ppf(0.99, n - 1)
    notes = []
    if n < 7:
        notes.append(f"{n} replicates; seven or more are customary for a detection limit")
    if s == 0:
        notes.append("all replicates are equal; the limits are zero and not meaningful")
    return ReplicateLimits(analyte, n, _mean(values), s, 3.0 * s, 10.0 * s, t * s, t, notes)


@dataclass
class CalibrationLimits:
    """Limits from a linear calibration: 3.3 and 10 times the residual standard deviation over the slope."""
    analyte: str
    n: int
    slope: float
    intercept: float
    r_squared: float
    residual_sd: float
    lod: float
    loq: float
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def limits_from_calibration(conc: Sequence[float], signal: Sequence[float], analyte: str = "") -> CalibrationLimits:
    n = len(conc)
    if n != len(signal):
        raise ValueError("concentration and signal must have the same length")
    if n < 3:
        raise ValueError(f"{analyte or 'analyte'}: at least three calibration points are needed")
    mx, my = _mean(conc), _mean(signal)
    sxx = sum((x - mx) ** 2 for x in conc)
    if sxx == 0:
        raise ValueError(f"{analyte or 'analyte'}: all concentrations are equal")
    sxy = sum((x - mx) * (y - my) for x, y in zip(conc, signal))
    slope = sxy / sxx
    intercept = my - slope * mx
    if slope == 0:
        raise ValueError(f"{analyte or 'analyte'}: the calibration slope is zero")
    sse = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(conc, signal))
    syy = sum((y - my) ** 2 for y in signal)
    s_res = math.sqrt(sse / (n - 2))
    r2 = 1.0 - sse / syy if syy > 0 else float("nan")
    notes = []
    if n < 5:
        notes.append(f"{n} calibration points; five or more are customary")
    if r2 == r2 and r2 < 0.995:
        notes.append(f"r squared is {r2:.4f}; check the linearity of the calibration")
    return CalibrationLimits(analyte, n, slope, intercept, r2, s_res, 3.3 * s_res / abs(slope), 10.0 * s_res / abs(slope), notes)


def read_replicates(path: str) -> Dict[str, List[float]]:
    out: Dict[str, List[float]] = {}
    for rec in _rows(path, ("analyte", "value")):
        out.setdefault(rec["analyte"], []).append(_num(rec, "value"))
    return out


def read_calibration(path: str) -> Dict[str, tuple]:
    out: Dict[str, tuple] = {}
    for rec in _rows(path, ("analyte", "concentration", "signal")):
        xs, ys = out.setdefault(rec["analyte"], ([], []))
        xs.append(_num(rec, "concentration"))
        ys.append(_num(rec, "signal"))
    return out


# --------------------------------------------------------------------------- recovery
@dataclass
class RecoveryItem:
    sample_id: str
    kind: str
    recovery: float        # percent
    within: bool


@dataclass
class RecoverySummary:
    analyte: str
    kind: str              # "spike" or "crm"
    n: int
    mean: float            # percent
    sd: float              # percentage points; nan when n == 1
    rsd: float             # percent of the mean
    low: float
    high: float
    ci_low: float          # 95% confidence interval of the mean recovery
    ci_high: float
    bias: float            # mean - 100, percentage points
    bias_significant: bool
    window: tuple
    outside: List[str]
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def recovery_percent(kind: str, measured: float, expected: float, background: float = 0.0) -> float:
    """Spike: (measured - background) / amount added. CRM: measured / certified value."""
    if expected <= 0:
        raise ValueError("the expected value must be positive")
    if kind == "spike":
        return 100.0 * (measured - background) / expected
    if kind == "crm":
        return 100.0 * measured / expected
    raise ValueError("kind must be 'spike' or 'crm'")


def read_recovery(path: str) -> Dict[tuple, List[tuple]]:
    """Rows: analyte, kind (spike or crm), sample_id, measured, expected, background (spikes only)."""
    out: Dict[tuple, List[tuple]] = {}
    for rec in _rows(path, ("analyte", "kind", "sample_id", "measured", "expected")):
        kind = rec["kind"].lower()
        if kind not in ("spike", "crm"):
            raise ValueError(f"row {rec['_row']}: kind must be 'spike' or 'crm'")
        try:
            value = recovery_percent(kind, _num(rec, "measured"), _num(rec, "expected"), _num(rec, "background", allow_blank=True))
        except ValueError as exc:
            if str(exc).startswith("row "):
                raise
            raise ValueError(f"row {rec['_row']}: {exc}") from None
        out.setdefault((rec["analyte"], kind), []).append((rec["sample_id"], value))
    return out


def summarise_recovery(items: Sequence[tuple], analyte: str, kind: str, low: float = 80.0, high: float = 120.0) -> RecoverySummary:
    if low >= high:
        raise ValueError("the lower acceptance limit must be below the upper limit")
    values = [v for _, v in items]
    n = len(values)
    mean = _mean(values)
    notes: List[str] = []
    if n > 1:
        sd = _sd(values)
        half = t_ppf(0.975, n - 1) * sd / math.sqrt(n)
        ci = (mean - half, mean + half)
        significant = not (ci[0] <= 100.0 <= ci[1])
        rsd = 100.0 * sd / mean if mean else float("nan")
    else:
        sd = rsd = float("nan")
        ci = (float("nan"), float("nan"))
        significant = False
        notes.append("one result only; no standard deviation or confidence interval")
    if 1 < n < 6:
        notes.append(f"{n} results; the confidence interval is wide")
    outside = [sid for sid, v in items if not low <= v <= high]
    return RecoverySummary(analyte, kind, n, mean, sd, rsd, min(values), max(values), ci[0], ci[1], mean - 100.0, significant, (low, high), outside, notes)
