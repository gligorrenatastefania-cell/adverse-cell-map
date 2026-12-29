"""Disproportionality measures on report-level FAERS data.

These are measures of how often a drug and an event are reported TOGETHER
compared with the rest of the database. They are screening signals, not risk
estimates and not evidence of causation: reporting is voluntary, incomplete and
driven by attention, and the denominator is other reports rather than treated
patients.
"""
import math
from collections import namedtuple

Disproportionality = namedtuple(
    "Disproportionality", "ror ror_low ror_high prr prr_low prr_high a b c d")

Z = 1.959963984540054          # 95 % normal quantile


def ror_prr(a, b, c, d, correction=0.5):
    """Reporting odds ratio and proportional reporting ratio with 95 % limits.

    The 2x2 table counts REPORTS, each once:
        a: reports with this drug and this event
        b: reports with this drug and some other event
        c: reports with this event and some other drug
        d: all remaining reports
    A continuity correction is applied when any cell is zero, which is the usual
    convention and is what makes the limits computable at all.
    """
    if min(a, b, c, d) == 0:
        a, b, c, d = a + correction, b + correction, c + correction, d + correction

    ror = (a / b) / (c / d)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    ror_low, ror_high = ror * math.exp(-Z * se), ror * math.exp(Z * se)

    prr = (a / (a + b)) / (c / (c + d))
    se_p = math.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
    prr_low, prr_high = prr * math.exp(-Z * se_p), prr * math.exp(Z * se_p)

    return Disproportionality(ror, ror_low, ror_high, prr, prr_low, prr_high,
                              a, b, c, d)


def is_signal(d, min_reports=3):
    """The common screening rule: at least three reports and a lower limit above 1.

    It says the pair is reported more than the rest of the database would
    suggest. It says nothing about whether the drug caused the event.
    """
    return d.a >= min_reports and d.ror_low > 1.0
