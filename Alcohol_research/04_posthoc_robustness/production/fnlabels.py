#!/usr/bin/env python3
"""Shared helpers for figures with long feature names (MetaCyc pathways, KEGG pathways / modules).

clean(s)           HTML entities -> characters (&beta; -> β), tags removed (<i>, <sub>), whitespace collapsed
pw_label(id, name) "ID full name" (no truncation)
wrap(s, width)     word-wrap to <= 2 lines at `width` characters; if two lines are not enough, the width is widened
                   so that the text still fits in 2 lines (never truncated, never an ellipsis)
ypos(labels)       y positions for rows with 1- or 2-line labels (2-line rows get more room); returns (y, total)
fig_height(total)  figure height in inches for a label-forest with `total` row units"""
import html, re, textwrap, math
import numpy as np

LABEL_PT = 11            # tick-label font size; figures are placed at 100 % on the slide, so this is the slide size
ROW_IN = 0.235           # inches per single-line row unit
TWO_LINE = 1.55          # row units taken by a 2-line label


def clean(s):
    if s is None or (isinstance(s, float) and math.isnan(s)):
        return ""
    s = html.unescape(html.unescape(str(s)))
    s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"\s+", " ", s).strip()


def pw_label(pid, name):
    n = clean(name)
    return f"{pid} {n}".strip() if n and n != pid else str(pid)


def wrap(s, width=62):
    s = clean(s)
    if len(s) <= width or len(s) <= width + 6:      # avoid a 2nd line of only a few characters (e.g. a lone "I")
        return s
    w = width
    while True:
        L = textwrap.wrap(s, w, break_long_words=False, break_on_hyphens=False)
        if len(L) <= 2:
            return "\n".join(L)
        w += 2


def nlines(s):
    return s.count("\n") + 1


def ypos(labels):
    """bottom-to-top y positions; labels listed bottom first."""
    y, cur = [], 0.0
    for lab in labels:
        h = TWO_LINE if nlines(lab) > 1 else 1.0
        y.append(cur + h / 2); cur += h
    return np.array(y), cur


def fig_height(total, extra=1.55):
    return min(5.85, max(2.6, total * ROW_IN + extra))


def fold_ticks(lo, hi):
    """3-6 readable ticks on a log2 fold axis spanning [lo, hi]."""
    for cand in ([0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16], [0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4],
                 [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 1.75, 2], [0.8, 0.85, 0.9, 0.95, 1, 1.05, 1.1, 1.15, 1.2, 1.3],
                 [0.9, 0.92, 0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06, 1.08, 1.1]):
        tk = [t for t in cand if lo * 0.97 <= t <= hi * 1.03]
        if 3 <= len(tk) <= 6:
            return tk
        if len(tk) > 6:
            return tk[::2]
    return [t for t in [0.5, 1, 2] if lo <= t <= hi] or [1]
