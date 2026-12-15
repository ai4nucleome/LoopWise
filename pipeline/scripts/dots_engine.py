#!/usr/bin/env python3
"""Adapted from the HiCCUPS-style dot caller in cooltools (MIT).

It also returns the significant pixels before clustering.
"""

# Upstream code adapted for the LoopWise pipeline
# Copyright (c) 2017 Cooltools developers
# Copyright (c) 2025 Dekker Lab
# Copyright (c) 2024 ai4nucleome
#
# MIT License
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

from __future__ import annotations

import re
import time

import cooler
import numpy as np
import pandas as pd
from cooltools.api import dotfinder


DEFAULT_N_LAMBDA_BINS = 40
MAX_N_LAMBDA_BINS = 50
LAMBDA_OVERFLOW = re.compile(
    r"There are la_exp\.[^.]+\.value in \([^,]+, inf\], please check the histogram"
)
ENGINE_VERSION = "cooltools_two_pass_instrumented_v2"


def candidate_and_anchor_valid_counts(
    clr: cooler.Cooler, view_df: pd.DataFrame, max_loci_separation: int, weight_name: str
) -> tuple[int, int]:
    distance_bins = int(max_loci_separation / int(clr.binsize))
    candidate = 0
    anchor_valid = 0
    for row in view_df.itertuples(index=False):
        lo, hi = clr.extent((str(row.chrom), int(row.start), int(row.end)))
        weights = clr.bins()[lo:hi][weight_name].to_numpy(dtype=np.float64)
        valid = np.isfinite(weights) & (weights > 0)
        maximum = min(distance_bins - 1, len(valid) - 1)
        for distance in range(1, maximum + 1):
            candidate += len(valid) - distance
            anchor_valid += int(np.sum(valid[:-distance] & valid[distance:]))
    return int(candidate), int(anchor_valid)


def _run_once(
    clr: cooler.Cooler,
    expected: pd.DataFrame,
    view_df: pd.DataFrame,
    max_loci_separation: int,
    max_nans_tolerated: int,
    n_lambda_bins: int,
    lambda_bin_fdr: float,
    tile_size: int,
    nproc: int,
    weight_name: str = "weight",
) -> tuple[pd.DataFrame, dict]:
    started = time.time()
    dotfinder.is_cooler_balanced(clr, weight_name, raise_errors=True)
    dotfinder.is_compatible_viewframe(view_df, clr, check_sorting=True, raise_errors=True)
    dotfinder.is_valid_expected(
        expected,
        "cis",
        view_df,
        verify_cooler=clr,
        expected_value_cols=["balanced.avg"],
        raise_errors=True,
    )
    expected_indexed = expected.set_index(["region1", "region2", "dist"]).sort_index()
    binsize = int(clr.binsize)
    distance_bins = dotfinder.bp_to_bins(max_loci_separation, binsize)
    tile_bins = dotfinder.bp_to_bins(tile_size, binsize)
    kernels = dotfinder.recommend_kernels(binsize)
    kernel_width = max(len(kernel) for kernel in kernels.values())
    pad = int((kernel_width - 1) / 2)
    base = 2 ** (1 / 3)
    ledges = np.concatenate(
        (
            [-np.inf],
            np.logspace(0, n_lambda_bins - 1, num=n_lambda_bins, base=base, dtype=np.float64),
            [np.inf],
        )
    )
    tiles = list(
        dotfinder.generate_tiles_diag_band(clr, view_df, pad, tile_bins, distance_bins)
    )
    hist = dotfinder.scoring_and_histogramming_step(
        clr,
        expected_indexed,
        expected_value_col="balanced.avg",
        clr_weight_name=weight_name,
        tiles=tiles,
        kernels=kernels,
        ledges=ledges,
        max_nans_tolerated=max_nans_tolerated,
        loci_separation_bins=distance_bins,
        nproc=max(1, int(nproc)),
    )
    tested_by_kernel = {
        name: int(values.to_numpy(dtype=np.int64).sum()) for name, values in hist.items()
    }
    if len(set(tested_by_kernel.values())) != 1:
        raise RuntimeError(f"Kernel histogram totals disagree: {tested_by_kernel}")
    n_tested = next(iter(tested_by_kernel.values()))
    thresholds, qvalues = dotfinder.determine_thresholds(hist, lambda_bin_fdr)
    filtered = dotfinder.scoring_and_extraction_step(
        clr,
        expected_indexed,
        expected_value_col="balanced.avg",
        clr_weight_name=weight_name,
        tiles=tiles,
        kernels=kernels,
        ledges=ledges,
        thresholds=thresholds,
        max_nans_tolerated=max_nans_tolerated,
        loci_separation_bins=distance_bins,
        nproc=max(1, int(nproc)),
        bin1_id_name="bin1_id",
        bin2_id_name="bin2_id",
    )
    filtered = dotfinder.annotate_pixels_with_qvalues(filtered, qvalues)
    weights = clr.bins()[:][weight_name].to_numpy(dtype=np.float64)
    bin1 = filtered["bin1_id"].to_numpy(dtype=np.int64)
    bin2 = filtered["bin2_id"].to_numpy(dtype=np.int64)
    filtered["balanced_observed"] = (
        filtered["count"].to_numpy(dtype=np.float64) * weights[bin1] * weights[bin2]
    )
    annotated = cooler.annotate(
        filtered, clr.bins()[["chrom", "start", "end"]], replace=True
    )
    columns = list(dotfinder.bedpe_required_cols)
    columns += ["count", "balanced_observed"]
    columns += [f"la_exp.{name}.value" for name in kernels]
    columns += [f"la_exp.{name}.qval" for name in kernels]
    output = annotated[columns].copy()
    candidate, anchor_valid = candidate_and_anchor_valid_counts(
        clr, view_df, max_loci_separation, weight_name
    )
    qc = {
        "engine_version": ENGINE_VERSION,
        "n_tiles": len(tiles),
        "kernel_width_bins": kernel_width,
        "n_upper_band_pixels": candidate,
        "n_anchor_weight_valid": anchor_valid,
        "n_tested_pixels": n_tested,
        "tested_pixels_by_kernel_histogram": tested_by_kernel,
        "n_significant_pixels": int(len(output)),
        "significant_pixel_rate": float(len(output) / n_tested) if n_tested else None,
        "anchor_valid_fraction": float(anchor_valid / candidate) if candidate else None,
        "tested_fraction_of_anchor_valid": float(n_tested / anchor_valid) if anchor_valid else None,
        "exact_tested_definition": (
            "upper-band pixels passing all four kernel NaN and finite-local-adjustment filters"
        ),
        "per_kernel_preintersection_eligibility_available": False,
        "elapsed_seconds": time.time() - started,
    }
    return output, qc


def call_dots_instrumented(
    clr: cooler.Cooler,
    expected: pd.DataFrame,
    view_df: pd.DataFrame,
    max_loci_separation: int,
    max_nans_tolerated: int,
    lambda_bin_fdr: float,
    tile_size: int,
    nproc: int,
) -> tuple[pd.DataFrame, dict]:
    try:
        output, qc = _run_once(
            clr,
            expected,
            view_df,
            max_loci_separation,
            max_nans_tolerated,
            DEFAULT_N_LAMBDA_BINS,
            lambda_bin_fdr,
            tile_size,
            nproc,
        )
        qc["n_lambda_bins_used"] = DEFAULT_N_LAMBDA_BINS
        qc["adaptive_lambda_retry"] = False
        return output, qc
    except ValueError as error:
        if not LAMBDA_OVERFLOW.fullmatch(str(error)):
            raise
        output, qc = _run_once(
            clr,
            expected,
            view_df,
            max_loci_separation,
            max_nans_tolerated,
            MAX_N_LAMBDA_BINS,
            lambda_bin_fdr,
            tile_size,
            nproc,
        )
        qc["n_lambda_bins_used"] = MAX_N_LAMBDA_BINS
        qc["adaptive_lambda_retry"] = True
        return output, qc
