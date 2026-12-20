"""Use one registered image domain for evaluation and spatial plots."""
import numpy as np


def transcript_histogram(coords, pd_h, pd_w, he_h, he_w, *, dtype=np.float64):
    """Bin (row, column) positions in the half-open image extent."""
    if min(pd_h, pd_w, he_h, he_w) <= 0:
        raise ValueError("Image and prediction dimensions must be positive")
    if coords is None:
        raise ValueError("A reference coordinate array is required")
    coords = np.asarray(coords, dtype=np.float64)
    hist = np.zeros((pd_h, pd_w), dtype=dtype)
    if coords.shape == (0,):
        return hist
    if coords.ndim != 2 or coords.shape[1] != 2 or not np.isfinite(coords).all():
        raise ValueError("Expected finite (row, column) coordinate pairs")
    outside = ((coords < 0) | (coords >= [he_h, he_w])).any(axis=1)
    if outside.any():
        raise ValueError(f"{outside.sum()} of {len(coords)} reference points outside "
                         f"the {he_h} x {he_w} image. Check registration and crop bounds.")
    # Only guard against floating-point rounding at the last valid pixel.
    y = np.minimum((coords[:, 0] / (he_h / pd_h)).astype(int), pd_h - 1)
    x = np.minimum((coords[:, 1] / (he_w / pd_w)).astype(int), pd_w - 1)
    np.add.at(hist, (y, x), 1)
    return hist
