"""Separate missing colocalisation scores from observed subthreshold scores."""
import pandas as pd


def decisions(frame, cutoff):
    h4, clpp = (frame[k].astype(float) for k in ("coloc_h4", "coloc_clpp"))
    for s in (h4, clpp):
        if (s.notna() & ~s.between(0, 1)).any():
            raise ValueError("Invalid colocalisation probability")
    eligible = frame["q"].lt(cutoff) & (h4.notna() | clpp.notna())
    return ((h4 >= 0.8) | (clpp >= 0.01)).astype(object).where(eligible, None)


def recorded(row):
    """Preserve historical eligibility, suppress unsupported negatives."""
    if pd.isna(row.colocalises):
        return None
    if pd.isna(row.coloc_h4) and pd.isna(row.coloc_clpp):
        return None
    return bool(row.colocalises)
