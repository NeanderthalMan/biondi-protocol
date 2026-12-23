"""Re-implementation of the processing chain in Biondi & Malanga 2022 (retracted 2026)."""
from . import sim, subaperture, tomo, tracking  # noqa: F401


def run(slc, line, n_sub=32, keep=0.5, gap=1, window=(16, 32), upsample=100, n_bins=None, **geom):
    """Whole chain: SLC -> sub-aperture pairs -> tracked shifts -> tomogram."""
    masters, slaves, centres = subaperture.split(slc, n_sub=n_sub, keep=keep, gap=gap)
    y, quality = tracking.track_line(masters, slaves, line, window=window, upsample=upsample)
    image, z = tomo.tomogram(y, centres, n_bins=n_bins, **geom)
    return dict(tomogram=image, z=z, shifts=y, quality=quality, centres=centres)
