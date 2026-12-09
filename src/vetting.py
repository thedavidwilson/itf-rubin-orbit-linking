"""Archival 30x30 stamp vetting and candidate dossier synthesis via ModelRouter."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np

from src.model_router import ModelRouter

STAMP_VETTING_QUESTIONS: Mapping[str, dict[str, Any]] = {
    "is_real_psf": {
        "type": "yes_no",
        "prompt": (
            "Does the central source in this 30x30 arcsec archival stamp match a genuine "
            "astronomical point-spread function (PSF) rather than a cosmic ray, hot pixel, "
            "diffraction spike, satellite trail, or difference-image dipole?"
        ),
    },
    "is_unblended": {
        "type": "yes_no",
        "prompt": (
            "Is the candidate detection cleanly separated from bright static background stars "
            "or galaxy cores that could bias its centroid?"
        ),
    },
    "artifact_class": {
        "type": "choice",
        "choices": [
            "clean_point_source",
            "cosmic_ray_or_hot_pixel",
            "diffraction_spike_or_ghost",
            "static_star_blend",
            "difference_dipole",
            "low_snr_ambiguous",
        ],
        "prompt": "Select the dominant visual morphology of the central detection.",
    },
}


@dataclass(frozen=True)
class StampVetResult:
    """Calibrated vetting output for a candidate stamp sequence."""

    linkage_id: str
    prob_real_psf: float
    prob_unblended: float
    artifact_class: str
    vetting_executed: bool


def vet_candidate_stamps(
    linkage_id: str,
    stamp_payload: Any,
    router: ModelRouter | None = None,
) -> StampVetResult:
    """Run calibrated gemini-decision-1 vetting on archival 30x30 cutouts.

    If ``router`` is None (offline dry-run or disabled API mode), returns ``NaN`` for
    unmeasured probabilities rather than a misleading ``0.0`` fallback.
    """
    if router is None:
        return StampVetResult(
            linkage_id=linkage_id,
            prob_real_psf=float("nan"),
            prob_unblended=float("nan"),
            artifact_class="unmeasured_offline",
            vetting_executed=False,
        )

    response = router.decide(shared_input=stamp_payload, questions=STAMP_VETTING_QUESTIONS)
    # Extract calibrated probabilities from response structure
    results = getattr(response, "results", {}) or {}
    p_real = float(results.get("is_real_psf", {}).get("yes_probability", np.nan))
    p_unblended = float(results.get("is_unblended", {}).get("yes_probability", np.nan))
    art_class = str(results.get("artifact_class", {}).get("choice", "unmeasured_offline"))

    return StampVetResult(
        linkage_id=linkage_id,
        prob_real_psf=p_real,
        prob_unblended=p_unblended,
        artifact_class=art_class,
        vetting_executed=True,
    )
