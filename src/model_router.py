# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "google-genai>=3.5.0",
# ]
# ///
"""Task-based model router for scientific research pipelines using google-genai."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal, Mapping

from google import genai

TaskTier = Literal[
    "batch_triage",      # Fast, low-cost text/tabular filtering
    "vet_decision",      # Calibrated yes/no, choice, or rubric scoring
    "embed_multimodal",  # Image cutouts, light curves, spectra, documents
    "research_synth",    # Archival cross-checking & candidate dossiers
    "deep_audit",        # Complex math, systematics, & final verification
]


@dataclass(frozen=True)
class RouteSpec:
    model: str
    api_version: str = "v1"


DEFAULT_ROUTES: dict[TaskTier, RouteSpec] = {
    "batch_triage": RouteSpec(model="gemini-3.5-flash-lite"),
    "vet_decision": RouteSpec(model="gemini-decision-1", api_version="v1beta"),
    "embed_multimodal": RouteSpec(model="gemini-embedding-2"),
    "research_synth": RouteSpec(model="gemini-4-neon"),
    "deep_audit": RouteSpec(model="gemini-4-carbon"),
}


class ModelRouter:
    """Routes pipeline tasks to the most appropriate Gemini model tier."""

    def __init__(self, routes: dict[TaskTier, RouteSpec] | None = None) -> None:
        self.routes = routes or DEFAULT_ROUTES
        self._clients: dict[str, genai.Client] = {}

    def client_for(self, api_version: str = "v1") -> genai.Client:
        if api_version not in self._clients:
            self._clients[api_version] = genai.Client(
                http_options={"api_version": api_version}
            )
        return self._clients[api_version]

    def run_text(
        self,
        tier: Literal["batch_triage", "research_synth", "deep_audit"],
        prompt: Any,
        system_instruction: str | None = None,
    ) -> str:
        """Run a text or multimodal interaction on the routed model tier."""
        spec = self.routes[tier]
        client = self.client_for(spec.api_version)
        kwargs: dict[str, Any] = {"model": spec.model, "input": prompt}
        if system_instruction:
            kwargs["system_instruction"] = system_instruction
        interaction = client.interactions.create(**kwargs)
        return interaction.output_text

    def decide(
        self,
        shared_input: Any,
        questions: Mapping[str, Any],
    ) -> Any:
        """Run calibrated decision scoring via gemini-decision-1 (v1beta)."""
        spec = self.routes["vet_decision"]
        client = self.client_for(spec.api_version)
        return client.decisions.create(
            model=spec.model,
            input=shared_input,
            questions=questions,
            api_version=spec.api_version,
        )

    def embed(self, contents: Any) -> Any:
        """Generate multimodal embeddings via gemini-embedding-2."""
        spec = self.routes["embed_multimodal"]
        client = self.client_for(spec.api_version)
        return client.models.embed_content(
            model=spec.model,
            contents=contents,
        )
