"""A joint noise group in a run's provenance (W8.27).

A group belongs to the collection and to no dataset, so nothing that walks the
datasets sees its kernel or solver.
"""

from __future__ import annotations

from typing import Any

import pytest
import scipy.stats as st
from test_foreign_provenance import UNCHANGED, backend_of, body, observed, piece

from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Likelihood,
    RotationCoupling,
)
from ampere.results import artefact_key, provenance_attrs
from ampere.results.provenance import hash_of

BACKENDS = ["reference", "torch", "jax"]


def joint(
    module: Any,
    *,
    kernel: str = "Matern32",
    solver: str = "DenseGP",
    settings: dict[str, Any] | None = None,
    order: tuple[str, str] = ("a", "b"),
) -> FittingProblem:
    noise = piece(module, "JointGaussianProcessNoise")(
        piece(module, kernel)(1.0, st.uniform(0.5, 4.0)),
        piece(module, solver)(**(settings or {})),
        datasets=order,
        coupling=RotationCoupling(0.5, -1.0, -1.0),
    )
    members = [
        Dataset(
            observed(),
            likelihood=Likelihood(GaussianFamily(), piece(module, "IndependentNoise")()),
            label=label,
        )
        for label in "ab"
    ]
    return FittingProblem(body(module), DatasetCollection(members, joint={"group": noise}), seed=1)


# -- attributes and hashes as they stand before the change -----------------------


def recorded(problem: FittingProblem) -> str:
    """One digest of every attribute a run carries, the installed versions apart."""
    attrs = provenance_attrs(problem)
    skipped = ("ampere_library_versions", "ampere_joint_noise")
    return hash_of({key: value for key, value in attrs.items() if key not in skipped})


#: :func:`recorded`, computed on the package before W8.27.
BEFORE: dict[tuple[str, str], str] = {
    ("reference", "gp"): "8cdd28711439c009730dd844cad4d570",
    ("reference", "held by the model"): "c939d008620a58baa8b3647fa08cd2e8",
    ("reference", "joint"): "74b7998151e1e54466eb65db44a47545",
    ("reference", "plain"): "0e04aae349a053add25639bf456690a1",
    ("reference", "tied"): "1d65fa819ba81a2772bcea40c2aac68e",
    ("torch", "gp"): "f130eab2003d6d3e8203442be5630169",
    ("torch", "held by the model"): "749896bb064513002fab6b55c59a7541",
    ("torch", "joint"): "deec400de85da1136cfb559fb409be85",
    ("torch", "plain"): "38d0cb43d4993adff65e4654bb95291e",
    ("torch", "tied"): "9d0fb3188e1535505a8337ee415803d8",
    ("jax", "gp"): "39b05a65e228d7e9434ecf2e4e0a8da5",
    ("jax", "held by the model"): "4a60396ef6d14c34fee990ce5b44b39b",
    ("jax", "joint"): "1801b721b3909cda3c3c6f058cfd7da4",
    ("jax", "plain"): "0a4890215c1017341b1736f5439d7e88",
    ("jax", "tied"): "b384c84393e7a75a7c4376e80fb2a6c1",
}


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("name", sorted(UNCHANGED))
def test_the_attributes_taken_before_stand(backend: str, name: str) -> None:
    """Every attribute, byte for byte; for the joint problem, every one but the new one."""
    assert recorded(UNCHANGED[name](backend_of(backend))) == BEFORE[backend, name]


# -- the item's first check: does a swap inside a group move any hash? -----------


SWAPS: dict[str, dict[str, Any]] = {
    "kernel": {"kernel": "Matern52"},
    "exact solver": {"solver": "QuasisepGP"},
    "approximate solver": {"solver": "HilbertSpaceGP", "settings": {"basis_size": 8}},
    "solver setting": {"settings": {"jitter": 0.5}},
    "channel order": {"order": ("b", "a")},
}


def identity(problem: FittingProblem) -> tuple[str, ...]:
    """Every hash a cache or a comparison goes by: problem, model, spec, data, artefact key."""
    attrs = provenance_attrs(problem)
    key = artefact_key(
        problem, layout="flat", method="npe", architecture="maf", budget=10, rounds=1
    )
    names = ("problem_hash", "model_hash", "spec_hash", "data_hash")
    return (*(attrs[f"ampere_{name}"] for name in names), key.digest())


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("swap", sorted(SWAPS))
def test_a_swap_inside_a_group_moves_no_hash(backend: str, swap: str) -> None:
    """Records today's behaviour: a stale-cache fault awaiting a ruling (W8.27).

    Two problems that may score the same theta differently share every hash and
    the artefact key. Should a later change make a group's contents hashed, this
    test is the one to turn round.
    """
    module = backend_of(backend)
    assert identity(joint(module, **SWAPS[swap])) == identity(joint(module))


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_swapped_problems_do_score_differently(backend: str) -> None:
    module = backend_of(backend)
    theta = {"model.temperature": 75.0, "model.scale": 2.0, "group.length_scale": 2.0}
    scores = {
        float(joint(module, **change).log_likelihood(theta))
        for change in ({}, SWAPS["kernel"], SWAPS["approximate solver"])
    }
    assert len(scores) == 3
