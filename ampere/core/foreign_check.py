"""``check_jacobian``: is a foreign function's slope any good, before a fit relies on it (W8.21).

A finite difference with a poor step, or a Jacobian with a mistake in it, gives a gradient
that looks like any other. Nothing at run time can tell, beyond the two faults and the one
warning of :class:`~ampere.core.ForeignFunction`'s *step*, so this is a check that the user makes.
It runs the routine on the host, in numpy, on every backend alike.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping
from typing import Any

import numpy as np

from .exceptions import TransformationError
from .foreign import ForeignDerivativeError, ForeignFunction, RelativeStep
from .foreign_model import ForeignModel

__all__ = ["JacobianCheck", "SlopeCheck", "check_jacobian"]

#: The second step, as a fraction of the first. The golden ratio's, because no two small whole
#: numbers are in that proportion: a routine that rounds its input moves by a whole number of
#: units at both steps, and with a half, say, could give one wrong slope twice.
_SECOND = 0.6180339887498949


@dataclasses.dataclass(frozen=True)
class SlopeCheck:
    """What :func:`check_jacobian` found for one parameter, or one element of an array.

    Attributes
    ----------
    parameter
        Its name, with an index for an element: ``"coefficients[1]"``.
    value
        Where the slope was taken.
    verdict
        ``"ok"``; ``"zero"``, every slope is zero, which may be true; ``"unstable"``, two
        steps give two slopes; ``"disagrees"``, the user's Jacobian is not what the
        differences say; or ``"failed"``, there is no finite slope to judge.
    disagreement
        The largest difference between the two slopes of any output, over the largest slope of
        any output. The larger of two such numbers: with the slopes as they are, and with
        each relative to its own output. An output that responds far less than the others can
        be far out and hardly show here.
    worst_output
        The largest difference between the two slopes of any one output, over that output's
        own slope. It does not enter the verdict, because a slope that passes through zero
        has a large one and no harm in it.
    unmoved
        How many outputs were left bit-identical by a step that moved others. That is right for
        outputs the parameter does not reach.
    message
        The verdict in a sentence, with what to do.
    """

    parameter: str
    value: float
    verdict: str
    disagreement: float
    worst_output: float
    unmoved: int
    message: str


@dataclasses.dataclass(frozen=True)
class JacobianCheck:
    """The result of :func:`check_jacobian`: one :class:`SlopeCheck` per parameter element.

    ``print`` it for a table. :attr:`ok` is ``True`` where every slope passed.
    """

    target: str
    slopes: tuple[SlopeCheck, ...]

    @property
    def ok(self) -> bool:
        """Whether nothing was found wrong."""
        return not self.problems

    @property
    def problems(self) -> tuple[SlopeCheck, ...]:
        """The slopes that did not pass."""
        return tuple(slope for slope in self.slopes if slope.verdict != "ok")

    def __str__(self) -> str:
        lines = [f"Jacobian check of {self.target}"]
        lines += [f"  {s.parameter} at {s.value:.6g}: {s.message}" for s in self.slopes]
        return "\n".join(lines)


def check_jacobian(
    target: ForeignFunction | ForeignModel,
    values: Mapping[str, Any],
    *,
    grid: Any = None,
    step: float | RelativeStep | Mapping[str, float | RelativeStep] | None = None,
    tolerance: float = 1e-2,
) -> JacobianCheck:
    """Compare a foreign function's declared slope with a second one, at *values*.

    A **finite difference** is taken again with another step. Two steps that agree are both
    in the range between a step so large that it sees the curvature and one so small that it
    sees the rounding. A **Jacobian of your own** is compared with a central difference, itself
    taken at two steps so that a poor reference is not blamed on your function.

    It finds what a run cannot: a step that moves only *some* of the outputs of a routine
    that computes in float32 or rounds what it returns, which gives a wrong slope and no warning. It
    looks at one point; call it at a few, and near the edges of the prior.

    Parameters
    ----------
    target
        A :class:`~ampere.core.ForeignFunction` or :class:`~ampere.core.ForeignModel`, of any
        backend, with a *jacobian* declared.
    values
        The arguments by name. For a model, its free parameters (the fixed and derived ones
        are filled in).
    grid
        The coordinates to call it on. A model has its own.
    step
        The step to compare with, as *step* on :class:`~ampere.core.ForeignFunction`. For a finite
        difference the default is 0.618 of the declared one. A callable Jacobian needs one,
        because ampere does not guess a step.
    tolerance
        The largest :attr:`SlopeCheck.disagreement` that passes, 1 per cent by default. For a
        forward difference the disagreement is 0.4 of its error.

    Returns
    -------
    JacobianCheck
        One verdict per parameter element. Nothing is raised or warned for a slope that is
        poor. An exception of the routine's own that is not in its *failures* propagates.

    Notes
    -----
    It costs one call of the routine for the value and one per element at each of the two steps
    (two each for a central difference, which a callable Jacobian is compared with), and nothing
    is remembered: a check changes no later fit.

    Examples
    --------
    >>> import numpy as np
    >>> def line(grid, slope):
    ...     return slope * grid
    >>> def single(grid, slope):
    ...     return (np.float32(slope) * grid).astype(np.float64)
    >>> at = {"values": {"slope": 1.1}, "grid": np.array([1.0, 2.0, 3.0])}
    >>> check_jacobian(
    ...     ForeignFunction(line, ["slope"], jacobian="finite-difference", step=1e-4), **at
    ... ).ok
    True
    >>> check_jacobian(
    ...     ForeignFunction(single, ["slope"], jacobian="finite-difference", step=1e-7), **at
    ... ).slopes[0].verdict
    'unstable'
    """
    function = target.foreign if isinstance(target, ForeignModel) else target
    if function.jacobian is None:
        raise TransformationError(f"{function!r} declares no jacobian=, so there is none to check.")
    differenced = isinstance(function.jacobian, str)
    if step is None:
        if function.step is None:
            raise TransformationError(
                f"{function!r} has a Jacobian of your own, which is checked against a finite "
                f"difference: pass step=, in each argument's own unit. Ampere will not guess it."
            )
        steps = {name: _scaled(one) for name, one in function.step.items()}
    else:
        steps = function._named_steps(step)
    names = function.arguments
    if isinstance(target, ForeignModel):
        context = target.context(values)
        values = {name: context[name] for name in names}
        names = tuple(name for name in names if target._varies(name))
        grid = context["wavelength"] if grid is None else grid
    elif grid is None:
        raise TransformationError("check_jacobian needs the grid= to call a bare function on.")

    points = np.asarray(grid, dtype=np.float64)
    stacks = [np.asarray(v, dtype=np.float64)[None] for v in function._select(values)]
    base = function._rows([points], True, stacks)

    flat: list[str] = []

    def difference(index: int, sizes: Any, central: bool | None) -> np.ndarray:
        found = function._differences(
            [index], base, [points], True, stacks, steps=sizes, central=central, flat=flat
        )
        return found[0][0]

    chosen = [index for index, name in enumerate(function.arguments) if name in names]
    supplied: dict[int, np.ndarray] = {}
    if not differenced:
        shape = function.output_shape(points.shape)
        found = function._supplied(chosen, [points], True, stacks, shape)
        supplied = {index: slope[0] for index, slope in zip(chosen, found, strict=True)}

    slopes: list[SlopeCheck] = []
    for index in chosen:
        name, value = function.arguments[index], stacks[index][0]
        event, size = value.shape, value.size
        message = ""
        try:
            if differenced:
                pair = (difference(index, None, None), difference(index, steps, None))
            else:
                second = {key: _scaled(one) for key, one in steps.items()}
                pair = (difference(index, steps, True), difference(index, second, True))
        except ForeignDerivativeError as error:
            pair = None
            message = f"no slope to judge. {error}"
        for element in range(size):
            quoted = function._label(name, event, element)
            label = quoted[1:-1]
            at = float(value.reshape(-1)[element])
            if pair is None:
                slopes.append(SlopeCheck(label, at, "failed", np.nan, np.nan, 0, message))
                continue
            one, two = (slope.reshape(-1, size)[:, element] for slope in pair)
            mine = supplied[index].reshape(-1, size)[:, element] if supplied else None
            output, still = base[0].reshape(-1), quoted in flat
            slopes.append(_judge(label, at, output, one, two, mine, tolerance, still))
    return JacobianCheck(repr(function), tuple(slopes))


def _scaled(step: float | RelativeStep) -> float | RelativeStep:
    if isinstance(step, RelativeStep):
        return RelativeStep(_SECOND * step.fraction, _SECOND * step.smallest)
    return _SECOND * step


def _apart(output: np.ndarray, one: np.ndarray, two: np.ndarray) -> float:
    """How far two sets of slopes are apart: see :attr:`SlopeCheck.disagreement`.

    Relative to each output the faint end of a spectrum counts as much as the bright one, and
    as they stand an output near zero, whose relative slope is huge, hides nothing.
    """
    size = np.abs(output)
    relative = np.where(size > 0.0, size, size.max(initial=0.0) or 1.0)
    found = 0.0
    for scale in (relative, np.ones_like(size)):
        largest = max(float(np.max(np.abs(s) / scale, initial=0.0)) for s in (one, two))
        if largest:
            apart = float(np.max(np.abs(one - two) / scale, initial=0.0))
            found = max(found, apart / largest)
    return found


def _worst_output(one: np.ndarray, two: np.ndarray) -> float:
    """See :attr:`SlopeCheck.worst_output`. A slope of rounding's size is left out."""
    size = np.maximum(np.abs(one), np.abs(two))
    real = size > 1e-8 * size.max(initial=0.0)
    return float(np.max(np.abs(one - two)[real] / size[real], initial=0.0))


def _per_cent(fraction: float) -> str:
    return f"{100.0 * fraction:.2g} per cent"


def _judge(
    label: str,
    value: float,
    output: np.ndarray,
    one: np.ndarray,
    two: np.ndarray,
    mine: np.ndarray | None,
    tolerance: float,
    still: bool,
) -> SlopeCheck:
    """The verdict on differences *one* and *two*, and on the user's own slope, if any.

    *still* where a step left every output bit-identical.
    """

    def verdict(name: str, apart: float, message: str) -> SlopeCheck:
        return SlopeCheck(label, value, name, apart, worst, unmoved, message)

    worst = np.nan
    unmoved = max(int(np.sum(slope == 0.0)) for slope in (one, two))
    unmoved = 0 if unmoved == output.size else unmoved
    every = (output, one, two) if mine is None else (output, one, two, mine)
    if not all(np.isfinite(array).all() for array in every):
        return verdict(
            "failed", np.nan, "no slope to judge: an output or a slope here is not finite."
        )
    differences = _apart(output, one, two)
    worst = _worst_output(one if mine is None else mine, two)
    if not any(slope.any() for slope in every[1:]):
        return verdict(
            "zero",
            0.0,
            "the slope is zero here. "
            + (
                "A step left every output bit-identical: either the routine is flat, or the step "
                "is below its working precision (float32 internals, a table, rounded outputs). "
                "Try a larger one."
                if still
                else "The outputs do respond, by as much on either side, as at a minimum, a "
                "maximum or a symmetric kink. If it is one, nothing is wrong."
            ),
        )
    if differences > tolerance:
        moved = (
            f" One of them left {unmoved} of {output.size} outputs exactly as they were, as a "
            f"step does that is below the routine's working precision."
            if unmoved
            else (" One of them moved no output at all." if not (one.any() and two.any()) else "")
        )
        return verdict(
            "unstable",
            differences,
            f"two steps give slopes {_per_cent(differences)} apart.{moved} A step too small "
            f"measures rounding and one too large measures curvature: try a larger and a smaller "
            f"one{', or a central difference' if mine is None else ''}.",
        )
    if mine is not None and (wrong := _apart(output, mine, two)) > tolerance:
        return verdict(
            "disagrees",
            wrong,
            f"the Jacobian is {_per_cent(wrong)} from the finite differences, which agree with "
            f"each other to {_per_cent(differences)}. Correct it, or, if it is meant to be "
            f"approximate, see that it is declared approximate_jacobian=True.",
        )
    apart = differences if mine is None else _apart(output, mine, two)
    weak = (
        f" One output's own slope is out by {_per_cent(worst)}: it responds far less than others."
        if worst > tolerance
        else ""
    )
    return verdict("ok", apart, f"ok, to {_per_cent(apart)}.{weak}")
