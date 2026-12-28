"""numpyro's other kernels on jax: SA, Barker and nested sampling (**W8.1**).

Private module; the class is :class:`ampere.inference.NumpyroEngine`. From
``docs/design/user_journeys_memo.md`` §4 (2): numpyro offers more over the
jax realisation than NUTS (:class:`~ampere.inference.NUTSEngine`) and SVI
(:class:`~ampere.inference.VIEngine`), and ``method=`` here selects among
three of them, on :class:`~ampere.inference.BlackjaxEngine`'s pattern.

* ``"sa"`` — Sample Adaptive MCMC (Zhu 2019): gradient-free, one density
  evaluation per step, a proposal built from a population of earlier states.
  It is the method for a problem whose pieces cannot be differentiated but
  can be traced, so it does **not** require ``problem.differentiable``. It
  mixes slowly per step and needs long warm-up and thinning.
* ``"barker"`` — the Barker proposal (Livingstone & Zanella 2022): a
  gradient-based Metropolis kernel that is more robust to a badly tuned step
  size than HMC. Needs a differentiable problem.
* ``"nested"`` — numpyro's ``contrib`` wrapper of jaxns: nested sampling on
  the jax problem, with an evidence. Gradient-free. It is supported, but you
  install its dependencies yourself (``pip install "jaxns<3" tfp-nightly``):
  no ampere extra provides them, because numpyro's wrapper needs jaxns 2.x and
  a tensorflow-probability build matching your jax, which at present is a
  nightly one. For the same reason the repository tests this path only through
  a stand-in sampler and the refusal.

NUTS is not one of the methods: it is ``NUTSEngine``'s, and one
implementation is enough.

What a run records
------------------
``ampere_numpyro_method`` says which was used. All three are exact samplers,
so ``ampere_approximation`` is ``"none"``. ``sa`` and ``barker`` emit Markov
chains; ``nested``'s weighted output is resampled to equal weight with
dynesty's resampler, like every nested driver here, and writes the
engine-neutral evidence triple.

Like every module in this package it imports no backend and no jax at import
time; the realisation comes through ``ampere.core.realise``.
"""

from __future__ import annotations

import importlib.metadata
import warnings
from typing import Any, ClassVar

import numpy as np

from ampere.core.dataset import FittingProblem
from ampere.core.exceptions import LoweringError, OptionalDependencyError
from ampere.core.realisation import (
    Realisation,
    log_likelihood_terms_of,
    realise,
    registered_realisations,
)

from .engine import (
    _JITTER_SPREAD,
    DEFAULT_CACHE_SIZE,
    Engine,
    _has_gradient,
    _non_differentiable_parts,
    _refuse_foreign_parts,
    default_live_points,
)
from .exceptions import EngineError, SampleBudgetWarning

__all__ = ["METHODS", "NumpyroEngine"]

#: The one backend numpyro drives. torch is pyro's, which offers little beyond
#: NUTS (``user_journeys_memo.md`` §4 (2)).
NUMPYRO_BACKEND = "jax"

#: The smallest population ``sa`` builds its proposal from unless told otherwise.
_SA_MIN_STATES = 10
#: The potential ``sa`` gives a zero-density point, in place of ``+inf``.
_SA_ZERO_DENSITY = 1e30
#: jaxns's ``termination_reason`` bit for "used the maximum number of samples".
_JAXNS_MAX_SAMPLES_REACHED = 1
#: The numpyro the nested method's read of a private attribute was written
#: against, and the fields of jaxns's results it takes from it.
_NESTED_RESULTS_NUMPYRO = "0.21.0"
_NESTED_RESULTS_FIELDS = (
    "total_num_samples",
    "total_num_likelihood_evaluations",
    "log_Z_mean",
    "log_Z_uncert",
    "termination_reason",
)

#: What ``method=`` accepts, with the one-line description a refusal quotes.
METHODS: dict[str, str] = {
    "sa": "Sample Adaptive MCMC: gradient-free Markov chain; needs a long warm-up",
    "barker": "the Barker proposal: a robust gradient-based Markov chain",
    "nested": "nested sampling through numpyro's jaxns wrapper: draws and an evidence",
}


def _version_of(distribution: str) -> str:
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


class NumpyroEngine(Engine):
    """Fit a :class:`~ampere.core.dataset.FittingProblem` with numpyro, on jax.

    Parameters
    ----------
    problem
        The composed problem, on the ``jax`` backend with a registered
        realisation. ``method="barker"`` also needs it to be
        ``differentiable``; ``"sa"`` and ``"nested"`` use no gradient and do
        not. ``"sa"`` treats a zero-density point as one of a very large finite
        potential, so that it is rejected rather than kept in the population.
    method
        ``"sa"``, ``"barker"`` or ``"nested"``; required. See :data:`METHODS`.
        There is no default: ``sa`` is gradient-free and slow, needing a long
        warm-up and thinning, so it should be chosen knowingly. A call without
        one raises :class:`~ampere.inference.EngineError`. ``"nested"`` is
        supported, but no ampere extra provides its dependencies (the required
        tensorflow-probability is at present a nightly build): install them
        yourself with ``pip install "jaxns<3" tfp-nightly``. The repository
        tests it only through a stand-in sampler and the refusal.
    cache_size
        See :class:`~ampere.inference.engine.Engine`.

    Examples
    --------
    >>> import numpy as np, scipy.stats as st, astropy.units as u
    >>> import ampere.backends.jax as backend
    >>> backend.configure_x64()
    >>> from ampere.core import (
    ...     Dataset, FittingProblem, GaussianFamily, Likelihood, Spectrum
    ... )
    >>> from ampere.inference import NumpyroEngine
    >>> grid = np.geomspace(1.0, 10.0, 24)
    >>> rng = np.random.default_rng(3)
    >>> observed = Spectrum(
    ...     grid * u.um,
    ...     (2.0 * grid ** -1.0 + rng.normal(0.0, 0.03, grid.size)) * u.Jy,
    ...     uncertainty=np.full(grid.size, 0.03) * u.Jy,
    ... )
    >>> problem = FittingProblem(
    ...     backend.PowerLaw(grid, norm=st.norm(2.0, 0.5), index=-1.0),
    ...     [Dataset(
    ...         observed,
    ...         likelihood=Likelihood(GaussianFamily(), backend.IndependentNoise()),
    ...     )],
    ...     seed=20260910,
    ... )
    >>> run = NumpyroEngine(problem, method="sa").run(draws=500, warmup=2000, thin=5, chains=2)
    >>> run.attrs["ampere_engine"], run.attrs["ampere_numpyro_method"]
    ('numpyro', 'sa')
    >>> bool(abs(float(run["posterior"]["model.norm"].mean()) - 2.0) < 0.1)
    True
    """

    NAME: ClassVar[str] = "numpyro"

    def __init__(
        self,
        problem: FittingProblem,
        *,
        method: str | None = None,
        cache_size: int = DEFAULT_CACHE_SIZE,
    ) -> None:
        if method is None or method not in METHODS:
            known = "; ".join(f"{name!r} -- {what}" for name, what in sorted(METHODS.items()))
            problem_with_it = (
                "needs a method= and has no default"
                if method is None
                else f"does not know the method {method!r}"
            )
            raise EngineError(
                f"{self.NAME} {problem_with_it}. Available: {known}. NUTS is NUTSEngine's."
            )
        self.method = str(method)
        #: Read by ``Engine.__init__``'s ``check_engine``: per method, not per class.
        self.OFFERS_GRADIENTS = self.method == "barker"
        if self.OFFERS_GRADIENTS:
            _refuse_foreign_parts(self.NAME, problem)
        elif problem.foreign_parts:
            raise EngineError(
                f"{self.NAME} traces the problem through jax, and this one composes "
                f"{len(problem.foreign_parts)} piece(s) from another backend — "
                f"{', '.join(problem.foreign_part_names)} — which cannot be traced. Build them "
                f"from jax's own classes, or sample with emcee, dynesty or zeus."
            )
        available = frozenset(registered_realisations()) & {NUMPYRO_BACKEND}
        if problem.backend not in available:
            known = ", ".join(sorted(available)) or "(none: jax has not been imported here)"
            raise EngineError(
                f"{self.NAME} cannot fit a problem on the {problem.backend!r} backend: it needs "
                f"a problem on the {NUMPYRO_BACKEND!r} backend with a registered realisation "
                f"(inference.md §10a). Satisfying that in this interpreter: {known}. Import "
                f"ampere.backends.jax and build the problem from its pieces, or use a "
                f"gradient-free engine (emcee, dynesty, zeus), which run every backend."
            )
        if self.OFFERS_GRADIENTS and not _has_gradient(problem):
            raise EngineError(
                f"{self.NAME}'s {self.method!r} method needs a differentiable problem, and this "
                f"one declares differentiable=False. The piece(s) declaring it here: "
                f"{_non_differentiable_parts(problem)}. method='sa' uses no gradient."
            )
        #: The library, imported now so a missing extra is reported when the
        #: engine is asked for rather than when it is run.
        self._library = self._require("numpyro", "jax")
        if self.method == "nested":
            why = (
                " (no ampere extra provides this; numpyro's wrapper takes jaxns 2.x, and "
                "tensorflow-probability matching your jax)"
            )
            command = 'pip install "jaxns<3" tfp-nightly'
            # numpyro's wrapper first: it is the import that fails on a jaxns
            # it was not written for, as well as on an absent one.
            self._require(
                "numpyro.contrib.nested_sampling",
                None,
                package="jaxns",
                note=why,
                command=command,
            )
            self._require("jaxns", None, note=why, command=command)
        try:
            self.realisation: Realisation = realise(problem, gradient=self.OFFERS_GRADIENTS)
        except LoweringError as error:
            raise EngineError(
                f"{self.NAME} could not obtain a jax density for this problem: {error}"
            ) from error
        super().__init__(problem, cache_size=cache_size, use_realisation=False)

    @classmethod
    def _require(
        cls,
        module: str,
        extra: str | None,
        *,
        package: str | None = None,
        note: str = "",
        command: str | None = None,
    ) -> Any:
        """Import *module* on use, never on import (``architecture.md`` §4)."""
        import importlib

        try:
            return importlib.import_module(module)
        except ImportError as error:
            failure = OptionalDependencyError(
                package or module,
                extra=extra,
                context=f"running the numpyro engine (ampere.inference.NumpyroEngine){note}",
            )
            if command is not None:
                # The core message would end "pip install <package>", which
                # here installs a jaxns that numpyro's wrapper cannot use.
                head = str(failure).rsplit("\n", 1)[0]
                # ImportError prints `msg`; `args` is kept in step with it.
                failure.msg = f"{head}\nInstall it with: {command}"
                failure.args = (failure.msg,)
            raise failure from error

    # -- the run --------------------------------------------------------------

    def run(
        self,
        draws: int | None = None,
        *,
        warmup: int | None = None,
        chains: int = 1,
        thin: int = 1,
        initial: Any = None,
        adapt_state_size: int | None = None,
        dense_mass: bool | None = None,
        live_points: int | None = None,
        dlogz: float | None = None,
        max_samples: int | None = None,
        progress: bool = False,
    ) -> Any:
        """Sample, and emit the run.

        Parameters
        ----------
        draws
            ``sa``, ``barker``: kept draws **per chain**; required.
        warmup
            ``sa``, ``barker``: adaptation steps per chain, discarded. Defaults
            to ``draws * thin``. For ``sa`` it wants to be large.
        chains
            ``sa``, ``barker``: independent chains, run one after another. With one
            chain R-hat is undefined and the convergence check says so.
        thin
            ``sa``, ``barker``: keep every *thin*-th state after warm-up, so
            ``draws * thin`` steps are taken per chain.
        initial
            ``sa``, ``barker``: ``(chains, n_dim)`` start positions in the
            constrained space, or an :class:`~ampere.results.Optimum`; the
            default draws from the joint prior.
        adapt_state_size
            ``sa``: the number of earlier states the proposal is built from.
            Defaults to twice the number of free dimensions (numpyro's rule),
            and never fewer than ten.
        dense_mass
            Adapt a full rather than a diagonal proposal covariance. The
            library's defaults: ``True`` for ``sa``, ``False`` for ``barker``.
        live_points
            ``nested``: the number of live points.
        dlogz, max_samples
            ``nested``: jaxns's termination criterion and its sample budget,
            left at numpyro's defaults when omitted. A run that stops at the
            budget warns (:class:`~ampere.inference.SampleBudgetWarning`) and
            records jaxns's bit mask as ``ampere_numpyro_termination_reason``.
        progress
            numpyro's progress bar (``sa``, ``barker``). Off by default.

        Returns
        -------
        xarray.DataTree
            The run, with ``(chain, draw)`` = ``(chains, draws)``, or one chain
            of equal-weight draws for ``nested``.
        """
        chain_only = {
            "draws": draws is not None,
            "warmup": warmup is not None,
            "chains": chains != 1,
            "thin": thin != 1,
            "initial": initial is not None,
            "adapt_state_size": adapt_state_size is not None,
            "dense_mass": dense_mass is not None,
        }
        nested_only = {
            "live_points": live_points is not None,
            "dlogz": dlogz is not None,
            "max_samples": max_samples is not None,
        }
        wrong = [
            name
            for name, given in (chain_only if self.method == "nested" else nested_only).items()
            if given
        ]
        if self.method == "barker" and adapt_state_size is not None:
            wrong.append("adapt_state_size")
        if wrong:
            raise EngineError(
                f"{self.NAME}'s {self.method!r} method does not take {', '.join(wrong)}."
            )
        if self.method == "nested":
            return self._run_nested(live_points=live_points, dlogz=dlogz, max_samples=max_samples)
        if draws is None or int(draws) < 1:
            raise EngineError(f"{self.NAME} needs at least one draw, got {draws}.")
        if int(chains) < 1:
            raise EngineError(f"{self.NAME} needs at least one chain, got {chains}.")
        if int(thin) < 1:
            raise EngineError(f"{self.NAME}'s thinning interval must be at least 1, got {thin}.")
        adaptation = int(draws) * int(thin) if warmup is None else int(warmup)
        if adaptation < 0:
            raise EngineError(f"{self.NAME}'s warm-up cannot be negative, got {warmup}.")
        if adapt_state_size is not None and int(adapt_state_size) < 2:
            raise EngineError(
                f"{self.NAME}'s adapt_state_size must be at least 2, got {adapt_state_size}."
            )
        return self._run_chains(
            draws=int(draws),
            warmup=adaptation,
            chains=int(chains),
            thin=int(thin),
            initial=initial,
            adapt_state_size=None if adapt_state_size is None else int(adapt_state_size),
            dense_mass=self.method == "sa" if dense_mass is None else bool(dense_mass),
            progress=bool(progress),
        )

    # -- sa and barker ---------------------------------------------------------

    def _run_chains(
        self,
        *,
        draws: int,
        warmup: int,
        chains: int,
        thin: int,
        initial: Any,
        adapt_state_size: int | None,
        dense_mass: bool,
        progress: bool,
    ) -> Any:
        import jax  # pyrefly: ignore[missing-import]
        import numpyro  # pyrefly: ignore[missing-import]
        from numpyro.infer import MCMC, SA, BarkerMH  # pyrefly: ignore[missing-import]

        self.start()
        positions = self._start_positions(
            initial,
            chains,
            lambda given: self._checked_initial(given, chains),
            spread=_JITTER_SPREAD,
        )
        start = np.stack([self.problem.unconstrain(theta) for theta in positions])

        density = self.realisation.log_prob_unconstrained

        def potential(y: Any) -> Any:
            return -density(y)

        def bounded_potential(y: Any) -> Any:
            # A zero-density point (or a failed evaluation) is a bare -inf.
            # SA evicts members of its population by weights computed from
            # their potentials, and a non-finite member gets weight zero: it
            # would always be accepted and never evicted, filling the chain
            # with NaN. A huge finite potential is rejected like any other
            # bad proposal.
            value = density(y)
            return jax.numpy.where(jax.numpy.isfinite(value), -value, _SA_ZERO_DENSITY)

        if self.method == "sa":
            # numpyro's default is twice the dimension, which for one or two
            # parameters is a population too small to hold the posterior's
            # shape: the chain collapses and reports nothing wrong.
            if adapt_state_size is None:
                adapt_state_size = max(2 * int(self.problem.free_size), _SA_MIN_STATES)
            kernel = SA(
                potential_fn=bounded_potential,
                adapt_state_size=adapt_state_size,
                dense_mass=dense_mass,
            )
            fields = ("accept_prob",)
        else:
            kernel = BarkerMH(potential_fn=potential, dense_mass=dense_mass)
            fields = ("accept_prob", "adapt_state.step_size")
        mcmc = MCMC(
            kernel,
            num_warmup=warmup,
            num_samples=draws * thin,
            thinning=thin,
            num_chains=chains,
            chain_method="sequential",
            progress_bar=progress,
        )
        mcmc.run(
            jax.random.key(self.integer_seed("sampler")),
            init_params=jax.numpy.asarray(start if chains > 1 else start[0]),
            extra_fields=fields,
        )
        self.sampler = mcmc

        drawn = np.asarray(mcmc.get_samples(group_by_chain=True), dtype=float).reshape(
            chains, draws, -1
        )
        extra = mcmc.get_extra_fields(group_by_chain=True)
        attrs: dict[str, object] = {
            "numpyro_method": self.method,
            "numpyro_draws": draws,
            "numpyro_warmup": warmup,
            "numpyro_chains": chains,
            "numpyro_thin": thin,
            "numpyro_dense_mass": dense_mass,
            "numpyro_mean_accept_prob": float(np.mean(np.asarray(extra["accept_prob"]))),
            "numpyro_version": str(numpyro.__version__),
            "jax_version": str(jax.__version__),
        }
        if self.method == "sa":
            attrs["numpyro_adapt_state_size"] = adapt_state_size
        else:
            attrs["numpyro_step_size"] = float(
                np.mean(np.asarray(extra["adapt_state.step_size"])[..., -1])
            )
        chain = np.stack(
            [np.stack([self.problem.constrain(y) for y in walker]) for walker in drawn]
        )
        return self._emit(chain, drawn, attrs)

    # -- nested -----------------------------------------------------------------

    def _run_nested(
        self, *, live_points: int | None, dlogz: float | None, max_samples: int | None
    ) -> Any:
        """numpyro's ``NestedSampler`` over the lowered prior and likelihood.

        jaxns needs the prior and likelihood apart, so this is the one method
        that cannot use the flat density: it takes the jax lowering's own
        ``numpyro_model`` (one site per free parameter) and adds the
        likelihood as a factor. The prior is mapped from the unit cube by each
        distribution's inverse CDF, so a family without one is refused.
        """
        import jax  # pyrefly: ignore[missing-import]
        import numpyro  # pyrefly: ignore[missing-import]
        from dynesty.utils import resample_equal
        from numpyro.contrib.nested_sampling import (  # pyrefly: ignore[missing-import]
            NestedSampler,
        )

        parameters = getattr(self.realisation, "parameters", None)
        likelihood = getattr(self.realisation, "log_likelihood", None)
        if parameters is None or likelihood is None:
            raise EngineError(
                f"{self.NAME}'s 'nested' method needs the realisation to expose the prior's "
                f"numpyro model and the likelihood separately, as ampere.backends.jax's does; "
                f"{type(self.realisation).__name__} does not."
            )
        missing = sorted({s.family for s in parameters.sites if not s.native_icdf})
        if missing:
            raise EngineError(
                f"{self.NAME}'s 'nested' method maps the unit cube through each prior's "
                f"inverse CDF, which numpyro does not have for {', '.join(missing)}. Use a "
                f"prior that has one, or DynestyEngine."
            )
        chosen = (
            default_live_points(self.problem.free_size) if live_points is None else int(live_points)
        )
        if chosen < 2:
            raise EngineError(f"{self.NAME} needs at least 2 live points, got {chosen}.")
        sites = sorted(parameters.sites, key=lambda site: site.where.start)
        prior_model = parameters.numpyro_model()
        # numpyro's wrapper generates Python source with the site names as
        # argument names, so ampere's dotted names cannot reach it: the sample
        # sites are renamed for jaxns alone and read back under these.
        safe = {site.name: f"x{index}" for index, site in enumerate(sites)}

        class _Rename(numpyro.primitives.Messenger):
            def process_message(self, msg: Any) -> None:
                if msg["type"] == "sample" and msg["name"] in safe:
                    msg["name"] = safe[msg["name"]]

        def model() -> None:
            with _Rename():
                values = prior_model()
            theta = jax.numpy.concatenate([jax.numpy.ravel(values[s.name]) for s in sites])
            numpyro.factor("likelihood", likelihood(theta))

        constructor: dict[str, Any] = {"num_live_points": chosen}
        if max_samples is not None:
            constructor["max_samples"] = max_samples
        termination: dict[str, Any] = {} if dlogz is None else {"dlogZ": dlogz}

        self.start()
        sampler = NestedSampler(
            model, constructor_kwargs=constructor, termination_kwargs=termination
        )
        sampler.run(jax.random.key(self.integer_seed("sampler")))
        self.sampler = sampler
        samples, log_weights = sampler.get_weighted_samples()
        # jaxns pads its arrays to the sample budget; only the first
        # total_num_samples entries are dead points.
        # A private attribute, accepted because numpyro 0.21 offers no public
        # route to the evidence.
        results: Any = getattr(sampler, "_results", None)
        missing_fields = [name for name in _NESTED_RESULTS_FIELDS if not hasattr(results, name)]
        if missing_fields:
            raise EngineError(
                f"{self.NAME}'s 'nested' method cannot read the run's results: it expects "
                f"numpyro's private NestedSampler._results to carry "
                f"{', '.join(_NESTED_RESULTS_FIELDS)}, and {', '.join(missing_fields)} "
                f"{'is' if len(missing_fields) == 1 else 'are'} missing. numpyro "
                f"{numpyro.__version__} is installed; this was written against "
                f"{_NESTED_RESULTS_NUMPYRO}."
            )
        count = int(results.total_num_samples)
        # A bit mask, one value per parallel sampler.
        reason = int(np.bitwise_or.reduce(np.ravel(np.asarray(results.termination_reason))))
        if reason & _JAXNS_MAX_SAMPLES_REACHED:
            warnings.warn(
                f"ampere {self.NAME}: the 'nested' run stopped because jaxns used its whole "
                f"sample budget ({count} samples), not because it converged. The evidence, "
                f"its quoted error and the posterior are not to be trusted. Raise the budget "
                f"with run(max_samples=...), for example max_samples={10 * count}.",
                SampleBudgetWarning,
                stacklevel=3,
            )
        points = np.stack(
            [
                np.concatenate([np.ravel(np.asarray(samples[safe[s.name]])[i]) for s in sites])
                for i in range(count)
            ]
        )
        weights = np.asarray(log_weights, dtype=float)[:count]
        weights = np.exp(weights - np.max(weights[np.isfinite(weights)]))
        weights = np.where(np.isfinite(weights), weights, 0.0)
        equal = np.asarray(
            resample_equal(points, weights / weights.sum(), rstate=self.stream("resample")),
            dtype=float,
        )
        attrs: dict[str, object] = {
            "numpyro_method": self.method,
            "numpyro_live_points": chosen,
            "numpyro_dead_points": count,
            "numpyro_termination_reason": reason,
            "numpyro_equal_weight_draws": int(equal.shape[0]),
            "numpyro_likelihood_calls": int(results.total_num_likelihood_evaluations),
            "numpyro_version": str(numpyro.__version__),
            "numpyro_jaxns_version": _version_of("jaxns"),
            "jax_version": str(jax.__version__),
            "log_evidence": float(results.log_Z_mean),
            "log_evidence_err": float(results.log_Z_uncert),
            "evidence_method": "nested_sampling",
        }
        drawn = np.stack([self.problem.unconstrain(theta) for theta in equal])
        return self._emit(equal[np.newaxis, ...], drawn[np.newaxis, ...], attrs)

    # -- shared -----------------------------------------------------------------

    def _emit(self, chain: np.ndarray, unconstrained: np.ndarray, attrs: dict[str, object]) -> Any:
        """:meth:`Engine.finish`, with the realisation's decomposition when it has one."""
        terms = log_likelihood_terms_of(self.realisation)
        decomposition = (
            None
            if terms is None
            else [
                [{label: float(value) for label, value in terms(y).items()} for y in walker]
                for walker in unconstrained
            ]
        )
        rows = getattr(self.realisation, "lowering_provenance", None)
        return self.finish(
            chain,
            extra_attrs=attrs,
            realised=True,
            registered_lowerings=list(rows()) if callable(rows) else None,
            log_likelihood_terms=decomposition,
        )

    def _checked_initial(self, initial: Any, chains: int) -> np.ndarray:
        positions = np.asarray(initial, dtype=float)
        expected = (chains, self.problem.free_size)
        if positions.shape != expected:
            raise EngineError(
                f"{self.NAME} start positions must be shaped {expected} (chains, n_dim), got "
                f"{positions.shape}."
            )
        return positions
