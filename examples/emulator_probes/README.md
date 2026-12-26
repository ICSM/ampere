# Probes for the emulator memo (W8.3)

Example-level code behind `docs/design/emulator_memo.md`. Nothing here is
package code, and nothing here writes inside the repository: the error-model
probe's retrained emulators, per-fit JSON records and reduced spectra go to
`~/.cache/ampere-emulator-probes` (or `--output`).

| File | What it is |
| --- | --- |
| `contract.py` | The memo's proposed surface, written down far enough to run: `EmulatorArtefact`, `EmulatorStage`, `EmulatedModel`, `EmulatedPhoenixStar`, `train_emulator`. |
| `probe_contract.py` | Contract probe 1: the PHOENIX twin's problem rebuilt over the sketch has the same `log_prob`; negotiation; staleness. |
| `probe_training_set.py` | Contract probe 2: a `results.md` §11 training set, written, appended and read back, through `train_emulator` to a model. |
| `error_probe.py` | The error-model probe (two hold-outs, 32 objects each, four error models, 256 fits): `train`, `fit`, `run`, `summarise`. |

## The two contract probes

```
pixi run --frozen -e dev python -m examples.emulator_probes.probe_contract
pixi run --frozen -e jax python -m examples.emulator_probes.probe_contract --backend jax
pixi run --frozen -e dev python -m examples.emulator_probes.probe_training_set
```

Each prints its numbers and asserts them; each takes under a minute.
`--backend torch` in the `torch` environment is the same probe on the other
native backend.

## The error-model probe

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe train
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe run --lock /tmp/ampere-gate.lock
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe summarise
```

`train` reads the 157 PHOENIX files from the astropy cache (about 950 MB) and
stops if any is missing; it never downloads. It takes under a minute and
prints, for each hold-out, the held-out error, the share of the held-out
residual that lies in the span of the basis, and how well the GP head's own
predictive standard deviation describes the held-out weight errors.

`run` does every fit that has no record yet, one at a time, in object order,
so it can be stopped and restarted; `--lock` takes an exclusive `flock` on the
named file around each fit, so a test gate on the same machine can run between
fits. `--objects 0-7`, `--holdouts`, `--models` and `--limit` narrow a run;
`--retry-failed` re-runs a fit whose record says it raised. A fit that does
not converge is recorded with the engine's verdict and stays in the table.

`summarise` prints the memo's tables in Markdown from whatever records exist,
one engine at a time, and reads each hold-out by the memo's §4.5 rule twice:
with and without the objects at 5100 K.

`--engine nuts` fits with NUTS on jax instead of the ensemble (the memo's §8.5),
from the same start, in the `jax` environment. Its records are kept beside the
ensemble's as `<object>_<model>_nuts.json`. The single trial that comes before
any longer run:

```
pixi run --frozen -e jax python -m examples.emulator_probes.error_probe run --engine nuts \
  --holdouts logg45 --objects 0 --models none fractional coefficients coefficients-scaled gp
```

`--warmup`, `--draws`, `--chains`, `--max-tree-depth`, `--target-accept` and
`--dense-mass` set its budget; `--steps`, `--burn-in` and `--walkers` are the
ensemble's, and each engine refuses the other's.

The full set is long (the memo's §8.4 estimates about 57 hours one fit at a
time). Records are per fit, so several drivers on disjoint object ranges can
run side by side on a free machine:

```
for r in 0-7 8-15 16-23 24-31; do
  nohup setsid pixi run --frozen -e dev python -m examples.emulator_probes.error_probe run --objects $r \
    > ~/.cache/ampere-emulator-probes/run-$r.log 2>&1 &
done
```

A single fit:

```
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe fit --holdout logg45 --object 0 --model coefficients
```
