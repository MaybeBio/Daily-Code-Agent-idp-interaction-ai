# OpenDNA from Python

For the notebook where this work usually happens.

```python
import opendna

run = opendna.disorder({"ubiquitin": "MQIFVKTLTGK..."})
run.frame.head()
```

```text
      name  position residue  probability  disordered  confidence
 ubiquitin         1       M       0.1775           0      0.1625
 ubiquitin         2       Q       0.1699           0      0.1699
```

## It brings the provenance with it

That is the reason this exists rather than a `subprocess.run` in your own
notebook. A data frame that has lost which model made it is how a prediction
becomes a fact in a spreadsheet, and then in a slide, with nobody able to say
later what produced it.

```python
run.build                        # 'f7d99273e4b9b961' -- the exact weights
run.manifest["input"]["sha256"]  # what went in
run.limitations                  # the model card's caveats, in full
run.share_alike                  # whether passing this on has conditions
print(run.cite())
```

```text
disorder predicted with OpenDNA head version 1.1.0, build f7d99273e4b9b961,
on frozen facebook/esm2_t30_150M_UR50D embeddings (CPU)

Limitations stated by the model card:
  - DisProt records disorder that has been experimentally demonstrated. ...
```

### And the frame keeps it

A `Run` carrying its manifest is only half of it, because what gets passed to
the next function is usually `run.frame`. So the frame carries it too, in the
one place pandas preserves across a copy:

```python
frame = run.frame
frame.attrs["opendna"]["build"]      # 'f7d99273e4b9b961'
frame.attrs["opendna"]["citation"]   # the same text `cite()` prints
frame.copy().attrs["opendna"]        # survives the copy
```

A result whose manifest the tool did not write is refused rather than returned
bare. There is no flag here for turning that off: this package exists to stop
numbers travelling without their source, and an option to do it anyway would
be the first thing a deadline reached for.

## Installing

It needs the `opendna` binary, which is where the predictions actually happen.
Take a build from
[v0.6.0-rc1](https://github.com/dyber-pqc/OpenDNA/releases/tag/v0.6.0-rc1) and
put it on your path, or point `OPENDNA_BIN` at it. Not from the v0.4.x
releases below it, which are the earlier Python program and have no `opendna`
binary in them.

```bash
pip install -e bindings/python          # from a checkout
pip install -e 'bindings/python[frames]'  # with pandas, for .frame
```

Predictions also need the trained heads, which are not bundled:

```bash
hf download dyber-pqc/opendna-disorder --local-dir models
export OPENDNA_MODELS=$PWD/models
```

## The four heads

```python
opendna.disorder({"name": sequence})     # one row per residue
opendna.burial({"name": sequence})       # one row per residue
opendna.solubility({"name": sequence})   # one row per *sequence*
opendna.stability({"name": sequence}, [("name", "L8P"), ("name", "I44D")])
                                         # one row per *mutation*
```

The frame is not the same shape for all four, and the comments above are the
whole of the difference. `len(run)` is the residue count for two of them, the
sequence count for one, and the mutation count for the last.

`opendna.predict(task, ...)` is the same thing with the task as a string, for
when it is a variable.

`stability` scores named substitutions and needs to be told which, so it takes
`mutations`. Positions are 1-based, as they are written. Every regressor
returns `interval_low` and `interval_high` beside its point estimate; for a
prediction near zero the interval will span zero, which is the head saying it
cannot tell you the direction.

## Nothing here estimates anything

A head that is not installed raises `HeadMissing`. It does not fall back to a
heuristic, because a plausible number from no model is worse than an error.
The exceptions mirror the command-line tool's exit codes:

| | |
|---|---|
| `ToolMissing` | no `opendna` binary |
| `HeadMissing` | the head is absent or does not verify (exit 3) |
| `InputRejected` | the sequences or mutations are not usable (exit 2 or 4) |
| `OpenDnaError` | anything else, including a failed self-check (exit 5) |

## What is installed

```python
opendna.installed()      # [<Head disorder v1.1.0 build=f7d99273e4b9b961>, ...]
opendna.version()        # which binary is being driven
opendna.models()         # the human-readable report, verbatim
opendna.selftest()       # does this machine reproduce the recorded values
```

`installed()` reads the lockfile `opendna models --lock` writes, which is a
fixed format meant to be compared mechanically. `models()` returns the prose
report unparsed, because parsing prose into a promise is how a check stops
checking.

## Long runs

```python
run = opendna.disorder(many_sequences, checkpoint="run.ckpt", chunk=256)
```

Progress is recorded as the run goes and the same path continues an
interrupted one, after the tool has checked that the input, the head, the
device and the settings are the same. `chunk` bounds what one interruption
costs; resuming with a different value is refused, because batch composition
changes the order of floating-point sums and the resumed run would not match.

## Folding

```python
structures = opendna.fold({"ubiquitin": seq}, out_dir="structures/")
structures[0].path       # structures/ubiquitin.pdb
structures[0].engine     # which engine produced it
```

OpenDNA does not fold proteins; this drives an installed ESMFold or ColabFold,
checks that the chain it returns is the sequence it was given, and records
which engine ran. With none installed it raises `HeadMissing` naming what it
looked for. There is no fallback.

## Antibody humanness

```python
h = opendna.humanness({"trastuzumab_vh": seq}, "datasets/out/humanness/table.bin")
h.identity("trastuzumab_vh")            # 0.554 at the medium threshold
h.stretches("trastuzumab_vh")           # which stretches are unlike human
h.frame                                 # one row per stretch
```

No model runs. Given the table, the answer is an exact count: cut the sequence
into overlapping 9-mers and look each one up. So this returns a `Humanness`
rather than a `Run` — there is no head, no device and no interval, because
nothing was predicted.

The rare stretches are the point, not the percentage. Nine overlapping windows
over one unusual CDR are one finding, and a single "55% human" invites
comparison with published OASis figures computed from different repertoires,
which would be wrong. `all_windows=True` adds the per-window detail and
`window_frame()` returns it; asking for that frame without having requested
the detail raises, because an empty frame would read as "no windows found".

```python
h.donors                                # 141
h.smallest_expressible_prevalence       # 0.0071 -- the floor on what a number can say
```

A threshold finer than the table can express is refused rather than reported.
That is why the table was built with 141 donors and not 20: at 20, a "1% of
donors" threshold would have meant "at least one donor".

## Not here yet

`split` and `merge` are absent: they shuffle files, which pandas already
does, except for `merge`'s refusal to join parts from different runs — that
check is worth exposing and is not exposed.

## Why it shells out

The command-line tool is the path with the exit-code contract, the weight
verification and the run manifest already tested around it. Shelling out
inherits all three. A compiled extension would mean a wheel per platform and a
second code path to keep honest, for the same four predictions — worth doing
only if the per-call overhead ever matters, and for a run that spends minutes
embedding, it does not.

The cost is one process per call, so batch your sequences into one `predict`
rather than calling it in a loop. That is faster anyway: the heads sort
sequences by length and embed them together.

## Tests

```bash
pip install -e 'bindings/python[test]'
pytest bindings/python
```

The refusal tests need only the binary. The prediction tests need the heads and
skip with a message when they are absent.
