# Input validation and runtime changes

MOSE reads `input.ini` at startup and normally reads it again every `ini-diter` iterations (10,000 by default). This page explains what the reader accepts and what happens when a later read finds a problem.

For the complete list of parameters and allowed values, use the automatically generated [Parameter Registry](../reference/registry.md).

## INI syntax

Each section starts with a name in square brackets. Parameters are written as `key = value`:

```ini
[MOSE-Numerics]
time-scheme = RK3
cfl = 0.9

[MOSE-IO]
sol-diter = 500
```

Section names, parameter names, and values that select named options must use the spelling shown in the registry.

| Syntax | Meaning |
|---|---|
| A line starting with `!`, `;`, or `#` | Full-line comment. |
| `key = value ; comment` | `;` starts an inline comment. |
| `key = value # comment` | `#` is part of the value, not an inline comment. |
| Parameter omitted | MOSE uses the documented default. |

Avoid `#` and `!` after a value. Use `;` for inline comments.

## What is checked at startup?

| Input problem | Startup behaviour |
|---|---|
| File missing, unreadable, empty, or malformed | MOSE stops. |
| Required parameter missing | MOSE stops and names the missing parameter. |
| Unknown or misspelled key | MOSE warns, ignores that key, and uses the parameter default. |
| Parameter value has the wrong type | MOSE stops. |
| Value is outside the allowed rule in the registry | MOSE stops. |
| Real value is NaN or infinity | MOSE stops. |

Examples of values that do not match the expected type include `0,5` for a real, `2.0` for an integer, and `yes` for a logical. Use the parameter's documented syntax rather than relying on permissive parsing.

A key from the registry written without a value is an input error. A key that MOSE does not recognize is different: the reader warns about it and continues with the default for the parameter it was intended to set.

## What happens on a later read?

The runtime reader applies the classification in the registry's **During the run** column:

| Classification | Runtime behaviour | Examples |
|---|---|---|
| `taken` | New value is applied. | `cfl`, `vnn`, output intervals. |
| `fixed` | Startup value must remain unchanged. | `equations`, `turbulence`, `time-scheme`, `time-accurate`, `space-reconstruction`, `sol-format`. |
| `start only` | Later reads do not change the setting. | `newrun`, `ic-format`, `decomposition-map`. |

Keys left out of a later file keep their current values. A fixed key written with a different value is an error of that read. Some setup choices also depend on other settings; MOSE rechecks these combinations when it reads the file again.

**Important:** `newrun = false` written while a simulation is running does not restart it. `newrun` is read only at startup. To continue from a saved solution, stop the current process and launch MOSE again with `newrun = false`.

## `ini-error`: reject a bad runtime read or stop

Set `ini-error` in `[MOSE-IO]`:

```ini
[MOSE-IO]
ini-error = warn
```

| Value | Result when a runtime read contains an error |
|---|---|
| `warn` (default) | Reject the entire read, print a warning, and continue with the values from the previous successful read. |
| `stop` | Stop the run with an error. |

The `ini-error` value in force when the read starts decides what happens. Startup errors always stop the run, regardless of `ini-error`.

## MPI behaviour

In an MPI run, rank 0 reads `input.ini`, at the start and at every later read, and passes its text to every rank. The other ranks do not independently choose different settings from their own local copy of the file. With one working folder per rank, only the `input.ini` of rank 0 is read.

---

## Detailed rules

The sections above are the short version. The rest of this page gives the exact rules, for when a message needs interpreting.

### Comments

- A line that starts with `!`, `;` or `#` is a comment.
- After a value only `;` starts a comment (`cfl = 0.9 ; CFL number`). A `#` or a `!` after a value is part of the value.
- What that does depends on the parameter:
    - a number followed by `#` or `!` does not read, and stops the run;
    - a name followed by one stops the run when its parameter takes one of a list of names;
    - otherwise the name is taken with the comment in it. For example, a probe named so finds no section of that name, and the run stops.

### Keys that are not read

- For every line `key = value` whose key the reader does not know in its section, MOSE warns at the start and gives the line.
- Such a key is an error in the input. The run goes on with the default of the parameter in place of the value written.
- Comment lines are skipped, also when they hold `=`.
- A parameter of the registry written with no value is named in the same warning, and stops the run.

### A file that cannot be read

The run stops at the start, with the reason and exit code 1 (with MPI every rank stops), when:

- `input.ini` cannot be opened (it is missing, or without read permission);
- it holds no line that is not blank;
- the INI reader returns an error while it loads the file: a file with no section, or a line the reader cannot parse (the reader names it on its error output).

Without the stop, the parameters would keep their defaults in silence.

### Values outside their rule

A value outside the rule of its parameter stops the run at the start, with a message. The rule is the **Allowed** column of the [registry](../reference/registry.md):

| Form of the rule | Meaning |
|---|---|
| A bound, such as `> 0` | The value must satisfy it. |
| An interval, such as `in (0, 1)` | `(` and `)` leave the end out; `[` and `]` take it in. |
| A list of names | The value must be one of them. |
| `logical` | See below. |

For a list of numbers, every value must satisfy the rule.

### Values that do not read

A value that does not read as the type of its parameter stops the run at the start. The message gives the file, the section, the key and the value as written. (A `levels` of `[MOSE-Multigrid]` that is not an integer does the same.)

| Type | What reads | What does not |
|---|---|---|
| real | a finite number | a word, `NaN`, `0,5`, or `1e999` (which gfortran reads as an infinity) |
| integer | digits only, no decimal point and no exponent | `2.0`, `1e3` |
| logical | `T` or `F` after an optional period (`true`, `.true.`, `false`, `.false.`) | `yes`, `1`. A word that starts with `T` or `F` reads as true or false. |
| list | no more values than its parameter holds | more values |
| any key | has a value | no value |

A value of `axis` or `origin` of the rotating frame that is not finite (NaN or infinity) stops the run at the start, with a message that names the key.

### Errors of a reading during the run

When MOSE reads `input.ini` again, these are errors of the reading:

- a file that cannot be read;
- a value that does not read as the type of its parameter, is out of its rule, or is not finite;
- a value of a key *fixed* for the run other than the one the start read;
- a `levels` that is not an integer or not the one the start read; more `probe<n>` keys than at the start; a `probe<n>` or `stationary-face-<n>` that names another probe or face;
- a change of `rotational-frame` or of the stationary faces of the rotating frame; an `axis` or `origin` that is not finite or does not read as numbers; a `stationary-face-<n>` value that does not read; an axis of zero length;
- residual smoothing switched on in a run started without it;
- values that a check between keys refuses (see below).

What happens is decided by `ini-error` of `[MOSE-IO]`:

- **`warn`** (default): the reading is not taken. MOSE writes a warning with the iteration and the error, which names the key and its value as written. The run goes on with every value it had before the reading, those of the keys of the same reading that were right too.
- **`stop`**: the run stops with the message and exit code 1, as at the start; with MPI every rank stops.

The value of `ini-error` in force when the reading starts decides. At the start every error stops the run, whatever `ini-error` says.

### What a reading changes

- **`taken`** keys, such as `cfl`, `vnn` or the intervals of the outputs, take the value written.
- **`fixed`** keys are those from which the set-up makes a choice that a reading cannot make again, such as `equations`, `turbulence`, `time-scheme`, `time-accurate`, `space-reconstruction` or `sol-format`:
    - the run keeps the value the start read, and a reading that writes another one is an error of the reading;
    - that holds also when the value names what the run does. Example: `shock-detector = Tramel` in a run that started without the key, whose sensor comes from `riemann-solver = HLLC+Tramel`;
    - the message gives the value of the start, or says that the start left the key out.
- **The grid levels, the probes and the stationary faces** of the rotating frame are those of the start too: another `levels`, more `probe<n>` keys, or a `probe<n>` or `stationary-face-<n>` that names another probe or face, is an error of the reading.
- **`start only`** keys (`newrun`, `ic-format`, `decomposition-map`) serve the start of the run. A reading leaves them as they were, whatever value of its rule the file writes. A value that does not read, or is out of its rule, is still an error of the reading, as for every key. In particular, `newrun = false` written during the run, to prepare a restart, does nothing to the run.
- A key that the file leaves out keeps its value.

**Checks between keys.** The checks that the set-up makes between keys are made again on the values read. Each of these is an error of the reading, as it is at the start:

- `riemann-options-Mco = 0` with a low-Mach Riemann solver (`AUSM+M`, `HLLC+Chen`, `LMRoe`);
- `schmidt = 0` with more than one species in a viscous run without `INPUT/diffusion.dat`;
- with the multirate integrator, a `cfl` above its bound, or `cfl-rise-threshold` above 0 ([Multirate](../advanced/multirate.md#limits-on-cfl-and-vnn));
- residual smoothing switched on in a run started without it. It is on with `irs = true` or `irs-beta` above 0, at the start and at every reading ([Residual smoothing](../advanced/residual-smoothing.md)). Its work arrays exist only when it was on at the start.

## Where to look next

- [Parameter Registry](../reference/registry.md): all keys, defaults, allowed values, and runtime classifications.
- [Input file guide](index.md): the keys of each section, with the rules that go with them.
- [Multigrid](../advanced/multigrid.md): grid levels and FAS cycle settings.
- [Multirate time stepping](../advanced/multirate.md): local time-stepping parameters and restrictions.
