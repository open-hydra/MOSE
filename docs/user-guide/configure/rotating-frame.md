# Rotating frame

`rotational-frame = rigid-body` in `[MOSE-Physics]` solves the equations in a frame that rotates at a constant angular velocity Ω, adding the Coriolis and centrifugal sources. The frame is described in [Rotating frame](../../theory/physics/rotating-frame.md); its keys are in `[MOSE-Rotating-Frame]`.

```ini
[MOSE-Physics]
rotational-frame = rigid-body

[MOSE-Rotating-Frame]
omega = 100.0
axis = 0.0 0.0 1.0
origin = 0.0 0.0 0.0
stationary-face-1 = 3 5
```

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `rotational-frame` | `none` | `rigid-body` or `none` | fixed |
| `omega` | 0.0 | Angular speed [rad/s] | taken |
| `axis` | `0.0 0.0 1.0` | Rotation axis direction (3 components) | taken |
| `origin` | `0.0 0.0 0.0` | Point on the rotation axis [m] | taken |
| `stationary-face-<n>` | — | `<block> <face>` of a wall at rest in the laboratory, numbered from 1 | fixed |

`stationary-face-<n>` is not listed in the registry. The axis and angular velocity (magnitude and direction) must be specified at initialization.

## Stationary walls

A wall at rest in the laboratory (a casing or a hub that does not turn) is listed as `stationary-face-<n> = <block> <face>`, numbered from 1. The walls `301` and `302` of that block face take it.

- The other records of that face may be of the types that never read whether their face is stationary, whose boundary condition is then the same as without the key: block connections, periodic and chimera faces (`101`, `102`, `200`, `201`), extrapolation (`400`), the ambient boundary (`407`), the mapped boundary (`410`) and unused faces (`0`). So a casing face that is a wall in part and a block connection in part can be stationary.
- The run stops at set-up when a stationary face:
    - covers a type that would take the velocity of the wall at rest in part only: the inviscid flux of a symmetry `300`, of the inlets and outlets `401`–`406`, `408` and `420`, and of the walls `103`, `104` and `502`–`505`;
    - has no wall `301` or `302`;
    - names a face with no record in `bc.txt`.
- The keys are counted from 1 up to the first one missing, at the start and at every reading: a key after a gap of the numbering is not read.

## Changing the frame during the run

When `input.ini` is read again (every `ini-diter` iterations):

- The `omega`, `axis` and `origin` read again replace those of the set-up in every term at once (the log of the run prints them): the Coriolis and centrifugal sources, the velocity of the stationary walls, of the inlets and of the far field, and the power of the torque file.
- The frame is taken at constant Ω between two readings: the force −ρ Ω̇ × r of a frame that speeds up is not modelled.
- A key that the file read again leaves out keeps its value, and so does its face.
- These are errors of the reading: a change of `rotational-frame`; a `stationary-face-<n>` that names another face, or one that the set-up does not have, or whose value does not read; an `axis` or `origin` that is not finite or does not read as numbers; an axis of zero length. With `ini-error = warn` (the default) a reading with an error is not taken and the frame goes on as it was; with `ini-error = stop` the run stops ([validation rules](input-validation.md#errors-of-a-reading-during-the-run)).

The rotating frame is not supported by the [multirate integrator](../advanced/multirate.md#scope).
