# PointSpreadFunction calculation

```@docs
PointSpreadFunctions.psf
PointSpreadFunctions.apsf
```

## Spinning-disk microscopy

`psf(ModeSpinningDisk, ...)` models a spinning (Nipkow) disk, including the crosstalk through neighbouring
pinholes and optical photon reassignment (SoRa). The disk geometry is a `SpinningDisk`, e.g. one of the presets
of common commercial systems (`spinning_disk_preset`, `SPINNING_DISK_PRESETS`).

```@docs
PointSpreadFunctions.SpinningDisk
PointSpreadFunctions.spinning_disk_preset
PointSpreadFunctions.SPINNING_DISK_PRESETS
```

## Excitation Modifications

These excitation modifications will be applied to incorporate the photophysics of the excitation process.
This is particularly relevant for non-linear excitation effects such as exploited in two-photon excitation `modify_square`
or stimulated emission depletion (STED) `modify_STED_exp`, `modify_STED_hyper`.

```@docs
PointSpreadFunctions.modify_ident
PointSpreadFunctions.modify_square
PointSpreadFunctions.modify_STED_exp
PointSpreadFunctions.modify_STED_hyper
```
