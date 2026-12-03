# Spinning-disk (Nipkow disk) confocal PSFs, including pinhole crosstalk and optical photon
# reassignment (SoRa). See `psf(ModeSpinningDisk, ...)` for the model.

"""
    SpinningDisk(; name="", pinhole_diameter, pinhole_pitch, layout=:hex, excitation=:point,
                 reassignment=1.0, source="", unverified=Symbol[])

Geometry of a spinning (Nipkow) pinhole disk, in µm *on the disk* (divided by the magnification
between sample and disk to get sample coordinates). Presets: `spinning_disk_preset(name)`, see
`SPINNING_DISK_PRESETS`. A preset can be modified: `SpinningDisk(d; pinhole_pitch=300.0)`.

+ `pinhole_diameter`: diameter of each (circular) pinhole.
+ `pinhole_pitch`:    nearest-neighbour distance of the pinholes. Sets the crosstalk.
+ `layout`:           local arrangement of the pinholes: `:hex` (hexagonal), `:square`, or a vector of
                      `(x, y)` neighbour positions (µm on the disk, relative to one pinhole, without (0,0)).
                      Since the disk rotates in front of a fixed field point, the local pattern is averaged
                      over all orientations (`rotation_average=true` in `psf`), so only the neighbour
                      distances matter (Yokogawa's constant-pitch spirals are locally close to `:hex`).
+ `excitation`:       how a pinhole is lit:
    + `:point`   (microlens disks: Yokogawa CSU, Andor Dragonfly, Revvity Opera Phenix): each microlens
                 focuses the laser coherently into its pinhole; through the objective this is a diffraction-
                 limited spot, i.e. a point source. An underfilled objective pupil (microlens NA below the
                 objective's image-side NA) is a smaller excitation NA in `pp_ex`.
    + `:pinhole` (disks without per-pinhole focusing, e.g. CrestOptics X-Light, whose microlens input only
                 homogenises the field): the whole pinhole is lit uniformly (incoherent approximation).
    + a number:  diameter (µm on the disk) of a uniformly lit spot, e.g. a microlens focus larger than
                 diffraction-limited.
+ `reassignment`:     optical photon reassignment factor M (detected light inside a pinhole is contracted by M
                      around the pinhole centre; SoRa: M ≈ 0.5). `1.0`: none.
+ `source`:           where the numbers come from.
+ `unverified`:       fields whose values are not confirmed by a datasheet (a warning names them).
"""
Base.@kwdef struct SpinningDisk
    name::String = ""
    pinhole_diameter::Float64
    pinhole_pitch::Float64
    layout::Union{Symbol,Vector{NTuple{2,Float64}}} = :hex
    excitation::Union{Symbol,Float64} = :point
    reassignment::Float64 = 1.0
    source::String = ""
    unverified::Vector{Symbol} = Symbol[]
end

function SpinningDisk(d::SpinningDisk; kw...)
    f = Dict{Symbol,Any}(n => getfield(d, n) for n in fieldnames(SpinningDisk))
    # changed fields count as given by the user (no longer unverified)
    f[:unverified] = setdiff(d.unverified, keys(kw))
    merge!(f, Dict{Symbol,Any}(kw))
    return SpinningDisk(; f...)
end

"""
    SPINNING_DISK_PRESETS

Disk geometries of common spinning-disk systems (`spinning_disk_preset(name)`). The magnification between
sample and disk (objective, and any magnification *before* the disk) is passed to `psf` separately; a
magnification after the disk (e.g. SoRa's 2.8×/4×) only changes the camera sampling.
Values marked `unverified` are best guesses that need confirmation (manufacturer datasheets); every value
can be overridden.
"""
const SPINNING_DISK_PRESETS = Dict{String,SpinningDisk}(
    "Yokogawa CSU-X1" => SpinningDisk(name="Yokogawa CSU-X1 (also CSU-10/22)", pinhole_diameter=50.0,
        pinhole_pitch=253.0, excitation=:point,
        source="literature: 50 µm pinholes, 253 µm pitch, microlens-enhanced dual disk",
        unverified=[:pinhole_pitch]),
    "Yokogawa CSU-W1 50um" => SpinningDisk(name="Yokogawa CSU-W1, 50 µm disk", pinhole_diameter=50.0,
        pinhole_pitch=500.0, excitation=:point,
        source="Yokogawa: 50 µm pinhole diameter; pitch increased vs. CSU-X1 to reduce crosstalk",
        unverified=[:pinhole_pitch]),
    "Yokogawa CSU-W1 25um" => SpinningDisk(name="Yokogawa CSU-W1, 25 µm disk", pinhole_diameter=25.0,
        pinhole_pitch=500.0, excitation=:point,
        source="Yokogawa: 25 µm pinhole diameter; pitch as the 50 µm disk",
        unverified=[:pinhole_pitch]),
    "Yokogawa CSU-W1 SoRa" => SpinningDisk(name="Yokogawa CSU-W1 SoRa (Evident IXplore SpinSR)", pinhole_diameter=50.0,
        pinhole_pitch=500.0, excitation=:point, reassignment=0.5,
        source="Azuma & Kei, Opt. Express 23, 15003 (2015): microlenses on the pinhole disk halve the emission spot (M = 0.5)",
        unverified=[:pinhole_diameter, :pinhole_pitch, :reassignment]),
    "CrestOptics X-Light V3" => SpinningDisk(name="CrestOptics X-Light V3 (Nikon, Evident)", pinhole_diameter=50.0,
        pinhole_pitch=250.0, excitation=:pinhole,
        source="CrestOptics/Nikon: standard 50 µm disk (40/60/70 µm options); microlens input only homogenises the field",
        unverified=[:pinhole_pitch]),
    "CrestOptics CICERO" => SpinningDisk(name="CrestOptics CICERO (Nikon, Evident)", pinhole_diameter=50.0,
        pinhole_pitch=250.0, excitation=:pinhole,
        source="no published disk geometry found",
        unverified=[:pinhole_diameter, :pinhole_pitch, :excitation]),
    "Revvity Opera Phenix" => SpinningDisk(name="Revvity Opera Phenix (Plus), Synchrony optics", pinhole_diameter=50.0,
        pinhole_pitch=500.0, excitation=:point,
        source="Revvity: microlens-enhanced Nipkow disk with an enlarged pinhole distance; no published geometry",
        unverified=[:pinhole_diameter, :pinhole_pitch]),
    "Andor Dragonfly 40um" => SpinningDisk(name="Andor Dragonfly, 40 µm disk", pinhole_diameter=40.0,
        pinhole_pitch=250.0, excitation=:point,
        source="Andor: 40 µm and 25 µm pinhole disks, microlens-enhanced",
        unverified=[:pinhole_pitch]),
    "Andor Dragonfly 25um" => SpinningDisk(name="Andor Dragonfly, 25 µm disk", pinhole_diameter=25.0,
        pinhole_pitch=250.0, excitation=:point,
        source="Andor: 40 µm and 25 µm pinhole disks, microlens-enhanced",
        unverified=[:pinhole_pitch]),
)

const _sd_warned = Set{String}()

"""
    spinning_disk_preset(name; kw...) -> SpinningDisk

A preset of `SPINNING_DISK_PRESETS` (`kw...` overrides fields, e.g. `pinhole_pitch=300.0`).
"""
function spinning_disk_preset(name::AbstractString; kw...)
    haskey(SPINNING_DISK_PRESETS, name) ||
        error("Unknown spinning disk \"$name\". Known: $(join(sort(collect(keys(SPINNING_DISK_PRESETS))), ", ")).")
    d = SPINNING_DISK_PRESETS[name]
    return isempty(kw) ? d : SpinningDisk(d; kw...)
end

function _sd_warn_unverified(d::SpinningDisk)
    isempty(d.unverified) && return
    key = d.name * string(d.unverified)
    key in _sd_warned && return
    push!(_sd_warned, key)
    @warn "Spinning disk \"$(d.name)\": the values of $(join(d.unverified, ", ")) are not confirmed by a datasheet " *
          "(source: $(d.source)). Override them if you know the correct ones."
end

# Neighbour positions (µm on the disk) of one pinhole within `rmax` (µm on the disk), without (0,0).
function _sd_neighbours(d::SpinningDisk, rmax)
    p = d.pinhole_pitch
    d.layout isa Vector && return [q for q in d.layout if 0 < hypot(q...) <= rmax]
    n = ceil(Int, rmax / p) + 1
    pts = NTuple{2,Float64}[]
    for i in -n:n, j in -n:n
        (i == 0 && j == 0) && continue
        q = d.layout === :square ? (i * p, j * p) :
            d.layout === :hex ? (p * (i + j / 2), p * j * sqrt(3) / 2) :
            error("Unknown pinhole layout $(d.layout) (:hex, :square or a vector of positions).")
        hypot(q...) <= rmax && push!(pts, q)
    end
    return pts
end

# number density (pinholes per µm² on the disk) of the layout
function _sd_density(d::SpinningDisk)
    d.layout === :square && return 1 / d.pinhole_pitch^2
    return 2 / (sqrt(3) * d.pinhole_pitch^2)   # :hex, and the assumption for a given position list
end

# 2·J1(x)/x, the Fourier transform of a disc normalized to 1 at x = 0
_jinc1(x) = iszero(x) ? one(x) : 2 * besselj1(x) / x

# Spatial frequencies (cycles/µm) of the 2-D rfft grid of a (nx, ny) array with pixel sizes (sx, sy).
function _sd_kgrid(T, nx, ny, sx, sy)
    kx = T.((0:nx÷2) ./ (nx * sx))
    ky = T.(ifftshift(((0:ny-1) .- ny÷2) ./ (ny * sy)))
    return kx, reshape(ky, 1, :)
end

"""
    _sd_fourier_factor(T, nx, ny, sx, sy, disk, mag; ...) -> (factor, dc)

The rfft-domain factor (z-independent) that turns the Fourier transform of an excitation PSF plane into
the effective excitation E (see `psf(ModeSpinningDisk, ...)`), and the uniform far-field level `dc`
(added as `dc · H̃_ex(0)` at k = 0). `with_pinhole=false` leaves out the detection pinhole (used with
reassignment, where the pinhole integration is done explicitly).
"""
function _sd_fourier_factor(T, nx, ny, sx, sy, disk::SpinningDisk, mag; crosstalk=:exact, near_radius=nothing,
                            rotation_average=true, with_pinhole=true)
    a = disk.pinhole_diameter / mag / 2                 # pinhole radius in the sample (µm)
    kx, ky = _sd_kgrid(T, nx, ny, sx, sy)
    kr = sqrt.(kx .^ 2 .+ ky .^ 2)
    px_area = sx * sy
    # detection pinhole: Fourier transform of the disc (pixel units: its value at k=0 is its area in pixels)
    P = with_pinhole ? (π * a^2 / px_area) .* _jinc1.(T(2π * a) .* kr) : ones(T, size(kr))
    # excitation source per pinhole (normalized to an integral of 1)
    S = if disk.excitation === :point
        ones(T, size(kr))
    elseif disk.excitation === :pinhole
        _jinc1.(T(2π * a) .* kr)
    elseif disk.excitation isa Real
        _jinc1.(T(π * disk.excitation / mag) .* kr)
    else
        error("Unknown excitation $(disk.excitation) (:point, :pinhole or a spot diameter in µm).")
    end
    F = S .* P
    crosstalk === :none && return T.(F), zero(T)
    ρ = _sd_density(disk) * mag^2 * px_area             # pinholes per pixel in the sample
    dc = T(ρ * nx * ny)                                 # uniform level: ρ·Σf, as a DFT coefficient at k = 0
    crosstalk === :uniform && return T.(F), dc * F[1, 1]
    crosstalk === :exact || error("Unknown crosstalk $(crosstalk) (:exact, :uniform or :none).")
    # neighbours within R explicitly, the rest as uniform density (beyond R)
    R = something(near_radius, min(3 * disk.pinhole_pitch / mag, 0.45 * min(nx * sx, ny * sy)))
    nb = [q ./ mag for q in _sd_neighbours(disk, R * mag)]
    C = zeros(T, size(kr))
    if rotation_average
        # the disk rotates in front of the field point: average over all orientations (rings, J0)
        for q in nb
            C .+= besselj0.(T(2π * hypot(q...)) .* kr)
        end
    else
        for q in nb
            C .+= cos.(T(2π) .* (kx .* T(q[1]) .+ ky .* T(q[2])))  # (pairs ±q: real)
        end
    end
    JR = (π * R^2 / px_area) .* _jinc1.(T(2π * R) .* kr)
    return T.(F .* (1 .+ C .- T(ρ) .* JR)), dc * F[1, 1]
end

# Apply a k-domain factor (CPU array) to every plane of `h` (x, y, z): irfft2d(rfft2d(h) .* factor) + dc·Σh.
function _sd_apply(h, factor, dc)
    H = rfft2d(h)
    fac = similar(H, real(eltype(H)), size(factor))
    copyto!(fac, factor)
    E = H .* fac
    if !iszero(dc)
        E[1:1, 1:1, :] .+= dc .* H[1:1, 1:1, :]
    end
    return E
end

"""
    psf(::Type{ModeSpinningDisk}, sz::NTuple, pp_em::PSFParams; pp_ex, disk::SpinningDisk, magnification,
        sampling, crosstalk=:exact, rotation_average=true, near_radius=nothing, use_resampling=true,
        ex_modifier=modify_ident, reassign_points=nothing)

PSF of a spinning-disk (Nipkow) confocal microscope, averaged over the disk's scan.

# Model
With `h_ex`, `h_em` the widefield excitation and emission PSFs, `s_ex` the excitation source of one pinhole
(`disk.excitation`), `p` the pinhole and `r_j` the positions of the other pinholes relative to one of them,
    PSF(r, z) = h_em(r, z) · E(r, z),   E = h_ex ⊛ s_ex ⊛ p ⊛ [δ + Σ_{j≠0} δ(· − r_j)]
— the pattern enters only through its pair correlation, so it needs no periodic or rectangular grid.
Pinholes within `near_radius` (default 3 pitches, at most 45 % of the field) are placed exactly (averaged
over orientation: the disk rotates in front of a fixed field point); those beyond are a uniform density,
whose contribution is the fill factor (independent of z, exact in energy). All of it is one factor in 2-D
Fourier space per plane, so the cost is that of `ModeConfocal`.
`crosstalk=:uniform` (all neighbours as uniform density: confocal + fill factor × excitation, the quick
approximation) or `:none` (a single pinhole).

With `disk.reassignment = M < 1` (SoRa), the light detected through a pinhole is contracted by `M` around the
pinhole centre: PSF(r) = ∫ p(w) h_em(r + (1−M) w) E′(r − M w) dw (E′ as E without the detection pinhole),
summed over `reassign_points` (default ≈ 50) positions w in the pinhole. This includes the crosstalk light.

Assumptions: pinholes are mutually incoherent (multimode fibre / speckle averaging; interference of the
foci of neighbouring microlenses is neglected), the relay disk → camera is ideal, the exposure averages
over the disk's rotation.

# Parameters
+ `pp_em`, `pp_ex`: emission and excitation parameters (as for `ModeConfocal`).
+ `disk`:           the disk geometry, `SpinningDisk` or a preset name (`spinning_disk_preset`).
+ `magnification`:  between sample and disk: the objective's (for the tube lens it is specified for) times any
                    magnification before the disk. A magnification after the disk only changes the camera
                    sampling and does not enter here.
+ `sampling`:       pixel sizes (µm) of the result.

```julia-repl
julia> pp_em = PSFParams(0.52, 1.4, 1.518; mode=ModeSpinningDisk);
julia> pp_ex = PSFParams(pp_em; λ=0.488, aplanatic=aplanatic_illumination);
julia> h = psf((128,128,64), pp_em; pp_ex=pp_ex, disk="Yokogawa CSU-W1 50um", magnification=100, sampling=(0.04,0.04,0.1));
```
"""
function psf(::Type{ModeSpinningDisk}, sz::NTuple, pp_em::PSFParams; sampling=nothing, pp_ex=nothing, disk=nothing,
             magnification=nothing, crosstalk=:exact, rotation_average=true, near_radius=nothing,
             use_resampling=true, ex_modifier=modify_ident, reassign_points=nothing, return_amp=nothing)
    isnothing(pp_ex) && error("The named parameter `pp_ex` (excitation PSF parameters) is obligatory for a spinning-disk PSF.")
    isnothing(disk) && error("The named parameter `disk` (a `SpinningDisk` or a preset name) is obligatory for a spinning-disk PSF.")
    isnothing(magnification) && error("The named parameter `magnification` (between sample and disk) is obligatory for a spinning-disk PSF.")
    isnothing(sampling) && error("The named parameter `sampling` is obligatory for a spinning-disk PSF.")
    (!isnothing(return_amp) && return_amp) && error("A spinning-disk PSF cannot return an amplitude.")
    disk isa AbstractString && (disk = spinning_disk_preset(disk))
    _sd_warn_unverified(disk)

    T = pp_em.dtype
    sz3 = length(sz) < 3 ? (sz[1], sz[2], 1) : sz
    sampling3 = length(sampling) < 3 ? (sampling[1], sampling[2], one(sampling[1])) : sampling
    psf_ex, psf_em = _ex_em_widefield(sz, pp_ex, pp_em, sampling; use_resampling=use_resampling,
                                      ex_power=(ex_modifier === modify_square ? 2 : 1))
    psf_ex = reshape(ex_modifier(psf_ex), sz3)
    psf_em = reshape(psf_em, sz3)
    nx, ny = sz3[1], sz3[2]
    sx, sy = sampling3[1], sampling3[2]
    M = disk.reassignment
    res = if M == 1
        fac, dc = _sd_fourier_factor(T, nx, ny, sx, sy, disk, magnification; crosstalk=crosstalk,
                                     near_radius=near_radius, rotation_average=rotation_average)
        psf_em .* irfft2d(_sd_apply(psf_ex, fac, dc), nx)
    else
        _sd_reassigned(T, psf_ex, psf_em, sx, sy, disk, magnification, M; crosstalk=crosstalk,
                       near_radius=near_radius, rotation_average=rotation_average, n=reassign_points)
    end
    return length(sz) < 3 ? dropdims(res; dims=3) : res
end

# Sample positions (µm, sample) filling a disc of radius `a`: hexagonal grid, about `n` points.
function _sd_disc_points(a, n)
    step = a * sqrt(2π / (sqrt(3) * n))
    m = ceil(Int, a / step) + 1
    pts = NTuple{2,Float64}[]
    for i in -m:m, j in -m:m
        q = (step * (i + j / 2), step * j * sqrt(3) / 2)
        hypot(q...) <= a && push!(pts, q)
    end
    return pts
end

# Optical photon reassignment: Σ_w h_em(r + (1−M) w) · E′(r − M w) over positions w in the pinhole.
function _sd_reassigned(T, psf_ex, psf_em, sx, sy, disk, mag, M; n=nothing, kw...)
    nx, ny = size(psf_ex, 1), size(psf_ex, 2)
    fac, dc = _sd_fourier_factor(T, nx, ny, sx, sy, disk, mag; with_pinhole=false, kw...)
    E = _sd_apply(psf_ex, fac, dc)
    Hem = rfft2d(psf_em)
    kx, ky = _sd_kgrid(T, nx, ny, sx, sy)
    pts = _sd_disc_points(disk.pinhole_diameter / mag / 2, something(n, 50))
    w_area = T(π * (disk.pinhole_diameter / mag / 2)^2 / (sx * sy) / length(pts))   # pixels per point
    res = zero(psf_em)
    for w in pts
        # shift E′ by +M w and h_em by −(1−M) w: f(r − s) ↔ F(k)·exp(−2πi k·s)
        ph_e = cis.(T(-2π) .* (kx .* T(M * w[1]) .+ ky .* T(M * w[2])))
        ph_h = cis.(T(2π) .* (kx .* T((1 - M) * w[1]) .+ ky .* T((1 - M) * w[2])))
        pe = similar(E, size(ph_e)); copyto!(pe, ph_e)
        phh = similar(Hem, size(ph_h)); copyto!(phh, ph_h)
        res .+= irfft2d(Hem .* phh, nx) .* irfft2d(E .* pe, nx)
    end
    return res .* w_area
end
