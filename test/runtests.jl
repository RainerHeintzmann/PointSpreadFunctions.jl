using Test
using FFTW   # the FFT library for the tests (the package itself only uses AbstractFFTs)

using PointSpreadFunctions
using NDTools

sz = (128,128,128)
csz = (32,32,32)
sampling=(0.100,0.100,0.150)

function ctr_test(dat1, dat2, rtol=0.01)
    isapprox(select_region(dat1, new_size=csz), select_region(dat2, new_size=csz), rtol=rtol)
end

function compare_asfs(sz, pp, sampling; noRW=false)
    @time a_prop = apsf(PointSpreadFunctions.MethodPropagate, sz, pp, sampling=sampling);
    @time a_sincR = apsf(PointSpreadFunctions.MethodSincR, sz ,pp, sampling=sampling);
    @time a_shell = apsf(PointSpreadFunctions.MethodShell, sz, pp, sampling=sampling);  # fast
    @time a_iter = apsf(PointSpreadFunctions.MethodPropagateIterative, sz ,pp, sampling=sampling);
    @time a_czt = apsf(PointSpreadFunctions.MethodCZT, sz ,pp, sampling=sampling);

    sz_big = (512,512,128)
    @time a_prop2 = NDTools.select_region(apsf(PointSpreadFunctions.MethodPropagate, sz_big,pp, sampling=sampling), new_size=sz);
    @test ctr_test(a_prop, a_iter, 0.05)
    @test ctr_test(a_iter, a_sincR, 0.15)
    @test ctr_test(a_iter, a_shell, 0.1)
    @test ctr_test(a_iter, a_prop2, 0.1)
    if (noRW) return end
    @time a_RW = apsf(PointSpreadFunctions.MethodRichardsWolf, sz, pp, sampling=sampling);
    @test ctr_test(a_iter, a_RW, 0.1)
    @test ctr_test(a_czt, a_RW, 0.1)   
    # @vt a_prop2 a_iter a_sincR  a_prop a_shell a_RW
    # mz = size(a_prop2,3)÷2+1; @vt ft2d(a_prop2[:,:,mz:mz,:]) ft2d(a_iter[:,:,mz:mz,:]) ft2d(a_sincR[:,:,mz:mz,:]) ft2d(a_prop[:,:,mz:mz,:]) ft2d(a_shell[:,:,mz:mz,:]) ft2d(a_RW[:,:,mz:mz,:])
    # mz = size(a_prop2,3)÷2+1; @vt ft2d(a_prop2) ft2d(a_iter) ft2d(a_sincR) ft2d(a_prop) ft2d(a_shell) ft2d(a_RW)
end

@testset "Compare various aPSFs" begin
    pp = PSFParams(pol=pol_scalar, aplanatic=aplanatic_illumination)
    compare_asfs(sz, pp, sampling)
    pp = PSFParams(pol=pol_scalar, aplanatic=aplanatic_detection)
    compare_asfs(sz, pp, sampling)
    pp = PSFParams(pol=pol_circ)
    compare_asfs(sz, pp, sampling)
    pp = PSFParams(pol=pol_x)
    compare_asfs(sz, pp, sampling)
    pp = PSFParams(pol=pol_y)
    compare_asfs(sz, pp, sampling)

    pp = PSFParams(pol=pol_radial)
    compare_asfs(sz, pp, sampling; noRW=true)
    pp = PSFParams(pol=pol_azimuthal)
    compare_asfs(sz, pp, sampling; noRW=true)
    pp = PSFParams(pol=pol_radial_annulus)
    compare_asfs(sz, pp, sampling; noRW=true)
    # pp = PSFParams(pol=(T, xy) -> pupil_annulus(T, xy) .* pol_radial(T, xy)) # already tested above
    # compare_asfs(sz, pp, sampling; noRW=true)
    pp = PSFParams(pol=(T, xy) -> pupil_apodize_hann(T, xy) .* pol_x(T, xy)) 
    compare_asfs(sz, pp, sampling; noRW=true)
    pp = PSFParams(pol=(T, xy) -> pupil_apodize_cos(T, xy) .* pol_x(T, xy)) 
    compare_asfs(sz, pp, sampling; noRW=true)
end

@testset "Richards & Wolf with aberrations" begin
    szab = (64,64,64)
    aberr = Aberrations([Zernike_VerticalAstigmatism, Zernike_HorizontalComa, Zernike_Spherical], [0.5, 0.4, 0.6])
    for pol in (pol_x, pol_y, pol_circ)
        pp_rw = PSFParams(0.5, 1.2, 1.33; pol=pol, method=PointSpreadFunctions.MethodRichardsWolf, aberrations=aberr)
        pp_it = PSFParams(pp_rw; method=PointSpreadFunctions.MethodPropagateIterative)
        a_rw = apsf(szab, pp_rw, sampling=(0.05,0.05,0.15))
        a_it = apsf(szab, pp_it, sampling=(0.05,0.05,0.15))
        @test isapprox(abs2.(a_rw), abs2.(a_it), rtol=0.05, atol=0.05*maximum(abs2.(a_it)))
    end
    # zero aberrations need to reproduce the rotationally symmetric version
    pp0 = PSFParams(0.5, 1.2, 1.33; pol=pol_x, method=PointSpreadFunctions.MethodRichardsWolf)
    pp0a = PSFParams(pp0; aberrations=Aberrations([Zernike_Spherical],[0.0]))
    @test apsf(szab, pp0, sampling=(0.05,0.05,0.15)) ≈ apsf(szab, pp0a, sampling=(0.05,0.05,0.15)) rtol=1e-4
end

ct = sz[1].÷2+1
pb = 86
@testset "vectorial pupil" begin
    ppv = PSFParams(pol=pol_x)
    pupil = pupil_xyz(sz, ppv, sampling)
    @test imag(pupil[ct,ct,1,1]) < 1e-8
    @test real(pupil[ct,ct,1,1]) > 1
    @test abs(pupil[ct,ct,1,2]) < 1e-8
    @test abs(pupil[pb,pb,1,2]) > 1
    @test abs(pupil[ct,pb,1,2]) < 1e-6
    @test abs(pupil[pb,ct,1,2]) < 1e-6
    @test abs(pupil[ct,ct,1,3]) < 1e-6
    @test abs(pupil[ct,pb,1,3]) < 1e-6
    @test abs(pupil[pb,ct,1,3]) > 1
end

@testset "confocal PSF" begin
    sampling = (0.04,0.04,0.120)
    sz = (128,128,128)
    pp_em = PSFParams(0.5,1.3,1.52; mode=ModeConfocal);
    pp_ex = PSFParams(pp_em; λ=0.488, aplanatic=aplanatic_illumination);
    pinhole = 0.001
    @time pc = psf(sz,pp_em; pp_ex=pp_ex, pinhole=pinhole, sampling=sampling);
    @time pc_open = psf(sz,pp_em; pp_ex=pp_ex, pinhole=5.0, sampling=sampling);
    @time pc_open2 = psf(sz,pp_em; pp_ex=pp_ex, pinhole=5.0, sampling=sampling, use_resampling=false);

    pp_em = PSFParams(0.5,1.3,1.52; mode=ModeWidefield);
    pw_em = psf(sz,pp_em; sampling=sampling);
    pp_ex = PSFParams(pp_em; λ=0.488, aplanatic=aplanatic_illumination);
    pw_ex = psf(sz,pp_ex; sampling=sampling);
    pc2 = pw_ex .* pw_em
    # check if the confocal calculations agree for a very small pinhole
    @test isapprox(pc ./ sum(pc), pc2./sum(pc2); rtol=0.05)
    @test isapprox(pc ./ maximum(pc), pc2./maximum(pc2); rtol=0.01)
    # test if the pinhole normalization is correct. For a very large pinhole the PSF is an excitation WF PSF
    @test ctr_test(pc_open2, pw_ex, 0.15)
    @test ctr_test(pc_open, pw_ex, 0.15)
end

@testset "lightsheet PSF" begin
    sz = (64,64,64)
    pp_em = PSFParams(0.5,0.9,1.33; mode=ModeLightsheet);
    pp_ex = PSFParams(0.488, 0.2, 1.33);
    p_lightsheet1 = psf(sz, pp_em; pp_ex=pp_ex, sampling=(0.040,0.040,0.100), dynamically_scanned=true);
    p_lightsheet2 = psf(sz, pp_em; pp_ex=pp_ex, sampling=(0.040,0.040,0.100), dynamically_scanned=false);
    p_lightsheetg = psf(sz, pp_em; sampling=(0.040,0.040,0.100), sigma_z=1.0);

    @test size(p_lightsheet1) == sz
    @test size(p_lightsheet2) == sz
    @test size(p_lightsheetg) == sz
    @test p_lightsheet1[33,33,33] > p_lightsheet2[33,33,33]
    @test p_lightsheetg[33,33,33] > p_lightsheet1[33,33,33]
    @test p_lightsheetg[33,33,33] > p_lightsheetg[33,33,30]

    # non-cubic size and sampling, coarse but Nyquist-sampled for the light-sheet PSF: the resampled
    # and the direct calculation agree with detection × excitation computed without any resampling
    nrm(h) = h ./ sum(h)
    relerr(a, b) = sqrt(sum(abs2, nrm(a) .- nrm(b)) / sum(abs2, nrm(b)))
    sz2, s2 = (64, 48, 32), (0.08, 0.08, 0.25)
    pp_em2 = PSFParams(0.58, 1.1, 1.33; mode=ModeLightsheet)
    w = dropdims(sum(abs2, apsf(sz2, PSFParams(pp_em2; mode=ModeWidefield); sampling=s2); dims=4); dims=4)
    ex = dropdims(sum(abs2, apsf((sz2[3], 1, sz2[1]), pp_ex; sampling=(s2[3], s2[2], s2[1])); dims=4); dims=4)
    ref = w .* permutedims(ex, (3, 2, 1))
    @test relerr(psf(sz2, pp_em2; pp_ex=pp_ex, sampling=s2), ref) < 0.02
    @test relerr(psf(sz2, pp_em2; pp_ex=pp_ex, sampling=s2, use_resampling=false), ref) < 1e-5
    # the Gaussian sheet multiplies the widefield PSF
    z = ((1:sz2[3]) .- (sz2[3] ÷ 2 + 1)) .* s2[3]
    @test psf(sz2, pp_em2; sampling=s2, sigma_z=0.6) ≈
          psf(ModeWidefield, sz2, pp_em2; sampling=s2) .* reshape(exp.(-z .^ 2 ./ (2 * 0.6^2)), 1, 1, :)
end

@testset "ISM PSF" begin
    sampling = (0.04,0.04,0.120)
    sz = (128,128,128)
    pp_em = PSFParams(0.5,1.3,1.52; mode=ModeISM);
    pp_ex = PSFParams(pp_em; λ=0.488, aplanatic=aplanatic_illumination);
    pinhole = 0.001
    @time p_ism = psf(sz,pp_em; pp_ex=pp_ex, pinhole=pinhole, sampling=sampling);
    pp_em_conf = PSFParams(0.5,1.3,1.52; mode=ModeConfocal);
    @time p_conf = psf(sz,pp_em_conf; pp_ex=pp_ex, pinhole=pinhole, sampling=sampling);
    # @test ctr_test(p_ism[13], p_conf, 0.0001)
    @test isapprox(p_ism[13], p_conf; rtol=0.000001)
end

@testset "Two-Photon PSF" begin
    sampling = (0.04,0.04,0.120)
    sz = (128,128,128)
    pp_ex = PSFParams(0.800,1.3,1.52; aplanatic=aplanatic_illumination, mode=Mode2Photon);
    @time p_2p = psf(sz,pp_ex; sampling=sampling);
    pp_ex = PSFParams(0.800,1.3,1.52; mode=ModeWidefield, aplanatic=aplanatic_illumination);
    @time p_wf = psf(sz,pp_ex; sampling=sampling);
    # @test ctr_test(p_ism[13], p_conf, 0.0001)
    @test isapprox(p_2p, abs2.(p_wf); rtol=0.000001)

    # with a pinhole (before: an unsupported keyword error): the squared excitation times the emission
    pp_ex2 = PSFParams(0.800,1.3,1.52; aplanatic=aplanatic_illumination, mode=Mode2Photon)
    pp_em = PSFParams(0.5,1.3,1.52)
    sz2 = (64,64,64)
    p_2pc = psf(sz2, pp_ex2; pp_em=pp_em, pinhole=0.001, sampling=sampling)
    ref = abs2.(psf(sz2, PSFParams(pp_ex2; mode=ModeWidefield); sampling=sampling)) .* psf(sz2, pp_em; sampling=sampling)
    @test isapprox(p_2pc ./ sum(p_2pc), ref ./ sum(ref); rtol=0.05)
    @test_throws ErrorException psf(sz2, pp_ex2; pinhole=1.0, sampling=sampling)   # pp_em missing
    # the excitation modifier is applied once (before: twice, i.e. h_ex^4 for modify_square), also for an open pinhole
    pp_c = PSFParams(0.5,1.3,1.52; mode=ModeConfocal)
    pc_sq = psf(sz2, pp_c; pp_ex=PSFParams(pp_ex2; mode=ModeWidefield), pinhole=0.001, sampling=sampling, ex_modifier=modify_square)
    @test isapprox(pc_sq ./ sum(pc_sq), ref ./ sum(ref); rtol=0.05)
    pc_open = psf(sz2, pp_c; pp_ex=PSFParams(pp_ex2; mode=ModeWidefield), pinhole=Inf, sampling=sampling, ex_modifier=modify_square)
    w_ex = psf(sz2, PSFParams(pp_ex2; mode=ModeWidefield); sampling=sampling)
    @test isapprox(pc_open ./ sum(pc_open), abs2.(w_ex) ./ sum(abs2.(w_ex)); rtol=0.05)
end

@testset "4Pi PSF" begin
    sampling = (0.04,0.04,0.04)
    sz = (128,128,128)
    pp_em = PSFParams(0.5,1.3,1.52; mode=Mode4Pi, pol=pol_x);
    pp_ex = PSFParams(0.800,1.3,1.52; aplanatic=aplanatic_illumination, mode=Mode4Pi, pol=pol_x);
    @time p_4pi = psf(sz,pp_ex; pp_em=pp_em, sampling=sampling, pinhole=2.0, ex_modifier=PointSpreadFunctions.modify_ident);
    @test isapprox(sum(p_4pi[:,:,64]), 2.1654, rtol=0.01)
end

@testset "spinning disk PSF" begin
    sz = (96, 96, 64); s = (0.04, 0.04, 0.12)
    pp_em = PSFParams(0.52, 1.4, 1.518; mode=ModeSpinningDisk)
    pp_ex = PSFParams(pp_em; λ=0.488, aplanatic=aplanatic_illumination)
    nrm(h) = h ./ sum(h)
    relerr(a, b) = sqrt(sum(abs2, nrm(a) .- nrm(b)) / sum(abs2, nrm(b)))
    sdpsf(disk; kw...) = psf(sz, pp_em; pp_ex=pp_ex, disk=disk, magnification=100, sampling=s, kw...)
    # a tiny pinhole without neighbours is a confocal PSF with a tiny pinhole (h_ex · h_em)
    tiny = SpinningDisk(pinhole_diameter=0.5, pinhole_pitch=1e6)
    @test relerr(sdpsf(tiny), psf(sz, PSFParams(pp_em; mode=ModeConfocal); pp_ex=pp_ex,
                                  pinhole=0.005 / (1.22 * 0.52 / 1.4), sampling=s)) < 1e-3
    # finite pinhole, no crosstalk: the camera sees the emission, so the pinhole blurs the excitation
    d = SpinningDisk(pinhole_diameter=50.0, pinhole_pitch=253.0)
    h_none = sdpsf(d; crosstalk=:none)
    P = PointSpreadFunctions
    pex, pem = P._ex_em_widefield(sz, pp_ex, pp_em, s)
    pin = Float32.(P.rr((96, 96); scale=(0.04, 0.04)) .<= 0.25)          # 0.5 µm pinhole in the sample
    ref = pem .* P.irfft2d(P.rfft2d(pex) .* P.rfft2d(P.ifftshift(pin)), 96)
    @test relerr(h_none, ref) < 0.02
    # crosstalk: in focus nearly nothing, out of focus between "none" and "uniform"
    h_ex, h_un = sdpsf(d), sdpsf(d; crosstalk=:uniform)
    @test maximum(h_ex) / maximum(h_none) < 1.01
    ps(h) = vec(sum(h; dims=(1, 2))) ./ sum(h[:, :, 33])
    @test ps(h_none)[43] < ps(h_ex)[43] < ps(h_un)[43]
    # with many pinholes within R the exact neighbours carry the same total excitation as their mean
    # density (with few, the exact one is lower: no pinholes inside the pitch, the "hard core")
    dense = SpinningDisk(pinhole_diameter=10.0, pinhole_pitch=50.0)
    f, dc = P._sd_fourier_factor(Float32, 96, 96, 0.04, 0.04, dense, 100; with_pinhole=false)
    fu, dcu = P._sd_fourier_factor(Float32, 96, 96, 0.04, 0.04, dense, 100; with_pinhole=false, crosstalk=:uniform)
    @test f[1, 1] + dc ≈ fu[1, 1] + dcu rtol = 0.05
    f, dc = P._sd_fourier_factor(Float32, 96, 96, 0.04, 0.04, d, 100; with_pinhole=false)
    @test f[1, 1] + dc < fu[1, 1] + dcu
    # a larger pitch (CSU-W1) gives less crosstalk; a hexagonal position list equals :hex
    @test ps(sdpsf(SpinningDisk(d; pinhole_pitch=500.0)))[43] < ps(h_ex)[43]
    nb = P._sd_neighbours(d, 800.0)
    @test sdpsf(SpinningDisk(d; layout=nb)) ≈ h_ex
    # presets, overrides
    @test spinning_disk_preset("Yokogawa CSU-W1 50um").pinhole_diameter == 50
    @test isempty(spinning_disk_preset("Yokogawa CSU-W1 50um"; pinhole_pitch=480.0).unverified)
    # optical reassignment: M = 1 through the reassignment sum equals the plain PSF; M = 0.5 is narrower
    @test relerr(P._sd_reassigned(Float32, pex, pem, 0.04, 0.04, d, 100, 1.0; n=200), h_ex) < 0.02
    function fwhm(h)
        l = h[:, 49, 33] ./ maximum(h[:, 49, 33])
        i = findfirst(>=(0.5), l)
        return 2 * (49 - (i - 1 + (0.5 - l[i-1]) / (l[i] - l[i-1]))) * 0.04
    end
    @test fwhm(sdpsf(SpinningDisk(d; reassignment=0.5))) < 0.85 * fwhm(h_ex)
    # 2-D
    @test size(psf((64, 64), pp_em; pp_ex=pp_ex, disk="Yokogawa CSU-X1", magnification=60, sampling=(0.04, 0.04))) == (64, 64)
end

@testset "2D vs. 3D" begin
    sampling = (0.04,0.04)
    sz = (128,128)
    pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodRichardsWolf, pol=pol_x);
    @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,1))[:,:,1]
    pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodPropagateIterative, pol=pol_x);
    @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,eps(eltype(sampling))))[:,:,1]
    pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodShell, pol=pol_x);
    @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,eps(eltype(sampling))))[:,:,1]
    pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodPropagate, pol=pol_x);
    @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,eps(eltype(sampling))))[:,:,1]
    # SincR is not supposed to work in 2D
    # pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodSincR, pol=pol_x);
    # @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,eps(eltype(sampling))))[:,:,1]
    pp = PSFParams(0.5,1.3,1.52; mode=ModeWidefield, method=PointSpreadFunctions.MethodCZT, pol=pol_x);
    @test psf(sz, pp; sampling=sampling) == psf((sz...,1),pp; sampling=(sampling...,eps(eltype(sampling))))[:,:,1]

    pp = PSFParams(0.5,1.3,1.52; mode=ModeConfocal, pol=pol_x);
    @test psf(sz, pp; pp_ex=pp, pinhole=1.0, sampling=sampling) == psf((sz...,1),pp; pp_ex=pp, pinhole=1.0, sampling=(sampling...,1))[:,:,1]
    @test psf((16,16,16), PSFParams(0.5,1.4,1.52); sampling=(0.05,0.05,0.05)) != 0 # to test for a bug in NDTools.select_region
end

@testset "undersampled intensity (no aliased resampling)" begin
    # NA 1.1 water at 0.14 µm: the intensity is undersampled (Nyquist 0.118 µm), the amplitude is not
    # (0.236 µm), but it would be on the twice coarser grid of the resampling trick (streaks, square rings).
    nrel(a, r) = (a = a ./ sum(a); r = r ./ sum(r); sqrt(sum(abs2, a .- r) / sum(abs2, r)))
    sz = (48, 48, 16)
    for (dx, f_expected) in ((0.14, 1), (0.26, 3))
        s = (dx, dx, 0.3)
        pp = PSFParams(0.52, 1.1, 1.33)
        @test !PointSpreadFunctions.resampling_ok(sz, pp, s)
        @test PointSpreadFunctions.xy_oversampling(sz, pp, s) == f_expected
        big = psf((3 .* sz[1:2]..., sz[3]), pp; sampling=(dx / 3, dx / 3, 0.3), use_resampling=false)
        ref = PointSpreadFunctions.point_sample_xy(big, 3, sz)
        a = psf(sz, pp; sampling=s)
        @test nrel(a, ref) < 0.03
        @test a ≈ permutedims(a, (2, 1, 3)) rtol=1e-3  # x/y symmetric, no streaks
    end
    # a Nyquist-sampled intensity still uses the resampling trick
    @test PointSpreadFunctions.resampling_ok(sz, PSFParams(0.52, 1.1, 1.33), (0.1, 0.1, 0.25))
end

return
