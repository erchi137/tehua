module ShearTransportOracle

using TOML

const ID="shear_transport_quench_reference"
const TARGET="shell_shear_suppressed_diffusivity"
const KB=1.380649e-23
const E=1.602176634e-19
const KINSEY="https://doi.org/10.1063/1.1920327"
const WALTZ="https://doi.org/10.1063/1.872847"
const CHANG_HINTON_BANANA="https://doi.org/10.1063/1.863934"
const CHANG_HINTON="https://doi.org/10.1063/1.865847"
const SUMMARY="Kinsey–Waltz weak-shear slope, twice-peak quench, four/eight shell consistency and the Chang–Hinton banana and Pfirsch–Schlüter limits, with a classical cylindrical limit at fixed magnetic pitch."
const PHYSICS="Broadband ion-scale growth quadrature with collisional damping, classical scattering and a circular, single-ion Chang–Hinton neoclassical transport floor."
const LIMITS="Finite-orbit width and orbit squeezing, surface shaping, Shafranov shift, impurity corrections, electron-specific transport, parallel velocity-gradient drive and nonlinear gyrokinetic saturation remain unquantified."
const TOROIDAL_CONTEXT=("safety_factor","inverse_aspect_ratio","major_radius")

# Mixing-length spectral weight integrated over a compact symmetric band
# (k=0 at the fastest growing scale). The dominant near-peak band plus a
# weak broad tail resolves mode-by-mode quenching. The tail fraction is a
# reduced spectral assumption, not an independent measurement.
function growth_weight(damping,steps)
    damping>=1 && return 0.0
    # Integrate on the support of the unstable modes. Splitting exactly at the
    # cutoff avoids smearing a near-quenched band across quadrature cells.
    stop=sqrt(1-damping)
    integrand(k)=(0.06+0.94*9(1-k)^8)*((1-damping)-k^2)
    h=stop/steps
    total=integrand(0.0)
    for i in 1:steps-1
        total+=(isodd(i) ? 4 : 2)*integrand(i*h)
    end
    total*h/3
end

function chang_hinton(q,epsilon,major,vthermal,collision)
    0<epsilon<1 && q>0 && major>0 || throw(DomainError((q,epsilon,major),"invalid toroidal orbit geometry"))
    # Use the thermal-speed gyroradius, sqrt(2kTi/mi)/Omega. The
    # transit collisionality equals nu_star * epsilon^(3/2).
    transit=collision*q*major/vthermal
    eps32=epsilon*sqrt(epsilon)
    g1=1+1.5epsilon^2
    # (g1 - sqrt(1-epsilon^2))/epsilon^2 without cancellation on axis.
    metric_difference=1.5+inv(1+sqrt(1-epsilon^2))
    banana_plateau=q^2*(0.66+1.88sqrt(epsilon)-1.54epsilon)*g1/
        (eps32+1.03sqrt(transit*eps32)+0.31transit)
    pfirsch_schluter=q^2*0.59transit*metric_difference/(1+0.74transit)
    (;banana_plateau,pfirsch_schluter)
end

function cell(te,ti,B,gb,shear,rate,mi,zi,magnetic_shear,collisionality,q,epsilon,major,steps)
    all(v->isfinite(v) && v>0,(te,ti,B,rate,mi,zi)) && gb>=0 && collisionality>=0 ||
        throw(DomainError((te,ti,B,gb,collisionality),"local transport outside its physical domain"))
    geometry=1+magnetic_shear^2/4
    baseline_rate=rate*sqrt(KB*(te+ti)/mi)
    damping=geometry*collisionality
    damping<1 || throw(DomainError(damping,"unsheared growth band is collisionally stable"))
    active=growth_weight(damping+geometry*abs(shear)/(2baseline_rate),steps)/growth_weight(damping,steps)
    collision=collisionality*baseline_rate
    gyro=zi*E*B/mi
    classical=KB*ti/mi*collision/(gyro^2+collision^2)
    neoclassical=if major===nothing
        0.0
    else
        vthermal=sqrt(2KB*ti/mi)
        terms=chang_hinton(q,epsilon,major,vthermal,collision)
        (vthermal/gyro)^2*collision*(terms.banana_plateau+terms.pfirsch_schluter)
    end
    floor=min(gb,classical+neoclassical)
    floor+(gb-floor)*active
end

function solve(x;steps=1024)
    bound=count(k->haskey(x,k),TOROIDAL_CONTEXT)
    bound in (0,3) || throw(ArgumentError("Chang–Hinton requires the complete toroidal orbit context"))
    args=(x["te"],x["ti"],x["B"],x["gb"],x["shear"],x["rate"],x["mi"],x["zi"],
        get(x,"magnetic_shear",0.0),x["collisionality"],(get(x,k,nothing) for k in TOROIDAL_CONTEXT)...)
    fine=cell.(args...,steps)
    coarse=cell.(args...,steps÷2)
    residual=maximum(abs(a-b)/max(abs(a),abs(b),eps()) for (a,b) in zip(fine,coarse))
    (;value=fine,residual)
end

function self_benchmark()
    w(r)=growth_weight(r/2,4096)/growth_weight(0,4096)
    slope=(w(1e-4)-1)/1e-4
    q=range(0,3;length=61)
    monotone=all(<=(0),diff(w.(q)))
    # The four measured surfaces are included exactly in the eight-surface
    # probe, so this isolates dependence on the owning array length.
    test_points(r)=Dict{String,Any}("te"=>1e7 .* (1 .+ r),"ti"=>1.2e7 .* (1 .- r./2),
        "B"=>4.0,"gb"=>3 .- r,"shear"=>1e4 .* (1 .+ r),"rate"=>0.3,"mi"=>4.15e-27,"zi"=>1.0,
        "magnetic_shear"=>r,"collisionality"=>0.05 .* (1 .+ r),"safety_factor"=>1.2 .+ r,
        "inverse_aspect_ratio"=>0.2 .* (0.25 .+ r),"major_radius"=>4.0)
    coarse=collect(0.125:0.25:0.875)
    fine=collect(0.0:0.125:0.875)
    a,b=solve(test_points(coarse)),solve(test_points(fine))
    mesh=maximum(abs.(a.value .- b.value[2:2:end]))
    slope_error=abs(slope/(-0.5)-1)
    zero=solve(merge(test_points(coarse),Dict("shear"=>0.0))).value
    asymptote=solve(merge(test_points(coarse),Dict("shear"=>1e12))).value
    aspect0,q0,R0,v0=0.2,1.6,4.0,3e5
    banana=chang_hinton(q0,aspect0,R0,v0,1e-16v0/(q0*R0))
    banana_limit=q0^2*(0.66+1.88sqrt(aspect0)-1.54aspect0)*(1+1.5aspect0^2)/aspect0^1.5
    banana_error=abs((banana.banana_plateau+banana.pfirsch_schluter)/banana_limit-1)
    ps=chang_hinton(q0,aspect0,R0,v0,1e8v0/(q0*R0))
    ps_limit=q0^2*(0.59/0.74)*((1+1.5aspect0^2)-sqrt(1-aspect0^2))/aspect0^2
    ps_error=abs((ps.banana_plateau+ps.pfirsch_schluter)/ps_limit-1)
    # Fixed helical pitch epsilon/q and shell radius represent the same
    # cylinder as R grows, keeping the poloidal field finite in the limit.
    cylindrical=(te=1e7,ti=1.2e7,B=4.0,gb=3.0,shear=1e12,rate=0.3,mi=4.15e-27,zi=1.0,s=0.0,nu=0.05)
    classical=cell(values(cylindrical)...,nothing,nothing,nothing,4096)
    errors=[abs(cell(values(cylindrical)...,q0*e/aspect0,e,R0*aspect0/e,4096)/classical-1) for e in (1e-3,1e-5,1e-7)]
    passed=slope_error<0.05 && w(0)==1 && w(2)==0 && monotone && iszero(mesh) &&
        zero≈test_points(coarse)["gb"] && all(>(0),asymptote) && all(asymptote .< a.value) &&
        banana_error<1e-6 && ps_error<1e-6 && all(<(0),diff(errors)) && last(errors)<1e-9
    Dict{String,Any}("status"=>passed ? "passed" : "failed",
        "benchmark_source"=>KINSEY,"reference_slope"=>-0.5,"computed_slope"=>slope,
        "slope_relative_error"=>slope_error,"quench_ratio"=>2.0,"four_eight_shell_common_surface_error"=>mesh,
        "quadrature_defect"=>max(a.residual,b.residual),"strong_shear_monotone"=>monotone,
        "chang_hinton_sources"=>[CHANG_HINTON_BANANA,CHANG_HINTON],"banana_limit_relative_error"=>banana_error,
        "pfirsch_schluter_limit_relative_error"=>ps_error,"fixed_pitch_classical_limit_relative_errors"=>errors)
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    ARGS==["--self-benchmark"] || error("usage: shear_transport_quench_reference.jl --self-benchmark")
    report=self_benchmark()
    TOML.print(report;sorted=true)
    exit(report["status"]=="passed" ? 0 : 1)
end

end
