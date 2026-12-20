module SOLFluidNeutralOracle

using TOML

const ID="sol_1d_fluid_neutral"
const TARGET="shell_sol_radiated_fraction"
const KB=1.380649e-23
const ME=9.1093837139e-31
const EV=1.602176634e-19
const CONDUCTION="https://doi.org/10.1002/ctpp.201900166"
const FLUID_BALANCE="https://doi.org/10.1088/1361-6587/ac9dbd"
const CHARGE_EXCHANGE="https://juser.fz-juelich.de/record/38224"
const REINKE="https://doi.org/10.1088/1741-4326/aa5145"
const POST="https://doi.org/10.1016/0022-3115(94)00453-6"
const SUMMARY="Spitzer–Härm conduction limit, independent Lengyel radiative integral, and mesh-resolved conduction, radiation and neutral momentum losses with a sonic-sheath boundary."
const SOLPS_FIXTURE=joinpath(@__DIR__,"..","..","models","oracles","solps_tcv150691.toml")
const PHYSICS="Field-aligned flux-limited conduction, temperature-dependent impurity radiation, linear flux tube expansion, cumulative neutral momentum attenuation, and a sonic sheath."
const LIMITS="Local to the supplied cooling spectrum and to one-dimensional conduction through radiative onset at target temperatures at or above 1 eV. Volumetric charge-exchange energy losses, hydrogen ionization and recombination, molecular dissociation, lateral transport, and a transported neutral inventory are outside the model."

function cooling(T,x,y)
    first(x)<=T<=last(x) || throw(DomainError(T,"temperature leaves the supplied cooling table"))
    j=min(searchsortedlast(x,T),length(x)-1)
    t=log(T/x[j])/log(x[j+1]/x[j])
    exp(muladd(t,log(y[j+1]/y[j]),log(y[j])))
end

function rk4(rhs,z,steps)
    h=1/steps
    for i in 0:steps-1
        x=i*h
        a=rhs(x,z)
        b=rhs(x+h/2,z .+ (h/2).*a)
        c=rhs(x+h/2,z .+ (h/2).*b)
        d=rhs(x+h,z .+ h.*c)
        z=z .+ (h/6).*(a .+ 2 .* b .+ 2 .* c .+ d)
    end
    z
end

function integrate(x,upstream_K,steps;conduction_limit=false)
    nu=x["ne"] isa Real ? x["ne"] : last(x["ne"])
    isfinite(nu) && nu>0 || throw(DomainError(nu,"upstream density must be positive"))
    p0=2nu*KB*upstream_K
    L,A0,A1=x["length"],x["upstream"],x["parallel_area"]
    conductivity=T->x["conductivity"]*(T/x["reference_t"])^2.5
    rad_span=x["rad_length"]
    optical_depth=x["neutral"]*x["cx"]*L*rad_span
    pressure(s)=p0/(1+optical_depth*s^(inv(rad_span)))
    function rhs(s,z)
        T,P=z
        T>0 && P>0 || throw(DomainError((T,P),"exhaust does not reach the sonic sheath with positive heat"))
        A=muladd(s,A1-A0,A0)
        n=pressure(s)/(2KB*T)
        q=P/A
        cap=x["flux_limit"]*n*KB*T*sqrt(KB*T/ME)
        fraction=conduction_limit ? 0.0 : q/cap
        fraction<1 || throw(DomainError(fraction,"conductive heat reaches free-streaming limit"))
        radiating=s==0 && rad_span==1 ? 1.0 : s^(inv(rad_span)-1)
        radiation=iszero(x["fz"]) ? 0.0 : A*L*radiating*n^2*x["fz"]*cooling(T,x["T"],x["L"])
        (-L*q/(conductivity(T)*(1-fraction)), -radiation, radiation)
    end
    T,P,radiation=rk4(rhs,(upstream_K,x["power"],0.0),steps)
    T>0 && P>0 || throw(DomainError((T,P),"nonpositive target state"))
    nt=pressure(1.0)/(4KB*T)
    cs=sqrt(2KB*T/x["mass"])
    sheath_heat=x["sheath"]*A1*nt*KB*T*cs
    balance=abs((x["power"]-P)-radiation)/x["power"]
    (;target_K=T,target_density=nt,target_power=P,sheath_heat,radiation,
        momentum_ratio=pressure(1.0)/p0,balance,residual=(P-sheath_heat)/x["power"])
end

function solve(x;steps=96)
    all(k->isfinite(x[k]) && x[k]>0,("length","upstream","parallel_area","conductivity","reference_t",
        "flux_limit","mass","sheath","rad_length")) || throw(ArgumentError("nonpositive SOL transport input"))
    all(k->isfinite(x[k]) && x[k]>=0,("neutral","cx","power")) && 0<=x["fz"]<1 && x["rad_length"]<=1 ||
        throw(ArgumentError("invalid impurity/recycling input"))
    T,C=x["T"],x["L"]
    length(T)==length(C)>=2 && all(>(0),diff(T)) && all(v->isfinite(v) && v>0,[T;C]) ||
        throw(ArgumentError("cooling table must be positive and ordered"))
    iszero(x["power"]) && return (value=0.0,residual=0.0,target_K=nothing,target_W=0.0,
        sheath_heat_W=0.0,radiation_W=0.0,momentum_ratio=inv(1+x["neutral"]*x["cx"]*x["length"]*x["rad_length"]),
        energy_defect=0.0)
    trial(t)=try
        integrate(x,t,steps)
    catch err
        err isa DomainError || rethrow()
        nothing
    end
    # Scan the warm, positive-power branch. Do not bracket across a
    # free-streaming, radiative-collapse or atomic-table domain failure.
    knots=exp.(range(log(first(T)),log(last(T)),length=90))
    a=last(T)
    ra=trial(a)
    bracket=nothing
    for b in reverse(knots[1:end-1])
        rb=trial(b)
        if ra!==nothing && rb!==nothing && ra.residual<=0<=rb.residual
            bracket=(b,a)
            break
        end
        if ra!==nothing && rb===nothing && ra.residual<0
            # A sonic solution can sit in a narrow interval just above the
            # free-streaming or radiation-collapse boundary. Locate a valid
            # opposite sign without ever treating an invalid run as a root.
            invalid,valid=b,a
            for _ in 1:32
                mid=(invalid+valid)/2
                rm=trial(mid)
                if rm===nothing
                    invalid=mid
                elseif rm.residual>=0
                    bracket=(mid,valid)
                    break
                else
                    valid=mid
                end
            end
            bracket===nothing || break
        end
        a,ra=b,rb
    end
    bracket===nothing && throw(DomainError(x["power"],"no bracketed warm sonic branch on the supplied table"))
    lo,hi=bracket
    for _ in 1:52
        mid=(lo+hi)/2
        r=trial(mid)
        r===nothing && throw(DomainError(mid,"branch crosses an invalid SOL state"))
        if abs(r.residual)<5e-11
            r.target_K*KB>=EV || throw(DomainError(r.target_K*KB/EV,"target below the one-dimensional 1 eV validity boundary"))
            r.balance<1e-10 || throw(DomainError(r.balance,"field-aligned power balance did not close"))
            return (value=r.radiation/x["power"],residual=max(abs(r.residual),r.balance),target_K=r.target_K,
                target_W=r.target_power,sheath_heat_W=r.sheath_heat,
                radiation_W=r.radiation,momentum_ratio=r.momentum_ratio,energy_defect=r.balance)
        end
        if r.residual>0
            lo=mid
        else
            hi=mid
        end
    end
    throw(DomainError((lo,hi),"sonic sheath shooting did not converge"))
end

function lengyel_cooling_integral(temperatures,cooling_values,lower,upper)
    # Integrate each log-affine table segment analytically in temperature
    # space. This quadrature shares no stepping or derivative code with RK4.
    setprecision(BigFloat,128) do
        total=zero(BigFloat)
        for i in 1:length(temperatures)-1
            a,b=BigFloat(temperatures[i]),BigFloat(temperatures[i+1])
            l,h=max(a,BigFloat(lower)),min(b,BigFloat(upper))
            l<h || continue
            c,d=BigFloat(cooling_values[i]),BigFloat(cooling_values[i+1])
            slope=log(d/c)/log(b/a)
            exponent=slope+BigFloat(1.5)
            ratio=log(h/l)
            width=iszero(exponent) ? ratio : expm1(exponent*ratio)/exponent
            total+=c*(l/a)^slope*l^BigFloat(1.5)*width
        end
        Float64(total)
    end
end

function solps_tube_report(tube)
    input=tube["parallel_inlet_W"]+tube["net_radial_input_W"]
    target=tube["parallel_target_W"]
    carbon=tube["carbon_radiation_W"]
    hydrogenic=tube["hydrogenic_radiation_W"]
    exchange=tube["charge_exchange_diagnostic_W"]
    remainder=input-carbon-target
    target_eV=tube["target_electron_temperature_eV"]
    nonpotential_input=input-tube["potential_inlet_W"]-tube["potential_net_radial_input_W"]
    nonpotential_target=target-tube["potential_target_W"]
    sheath_heat=tube["sheath_heat_transmission"]*target_eV*EV*tube["target_deuterium_ions_s"]
    adas_error=abs(tube["adas_carbon_radiation_W"]/carbon-1)
    amjuel_atom=tube["amjuel_atomic_ionization_excitation_W"]
    amjuel_rec=tube["amjuel_atomic_recombination_electron_W"]
    amjuel_molecule=tube["amjuel_molecular_destruction_electron_W"]
    report=Dict{String,Any}("radial_bin"=>tube["radial_bin"],"target_eV"=>target_eV,
        "net_input_W"=>input,"observed_target_W"=>target,"observed_carbon_radiation_W"=>carbon,
        "carbon_only_balance_target_W"=>input-carbon,"remaining_power_W"=>remainder,
        "remaining_fraction_of_net_input"=>remainder/input,"observed_hydrogenic_radiation_W"=>hydrogenic,
        "remaining_after_reported_radiation_W"=>remainder-hydrogenic,
        "charge_exchange_diagnostic_W"=>exchange,
        "remaining_after_radiation_and_cx_diagnostic_W"=>remainder-hydrogenic-exchange,
        "target_nonpotential_energy_W"=>nonpotential_target,"net_nonpotential_input_W"=>nonpotential_input,
        "amjuel_atomic_ionization_excitation_W"=>amjuel_atom,
        "amjuel_atomic_recombination_electron_W"=>amjuel_rec,
        "amjuel_molecular_destruction_electron_W"=>amjuel_molecule,
        "nonpotential_remainder_after_adas_amjuel_and_cx_W"=>
            nonpotential_input-nonpotential_target-tube["adas_carbon_radiation_W"]-exchange-amjuel_atom-amjuel_rec-amjuel_molecule,
        "target_sheath_heat_from_particle_flux_W"=>sheath_heat,
        "adas_carbon_on_solps_state_W"=>tube["adas_carbon_radiation_W"],
        "adas_carbon_on_solps_state_relative_error"=>adas_error)
    # Freeze the spatially averaged densities and put the net side power
    # at the inlet for this reduced comparison. No target diagnostic is an
    # input to the shooting problem. Eq. (5) is in eV, solver temperatures in K.
    reference=1e6
    conductivity=2000(KB/EV)*(reference*KB/EV)^2.5
    # Evaluate the Juel-4105 ground-state fit at the fixed reference 1 eV/u.
    energy=0.001
    cx=1e-20*3.2345*log(235.88/energy+2.3713)/(1+0.038371energy+3.8068e-6energy^3.5+1.1832e-10energy^5.4)
    x=Dict("ne"=>tube["upstream_electron_density_m3"],"length"=>tube["length_m"],
        "upstream"=>tube["inlet_area_m2"],"parallel_area"=>tube["target_area_m2"],
        "conductivity"=>conductivity,"reference_t"=>reference,"flux_limit"=>0.2,
        "mass"=>tube["mass_kg"],"sheath"=>tube["sheath_heat_transmission"],"rad_length"=>1.0,
        "fz"=>tube["volume_carbon_fraction"],"neutral"=>tube["mean_atomic_deuterium_density_m3"],
        "cx"=>cx,"power"=>nonpotential_input,"T"=>tube["equilibrium_cooling_temperature_K"],
        "L"=>tube["equilibrium_cooling_W_m3"])
    prediction=try
        solve(x;steps=512)
    catch err
        err isa DomainError || rethrow()
        return merge!(report,Dict("oracle_status"=>"unresolved","oracle_reason"=>sprint(showerror,err)))
    end
    predicted_eV=prediction.target_K*KB/EV
    merge!(report,Dict("oracle_status"=>"computed","oracle_target_eV"=>predicted_eV,
        "oracle_target_eV_relative_error"=>predicted_eV/target_eV-1,
        "oracle_sheath_heat_W"=>prediction.sheath_heat_W,"oracle_carbon_radiation_W"=>prediction.radiation_W,
        "oracle_carbon_relative_error"=>prediction.radiation_W/carbon-1,
        "oracle_momentum_ratio"=>prediction.momentum_ratio,"oracle_residual"=>prediction.residual))
end

function self_benchmark()
    # Classical constant-area Spitzer--Härm integral in the conduction
    # limit from section 3.1 of the published ASDEX Upgrade comparison.
    inputs=Dict{String,Any}("ne"=>3e19,"length"=>20.0,"upstream"=>1.0,"parallel_area"=>1.0,
        "conductivity"=>2000.0,"reference_t"=>1e6,"flux_limit"=>0.2,"mass"=>3.344e-27,
        "sheath"=>7.0,"rad_length"=>1.0,"fz"=>0.0,"neutral"=>0.0,"cx"=>0.0,"power"=>20e6)
    up=80EV/KB
    target=(up^3.5-3.5inputs["length"]*inputs["power"]*inputs["reference_t"]^2.5/inputs["conductivity"])^(1/3.5)
    coarse=integrate(inputs,up,128;conduction_limit=true)
    fine=integrate(inputs,up,256;conduction_limit=true)
    error=abs(fine.target_K/target-1)
    # The published radiation integral assumes constant area and pressure,
    # no convection and no flux limitation. The upstream IVP state comes
    # from the same field integrator and the right hand side is independent.
    lengyel=merge(inputs,Dict("power"=>1e7,"fz"=>0.004,
        "T"=>[1e4,4e5,7e5,8.5e5,2e6],"L"=>[1e-33,2e-32,2.4e-32,1.3e-32,1e-33]))
    conducted=integrate(lengyel,up,4096;conduction_limit=true)
    q_up,q_target=lengyel["power"]/lengyel["upstream"],conducted.target_power/lengyel["parallel_area"]
    kappa=lengyel["conductivity"]/lengyel["reference_t"]^2.5
    analytic=2kappa*lengyel["fz"]*(lengyel["ne"]*up)^2*
        lengyel_cooling_integral(lengyel["T"],lengyel["L"],conducted.target_K,up)
    lengyel_error=abs((q_up-q_target)*(q_up+q_target)/analytic-1)
    # A manufactured positive-radiation case probes the coupled branch
    # and mesh dependence independently of the published SOLPS case.
    radiating=merge(inputs,Dict("length"=>2.0,"power"=>8e6,"ne"=>2e19,"fz"=>0.002,"rad_length"=>0.5,
        "parallel_area"=>1.3,"neutral"=>2e18,"cx"=>2e-19,
        "T"=>[800.0,2e5,2e6,5e7],"L"=>[1e-33,2e-33,1.5e-33,1e-34]))
    r1,r2=solve(radiating;steps=256),solve(radiating;steps=512)
    neutral_only=solve(merge(radiating,Dict("fz"=>0.0));steps=256)
    mesh=abs(r2.value/r1.value-1)
    valid=error<1e-6 && lengyel_error<1e-4 && mesh<1e-3 && 0<r2.value<1 && r2.residual<1e-10 &&
        r2.energy_defect<1e-10 && r2.momentum_ratio≈inv(1+radiating["neutral"]*radiating["cx"]*radiating["length"]*radiating["rad_length"]) &&
        iszero(neutral_only.value) && neutral_only.target_W==radiating["power"] && neutral_only.residual<1e-10
    solps=TOML.parsefile(SOLPS_FIXTURE)
    tubes=solps_tube_report.(solps["tube"])
    Dict{String,Any}("status"=>valid ? "passed" : "failed",
        "conduction_limit_relative_error"=>error,"conduction_mesh_relative_change"=>abs(coarse.target_K/fine.target_K-1),
        "lengyel_relative_error"=>lengyel_error,"lengyel_quadrature_W2_m4"=>analytic,
        "lengyel_upstream_heat_flux_W_m2"=>q_up,"lengyel_target_heat_flux_W_m2"=>q_target,
        "lengyel_target_eV"=>conducted.target_K*KB/EV,"lengyel_sources"=>[REINKE,POST],
        "manufactured_target_eV"=>r2.target_K*KB/EV,"manufactured_radiated_fraction"=>r2.value,
        "manufactured_mesh_relative_change"=>mesh,"manufactured_sheath_residual"=>r2.residual,
        "manufactured_energy_defect"=>r2.energy_defect,
        "manufactured_momentum_ratio"=>r2.momentum_ratio,"manufactured_expansion"=>radiating["parallel_area"]/radiating["upstream"],
        "nonradiating_target_fraction"=>neutral_only.target_W/radiating["power"],
        "nonradiating_impurity_fraction"=>neutral_only.value,
        "conduction_source"=>CONDUCTION,"fluid_balance_source"=>FLUID_BALANCE,
        "charge_exchange_source"=>CHARGE_EXCHANGE,"minimum_valid_target_eV"=>1.0,
        "out_of_domain_2d_detachment_audit"=>Dict("source"=>solps["paper"],"dataset"=>solps["dataset"],
            "atomic_source"=>solps["atomic_source"],"hydrogenic_source"=>solps["amjuel_source"],
            "control_volume"=>tubes,"status"=>"coupled_benchmark_mismatch",
            "reason"=>"Deep detachment below 1 eV involves hydrogen recombination, molecular losses and lateral transport outside the one-dimensional model. The coupled prediction misses the detached temperature and carbon radiation."))
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    ARGS==["--self-benchmark"] || error("usage: sol_1d_fluid_neutral.jl --self-benchmark")
    report=self_benchmark()
    TOML.print(report;sorted=true)
    exit(report["status"]=="passed" ? 0 : 1)
end

end
