function oracle_same_si(x,y)
    if x isa AbstractVector && y isa AbstractVector
        return length(x)==length(y) && !isempty(x) && all(oracle_same_si.(x,y))
    end
    x isa Real && y isa Real && isfinite(x) && isfinite(y) && isapprox(x,y;rtol=1e-12,atol=0)
end

# The trace fraction is an algebraic radiation closure. It neither
# supplies particles nor prescribes a tungsten influx through the wall.
function sol_impurity_emission(fz,knots_K,coefficients,mass,cells,fraction,volume)
    F=FusionConceptStage01
    0<=fz<1 || throw(ArgumentError("SOL impurity fraction must lie in [0,1)"))
    table=F.Physics._impurity_cooling_table(knots_K,coefficients)
    knots=first(table)
    0<fraction<=1 || throw(ArgumentError("SOL radiating length fraction must lie in (0,1]"))
    function impurity_power(i,te,ti,flux,area,ds,unit_W)
        kelvin=te*F.BENCHMARK_EV/F.BENCHMARK_KB
        log_knots,log_coefficients=table[2:3]
        # Pick the interpolation segment on the real axis and retain the
        # complex-step tangent used by the conservative sheath root solve.
        coordinate=real(kelvin)
        coefficient=if coordinate<first(knots)
            exp(first(log_coefficients))*kelvin/first(knots)
        elseif coordinate>=last(knots)
            exp(last(log_coefficients))
        else
            j=searchsortedlast(knots,coordinate)
            t=(log(kelvin)-log_knots[j])/(log_knots[j+1]-log_knots[j])
            exp((1-t)*log_coefficients[j]+t*log_coefficients[j+1])
        end
        mach=.45+.55i/cells
        density=flux*Edge.density_unit*volume/(area*mach*Edge.bohm_sheath(te,ti;mass).sound_m_s)
        radiating_fraction=clamp(i-cells*(1-fraction),0.,1.)
        fz*density^2*coefficient*area*ds*radiating_fraction/unit_W
    end
    impurity_power
end

# Bracketing probes may leave the table. No emitting cell in the
# converged profile may use those numerical continuations as a datum.
function sol_emission_domain(kelvin,knots,fraction,fz)
    maximum(kelvin)<=last(knots) ||
        throw(ArgumentError("SOL electron temperature exceeds the declared atomic table"))
    if fz>0
        boundary=length(kelvin)*(1-fraction)
        all(i->i<=boundary || kelvin[i]>=first(knots),eachindex(kelvin)) ||
            throw(ArgumentError("SOL emitting cell below the declared atomic table"))
    end
    nothing
end

function l5_sol_sample(row)
    F=FusionConceptStage01
    s=row["l5_sol_controls"]
    power=s["electron_power_keV_density_s"]+s["ion_power_keV_density_s"]
    physical_ports=Dict{String,Any}("power"=>power*Edge.density_unit*s["volume_m3"]*Edge.keV_J,
        "length"=>s["connection_length_m"],"upstream"=>s["area_m2"],
        "flux_expansion"=>s["flux_expansion"],
        "neutral_puff_particles_s"=>s["neutral_puff_density_s"]*Edge.density_unit*s["volume_m3"])
    optional=get(s,"si_ports",Dict())
    any(d->any(k->haskey(d,k),("density","sol_atomic_densities","table_electron_densities_m3")),
        (optional,row["inputs"],s)) &&
        throw(ArgumentError("the one-dimensional SOL oracle cannot qualify a density-dependent line table"))
    for (k,v) in optional
        haskey(physical_ports,k) || (physical_ports[k]=v)
    end
    physical_ports["parallel_area"]=s["area_m2"]*s["flux_expansion"]
    all(((name,value),)->haskey(physical_ports,name) && oracle_same_si(value,physical_ports[name]),row["inputs"]) ||
        throw(ArgumentError("typed SOL sample inputs differ from its physical controls"))
    impurity=nothing
    if haskey(optional,"fz")
        mass=optional["mass"]
        impurity=sol_impurity_emission(optional["fz"],optional["T"],optional["L"],mass,s["cells"],
            optional["rad_length"],s["volume_m3"])
        ne=optional["ne"] isa Real ? optional["ne"] : last(optional["ne"])
        expected_flux=l5_sol_particle_rate(ne,physical_ports["power"],s["area_m2"],mass,s["cells"])
        oracle_same_si(expected_flux,s["ion_flux_density_s"]*Edge.density_unit*s["volume_m3"]) &&
            oracle_same_si(optional["neutral"]*sqrt(2F.BENCHMARK_EV/mass)*physical_ports["parallel_area"],
                physical_ports["neutral_puff_particles_s"]) ||
            throw(ArgumentError("SOL inlet density or neutral supply differs from the physical controls"))
    end
    common=(s["ion_flux_density_s"],s["electron_power_keV_density_s"],s["ion_power_keV_density_s"],
        s["neutral_puff_density_s"],s["flux_expansion"],s["volume_m3"],s["area_m2"],s["cells"])
    solved=Edge.solve_sol(common...;connection_m=s["connection_length_m"],impurity_radiation=impurity,
        fuel_mass_kg=get(optional,"mass",GK.MHD3D.M.DT_FUEL.effective_mass_kg))
    if impurity!==nothing
        knots=optional["T"]
        sol_emission_domain(solved.te .* F.BENCHMARK_EV ./ F.BENCHMARK_KB,knots,optional["rad_length"],optional["fz"])
    end
    expected=(impurity===nothing ? solved.radiated : solved.impurity_radiated)/power
    residual=max(solved.residual,abs(solved.power_in-solved.power_out)/solved.power_in,
        abs(solved.number_error)/(s["ion_flux_density_s"]+s["neutral_puff_density_s"]))
    0<=expected<1 && 0<=residual<1e-6 || throw(DomainError((expected,residual),"L5 SOL case did not qualify"))
    (;expected,residual,controls=s)
end

# Inlet density fixes the subsonic particle flow. The leading two-stream energy
# partition uses Pe = 5ΓTe, Pi = 3ΓTi (temperatures in joules).
function l5_sol_particle_rate(ne,power,area,mass,cells)
    mach=.45+.55/cells
    (mach*ne*area*sqrt(power*(.6/5+.4/3)*2/mass))^(2/3)
end

function l5_oracle_flux_tube(B,R,q,aspect,shear,mirror;points=17)
    all(isfinite,(B,R,q,aspect,shear,mirror)) && B>0 && R>0 && q>0 && 0<=aspect<1 && mirror>=1 &&
        points isa Integer && points>=3 && isodd(points) ||
        throw(ArgumentError("resolved flux tube requires positive field and scale, finite mirror and an odd mesh"))
    θ=collect(range(-π,π;length=points))
    arc=R*q*θ
    # B is the central strength before the independent toroidal modulation.
    # The ratio of the axial factor at the throat and midplane is M.
    depth=mirror-1
    strength=B.*(1 .+ depth/2 .* (1 .- cos.(θ)))./(1 .+ aspect .* cos.(θ))
    gradient=B/(R*q).*(depth/2+aspect*(1+depth/2)).*sin.(θ)./(1 .+ aspect.*cos.(θ)).^2
    position=stack((R*cos(t),R*sin(t),0.) for t in θ)
    # Vacuum grad(log B) and curvature point in the same direction.
    # Use the local major radius and a field-aligned Jacobian.
    radius=R.*(1 .+ aspect.*cos.(θ))
    curvature=-cos.(θ)./radius
    geodesic=sin.(θ)./radius
    metric=stack((1.,x*b,(1+x*x)*b^2) for (x,b) in zip(shear.*θ,strength./B))
    GK.FluxTubeGeometry(arc,position,strength,gradient,curvature,geodesic,curvature,geodesic,metric,
        fill(shear/(R*q),points),GK.mirror_wells(strength))
end

# Electrostatic circular ballooning tube, zero pressure-gradient
# correction to the metric. Coordinate theta is unwrapped: the shear
# couples successive turns. Inflow at both ends vanishes for a localized
# mode. The trace reports end amplitude to check the truncation.
function circular_itg_mode(scales,R,q,epsilon,shear,R_Ln,R_LT,ky;
        turns=3,cells_per_turn=32,nv=32,nmu=12,Te_Ti=1.0,geometry=:s_alpha)
    all(isfinite,(R,q,epsilon,shear,R_Ln,R_LT,ky,Te_Ti)) && R>0 && q>0 && 0<epsilon<1 &&
        ky>0 && turns>0 && isodd(turns) && cells_per_turn>=8 || throw(ArgumentError("invalid ballooning tube"))
    n=turns*cells_per_turn
    θ=[2π*((j-.5)/cells_per_turn-turns/2) for j=1:n]
    # Concentric circular surfaces, geometric theta. Straight-field-line
    # angle vartheta obeys d(vartheta)/d(theta)=sqrt(1-eps^2)/(1+eps*cos).
    # Retain its *radial* derivative in the local shear as well as the
    # poloidal field in arc length, |B|, curvature and grad log |B|.
    root=sqrt(1-epsilon^2)
    pitch=epsilon/(q*root)
    normB=hypot(1.,pitch)
    radius=R.*(1 .+epsilon.*cos.(θ))
    B=scales.field_T*normB*R./radius
    ds=q*root*R*normB
    grad=B.*sin.(θ).*epsilon.*R./(ds.*radius)
    angle=θ.+2 .*atan.(-epsilon.*sin.(θ),1 .+root.+epsilon.*cos.(θ))
    tilt=shear.*angle.-epsilon.*R.*sin.(θ)./(root.*radius)
    poloidal=pitch^2/(1+pitch^2)
    normal=.-cos.(θ)./radius
    tangent=sin.(θ)./(normB.*radius)
    curvature=normal./normB^2 .- poloidal/(epsilon*R)
    gradient=normal .+ poloidal*(1/root^2-shear)/(epsilon*R)
    metric=stack((1.,x,x^2+b^2) for (x,b) in zip(tilt,root.*B./scales.field_T))
    if geometry===:s_alpha
        # Large-aspect-ratio, zero-beta s-alpha ordering (Dimits et al.,
        # Phys. Plasmas 7, 969). Keep toroidal trapping in B(theta),
        # use leading-order binormal scale and curvature drift. A
        # concentric finite-aspect-ratio torus is a different benchmark.
        ds=q*R
        B=scales.field_T*R./radius
        grad=B.*sin.(θ).*epsilon.*R./(ds.*radius)
        metric=stack((1.,x,1+x^2) for x in shear.*θ)
        curvature=gradient=.-cos.(θ)./R
        tangent=sin.(θ)./R
    elseif geometry!==:concentric
        throw(ArgumentError("unknown circular equilibrium ordering"))
    end
    tube=GK.FluxTubeGeometry(ds.*θ,stack(((R+epsilon*R*cos(t)),0.,epsilon*R*sin(t)) for t in θ),B,grad,
        curvature,tangent,gradient,tangent,metric,fill(shear/ds,n),GK.mirror_wells(B))
    ratio=scales.gyroradius_m/R
    ions=[GK.GKSpecies(1.,1.,1.,1.,-ratio*R_Ln,-ratio*R_LT,0.)]
    mesh=GK.gk_phase_grid(tube,scales,ions;parallel_cells=nv,magnetic_moment_cells=nmu)
    kin=GK.GKKinetics(mesh,ions;adiabatic_Te=Te_Ti)
    spectrum=GK.ballooning_spectrum(kin,ky,ratio)
    (;gamma_R_vti=real(spectrum.lambda)/ratio,omega_R_vti=-imag(spectrum.lambda)/ratio,
        spectrum.residual,spectrum.end_fraction,spectrum.flr_error,
        geometry=String(geometry),ky_rhoi=ky,turns,cells_per_turn,nv,nmu)
end

function l5_gk_sample(row)
    F=FusionConceptStage01
    controls=row["l5_gk_controls"]
    ports=controls["si_ports"]
    keys(ports)==keys(row["inputs"]) && all(((k,v),)->oracle_same_si(v,ports[k]),row["inputs"]) ||
        throw(ArgumentError("typed GK sample inputs differ from its physical controls"))
    ports_required=("te","ti","B","rate","mi","zi","collisionality","shear")
    all(k->haskey(ports,k),ports_required) || throw(ArgumentError("incomplete GK physical inputs"))
    widths=unique([length(v) for v in values(ports) if v isa AbstractVector])
    length(widths)<=1 || throw(DimensionMismatch("GK SI inputs have distinct radial meshes"))
    value(k,i,default=nothing)=begin
        v=get(ports,k,default)
        v isa AbstractVector ? v[i] : v
    end
    SI=F.Types
    function shell(i)
        Te,Ti,B,rate,mi,zi,ν̂,shear=(value(k,i) for k in ports_required)
        all(x->isfinite(x)&&x>0,(Te,Ti,B,rate,mi,zi,ν̂)) && isinteger(zi) &&
            isfinite(shear) || throw(ArgumentError("invalid GK SI sample"))
        R=value("major_radius",i,controls["reference_radius_m"])
        q=abs(value("safety_factor",i,1.))
        ε=value("inverse_aspect_ratio",i,0.)
        ŝ=value("magnetic_shear",i,0.)
        mirror=controls["mirror_ratio"]
        all(isfinite,(R,q,ε,ŝ,mirror)) && R>0 && q>0 && 0<=ε<1 && mirror>=1 || throw(ArgumentError("invalid local GK magnetic geometry"))
        tube=l5_oracle_flux_tube(B,R,q,ε,ŝ,mirror)
        T=SI.SI_BOLTZMANN_J_K*Ti; electron=SI.SI_BOLTZMANN_J_K*Te
        v=sqrt(T/mi); gyro=zi*SI.SI_ELEMENTARY_CHARGE_C*B/mi; ρ=v/gyro
        density=value("ne",i,controls["reference_density_m3"])
        ni=value("ni",i,density/zi)
        all(x->x>0 && isfinite(x),(density,ni)) || throw(ArgumentError("positive GK densities required"))
        ν=ν̂*rate*sqrt((T+electron)/mi)
        me=SI.SI_ELECTRON_MASS_KG
        v_e=ν*sqrt(mi/me)*(T/electron)^1.5
        grad_n=-value("R_over_Ln",i,rate*R)/R
        grad_T=-value("R_over_LT",i,rate*R)/R
        # A flat temperature profile has no measurable heat diffusivity.
        iszero(grad_T) && throw(DomainError(grad_T,"flat profile has no identifiable GK heat diffusivity"))
        ion=GK.NeoclassicalSpecies(mi,Int(zi),ni,T,grad_n,grad_T,ν)
        electrons=GK.NeoclassicalSpecies(me,-1,density,electron,grad_n,-rate,v_e)
        charge_deficit=density-zi*ni
        charge_deficit>=-1e-12density || throw(ArgumentError("GK electron density is smaller than the declared bulk ion charge"))
        physical=[ion,electrons]
        if charge_deficit>1e-12density
            mα=4.0015SI.SI_ATOMIC_MASS_KG
            να=4sqrt(mi/mα)*ν
            push!(physical,GK.NeoclassicalSpecies(mα,2,charge_deficit/2,T,grad_n,grad_T,να))
        end
        neo_geom=GK.monoenergetic_transport(tube;pitch_cells=24,reference_radius_m=R)
        # Classical collisional gyromotion remains at small aspect ratio and
        # carries heat even when the trapped-particle coefficient vanishes.
        classical=T/mi*ν/(gyro^2+ν^2)
        if iszero(neo_geom.coefficient) && iszero(ε) && mirror==1
            # Uniform straight-field limit: no trapped 1/ν channel. Classical
            # collisional gyrocentre scattering still transports heat.
            χneo=classical
            gyrofrequency(p)=p.charge_number*SI.SI_ELEMENTARY_CHARGE_C*B/p.mass_kg
            diffusivity(p)=p.temperature_J/p.mass_kg*p.thermal_scattering_s_inv/
                (gyrofrequency(p)^2+p.thermal_scattering_s_inv^2)
            transport=diffusivity.(physical)
            offset=[-p.density_m3*χ*p.density_gradient_m_inv for (p,χ) in zip(physical,transport)]
            slope=[p.density_m3*χ*p.charge_number*SI.SI_ELEMENTARY_CHARGE_C/p.temperature_J
                for (p,χ) in zip(physical,transport)]
            charge=getproperty.(physical,:charge_number)
            field=-dot(charge,offset)/dot(charge,slope)
            flux=charge.*(offset+field*slope)
            ambipolar=abs(sum(flux))/max(maximum(abs,flux),floatmin())
        else
            neo=GK.ambipolar_transport(physical,neo_geom.coefficient)
            # The local toroidal approximation supplies q, r/R and R.
            # The 1/nu orbit term and classical gyromotion do not include
            # collisional finite-width banana and plateau conduction.
            toroidal=all(k->haskey(ports,k),("safety_factor","inverse_aspect_ratio","major_radius"))
            banana=toroidal && ε>0 ? GK.banana_plateau_transport(mi,T,gyro,ν,q,R,ε).chi : 0.
            χneo=classical+banana+first(neo.heat_diffusivity_m2_s)
            ambipolar=neo.ambipolar_residual
        end
        scales=GK.GKScales(B,ρ,T,v,density)
        species=[GK.GKSpecies(p.mass_kg/mi,p.charge_number,p.density_m3/density,p.temperature_J/T,
            p.density_gradient_m_inv*ρ,p.temperature_gradient_m_inv*ρ,p.thermal_scattering_s_inv/gyro)
            for p in physical]
        mesh=GK.gk_phase_grid(GK.sample_tube(tube,4),scales,species;
            parallel_cells=4,magnetic_moment_cells=2,periodic=iszero(ŝ))
        # A 2π/0.04 gyroradius radial box resolves shear remapping at the
        # measured local field even in a short, explicitly transient window.
        run=GK.evolve_gyrokinetic(GK.GKKinetics(mesh,species),scales,GK.PerpendicularModes(1,.04,.65);
            duration=24.,maximum_step=.10,amplitude=1e-6,flow_shear=shear/gyro)
        χturb=first(run.heat_diffusivity_m2_s)
        defect=run.balance.relative_defect
        isfinite(χturb) && 0<=ambipolar<1e-8 && 0<=defect<1e-6 && run.numerical_floor_injection_J==0 ||
            throw(DomainError((χturb,ambipolar,defect),"L5 GK sample did not qualify"))
        # The measured heat flux can be counter-gradient. Only a positive
        # signed total is representable by this passive shell conductance.
        expected=χneo+χturb
        isfinite(expected) && expected>0 ||
            throw(DomainError((χneo,χturb),"signed heat transport is not a passive diffusivity"))
        (;expected,residual=max(defect,ambipolar),χneo,χturb)
    end
    values_out=[shell(i) for i in 1:(isempty(widths) ? 1 : only(widths))]
    pack(name)=isempty(widths) ? getproperty(only(values_out),name) : getproperty.(values_out,name)
    (;expected=pack(:expected),residual=maximum(v.residual for v in values_out),controls,
        neoclassical=pack(:χneo),turbulent=pack(:χturb))
end
