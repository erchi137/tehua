# Particle-flow decomposition of the existing uniform inertial-hotspot loss.
# Same R/c_s approximation and fixed-geometry assumptions as the legacy case;
# this model does not establish hydrodynamic expansion or ignition.
function r06_register_inertial_particle_loss!()
    scalar(unit)=TypeSpec(unit,:scalar)
    order=["temperature_from","radius","adiabatic_index","ion_mass","particle_number"]
    types=Dict("temperature_from"=>scalar("K"),"radius"=>scalar("m"),
        "adiabatic_index"=>scalar("1"),"ion_mass"=>scalar("kg"),"particle_number"=>scalar("1"))
    contract=ClosureContract("r06_inertial_particle_loss_rate","inertial_hotspot_particle_loss",
        "r06_inertial_particle_loss_rate",types,order,Dict{String,Float64}(),scalar("1/s"),NaN,
        5.0e7,2.0e8,true,10,"0D fixed-geometry ideal-gas sonic transit loss algebra",
        "unknown physical model error; fixed radius and density, average ion mass and sound-speed assumptions",
        "Duderstadt and Moses, Inertial Confinement Fusion (1982), Ch. 2, tau_d approximately R/c_s; original semantic_phase03_inertial.toml",
        ["uniform ion temperature and fixed radius", "constant density and average D-T ion mass", "equal explicit material makeup required to retain the original fixed-mass assumption"],Dict{String,Any}[])
    function domain(v)
        all(x->isfinite(x)&&x>0,(v["temperature_from"],v["radius"],v["adiabatic_index"],v["ion_mass"],v["particle_number"]))
    end
    register_semantic_model!(contract,v->begin
        t,r,g,m,n=v;cs=sqrt(g*SI_BOLTZMANN_J_K*t/m);tau=r/cs;rate=n/tau
        isfinite(rate) && tau>0 || throw(ArgumentError("inertial particle-flow model produced a nonfinite rate"))
        (rate,Dict{String,Any}("sound_speed_m_s"=>cs,"disassembly_time_s"=>tau))
    end;applicability_check=domain,
        applicability_description="positive finite temperature, radius, adiabatic index, ion mass and particle number; original declared temperature domain")
end
r06_register_inertial_particle_loss!()
