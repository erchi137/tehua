# Particle-flow companion for the existing reduced IEC test-ion model.
# Same Rider loss-time assumption as models/law_core/semantic_phase03_iec.toml;
# this is an algebraic decomposition, not an independent kinetic validation.
function r06_register_iec_particle_loss!()
    scalar(unit)=TypeSpec(unit,:scalar)
    order=["temperature_from","well_depth","charge_number","tau_ii","particle_number"]
    types=Dict("temperature_from"=>scalar("K"),"well_depth"=>scalar("eV"),
        "charge_number"=>scalar("1"),"tau_ii"=>scalar("s"),"particle_number"=>scalar("1"))
    contract=ClosureContract("r06_iec_particle_loss_rate","iec_test_ion_particle_loss",
        "r06_iec_particle_loss_rate",types,order,Dict{String,Float64}(),scalar("1/s"),NaN,
        2.0e6,4.0e7,true,10,"0D fixed-population test-ion loss-time algebra",
        "unknown physical model error; fixed potential, fixed collisional time and test-ion assumptions",
        "T.H. Rider, Physics of Plasmas 2 (1995), Eq. 14; same loss-time model as semantic_phase03_iec.toml",
        ["single species", "fixed test-ion population, well depth and ion collision time", "equal explicit makeup required to keep the original fixed-population assumption"],Dict{String,Any}[])
    function domain(v)
        t=v["temperature_from"];w=v["well_depth"];z=v["charge_number"];tau=v["tau_ii"];n=v["particle_number"]
        all(x->isfinite(x)&&x>0,(t,w,z,tau,n)) || return false
        x=z*w/(8.617333262145e-5*t)
        0<x<100
    end
    register_semantic_model!(contract, v->begin
        t,w,z,tau,n=v;x=z*w/(8.617333262145e-5*t)
        loss_time=tau*sqrt(2pi)/(3.0^(3/2))*exp(x)*(1-exp(-x))
        rate=n/loss_time
        isfinite(rate) && loss_time>0 || throw(ArgumentError("IEC particle-flow model produced a nonfinite rate"))
        (rate,Dict{String,Any}("ion_loss_time_s"=>loss_time,"well_depth_over_ion_temperature"=>x))
    end;applicability_check=domain,
      applicability_description="positive finite inputs, temperature in declared original domain and 0 < well-depth/temperature < 100")
end
r06_register_iec_particle_loss!()
