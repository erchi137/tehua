# Tuple order retains the original first-minimum tie break by interval index.
function replace_pinch_min!(heap,item)
    i=1
    while 2i<=length(heap)
        child=2i
        child<length(heap) && isless(heap[child+1],heap[child]) && (child+=1)
        isless(heap[child],item) || break
        heap[i]=heap[child]
        i=child
    end
    heap[i]=item
end

function push_pinch_interval!(heap,item)
    push!(heap,item)
    i=length(heap)
    while i>1
        parent=i÷2
        isless(item,heap[parent]) || break
        heap[i]=heap[parent]
        i=parent
    end
    heap[i]=item
end

"""Certify a counter-current pinch using monotone temperature enclosures.

Both supplied temperatures increase with the heat coordinate x in [0,1].
On each interval, hot(a)-cold(b) is a lower bound on every local approach;
endpoint checks alone are not sufficient near the CO2 pseudocritical peak.
Only intervals whose bound is unresolved are bisected. If the subdivision
budget cannot prove the pinch, the result says unresolved rather than pass.
"""
function heat_exchanger_pinch(hot,cold,pinch_K;temperature_tolerance_K=1e-6,max_intervals=8192)
    isfinite(pinch_K) && pinch_K>0 && temperature_tolerance_K>0 || throw(ArgumentError("invalid heat-exchanger pinch"))
    points=Dict{Float64,Tuple{Float64,Float64}}()
    function sample(x)
        get!(points,Float64(x)) do
            h,c=Float64(hot(x)),Float64(cold(x))
            isfinite(h) && isfinite(c) && min(h,c)>0 || error("invalid heat-exchanger temperature")
            (h,c)
        end
    end
    sample(0.);sample(1.)
    interval(a,b,i)=(sample(a)[1]-sample(b)[2],i,a,b)
    intervals=[interval(0.,1.,1)]
    minimum_sample=min(sample(0.)[1]-sample(0.)[2],sample(1.)[1]-sample(1.)[2])
    lower_bound=-Inf;status="unresolved"
    while length(intervals)<=max_intervals
        lower_bound,i,a,b=first(intervals)
        if minimum_sample<pinch_K-temperature_tolerance_K
            status="pinch_violated";break
        elseif lower_bound>=pinch_K-temperature_tolerance_K
            status="certified";break
        end
        m=(a+b)/2;h,c=sample(m)
        minimum_sample=min(minimum_sample,h-c)
        # The enclosure requires actual monotone temperature profiles.
        sample(a)[1]<=h+temperature_tolerance_K && h<=sample(b)[1]+temperature_tolerance_K &&
            sample(a)[2]<=c+temperature_tolerance_K && c<=sample(b)[2]+temperature_tolerance_K ||
            error("heat-exchanger temperature profile is not monotone")
        replace_pinch_min!(intervals,interval(a,m,i))
        push_pinch_interval!(intervals,interval(m,b,length(intervals)+1))
    end
    (;status,minimum_approach_lower_K=lower_bound,minimum_sampled_approach_K=minimum_sample,
        required_pinch_K=Float64(pinch_K),temperature_tolerance_K,sampled_points=length(points))
end

"""Recuperated supercritical CO2 Brayton cycle from real-fluid state solves.

The compressor is mechanically coupled to the turbine and deducted before
generator output. This is not a prescribed heat-to-electric efficiency.
Every component pressure loss is explicit; zero pressure loss is an ideal
design input, not an inferred measured value. Finite-temperature heat-source
cooldown and every recuperator pinch are checked. A violating design remains
infeasible with its calculated values, rather than silently clipping heat.
"""
function co2_brayton_cycle(;strict_domain::Bool=true,kwargs...)
    strict_domain && return _co2_brayton_cycle(;kwargs...)
    try
        _co2_brayton_cycle(;kwargs...)
    catch err
        err isa DomainError && err.msg in ("CO2 T-p implementation domain",
            "CO2 caloric root outside single-phase range") || rethrow()
        heat=Float64(kwargs[:heat_input_W])
        margin=if err.val isa Tuple
            T,p=err.val
            min((T-CO2_TC)/1100,(1100-T)/1100,p/8e7,(8e7-p)/8e7)
        else
            -eps(Float64)
        end
        (;gross_electric_W=0.0,net_electric_W=0.0,shaft_net_W=0.0,turbine_shaft_W=0.0,
            compressor_shaft_W=0.0,heat_input_W=heat,heat_rejection_W=heat,generator_loss_W=0.0,
            co2_mass_flow_kg_s=0.0,thermal_efficiency=0.0,carnot_upper_bound=nothing,
            source_exergy_W=nothing,entropy_generation_W_K=nothing,recuperator_heat_W=0.0,
            nominal_recuperator_heat_J_kg=0.0,controlled_recuperator_heat_J_kg=0.0,
            recuperation_limited_by_pinch=false,heater_pinch=nothing,recuperator_pinch=nothing,
            states=nothing,feasible=false,balance=thermal_energy_audit(heat,0.0,heat),
            failure_reason="co2_tp_domain_exceeded",margin_T_K=margin,
            model="Span-Wagner single-phase CO2 recuperated shaft-coupled Brayton cycle",
            full_physics_verified_net_gain=false)
    end
end

# A mixed high-pressure volume separates the primary heater outlet
# from the turbine. Its flow is common to compressor, heater and turbine.
struct SecondaryDischarge
    flow_kg_s::Float64
    turbine_h_J_kg::Float64
    recuperation_limit_J_kg::Float64
end

function _co2_brayton_cycle(;heat_input_W,source_hot_K,source_return_K,sink_K,
    discharge::Union{Nothing,SecondaryDischarge}=nothing,
    compressor_inlet_K,low_pressure_Pa,high_pressure_Pa,
    turbine_efficiency,compressor_efficiency,generator_efficiency,
    recuperator_effectiveness,minimum_pinch_K,
    hot_side_pressure_loss_fraction=0.,cold_side_pressure_loss_fraction=0.)
    all(x->isfinite(x)&&x>0,(heat_input_W,source_hot_K,source_return_K,sink_K,
        compressor_inlet_K,low_pressure_Pa,high_pressure_Pa,minimum_pinch_K)) &&
        source_hot_K>source_return_K>sink_K && high_pressure_Pa>low_pressure_Pa>7.3773e6 &&
        all(x->isfinite(x)&&0<x<=1,(turbine_efficiency,compressor_efficiency,generator_efficiency)) &&
        isfinite(recuperator_effectiveness) && 0<=recuperator_effectiveness<=1 &&
        all(x->isfinite(x)&&0<=x<1,(hot_side_pressure_loss_fraction,cold_side_pressure_loss_fraction)) ||
        throw(ArgumentError("invalid CO2 cycle inputs"))
    compressor_inlet_K>=sink_K+minimum_pinch_K || throw(DomainError(compressor_inlet_K,"cooler approach below pinch"))
    p1=Float64(low_pressure_Pa);p2=Float64(high_pressure_Pa)
    p3=p2*(1-hot_side_pressure_loss_fraction);p4=p1/(1-cold_side_pressure_loss_fraction)
    p3>p4 || throw(DomainError((p3,p4),"no positive turbine pressure ratio"))
    s1=co2_state(compressor_inlet_K,p1)
    s2s=co2_temperature(p2,s1.entropy_J_kg_K,:entropy_J_kg_K)
    h2=s1.enthalpy_J_kg+(s2s.enthalpy_J_kg-s1.enthalpy_J_kg)/compressor_efficiency
    s2=co2_temperature(p2,h2,:enthalpy_J_kg)
    nominal=discharge===nothing
    if !nominal
        all(x->isfinite(x)&&x>0,(discharge.flow_kg_s,discharge.turbine_h_J_kg)) &&
            isfinite(discharge.recuperation_limit_J_kg) && discharge.recuperation_limit_J_kg>=0 ||
            throw(ArgumentError("invalid secondary discharge"))
    end
    s3=nominal ? co2_state(source_hot_K-minimum_pinch_K,p3) :
        co2_temperature(p3,discharge.turbine_h_J_kg,:enthalpy_J_kg)
    s4s=co2_temperature(p4,s3.entropy_J_kg_K,:entropy_J_kg_K)
    h4=s3.enthalpy_J_kg-turbine_efficiency*(s3.enthalpy_J_kg-s4s.enthalpy_J_kg)
    s4=co2_temperature(p4,h4,:enthalpy_J_kg)
    # Pressure drops are lumped upstream of the recuperator as isenthalpic
    # throttling; their entropy is retained in the component states.
    cold_in=co2_temperature(p3,s2.enthalpy_J_kg,:enthalpy_J_kg)
    hot_in=co2_temperature(p1,s4.enthalpy_J_kg,:enthalpy_J_kg)
    q=0.;q_nominal=0.;recuperator_check=nothing
    function inspect_heater(heat)
        heated_enthalpy=cold_in.enthalpy_J_kg+heat
        heater_rise=nominal ? s3.enthalpy_J_kg-heated_enthalpy : heat_input_W/discharge.flow_kg_s
        heat_exchanger_pinch(x->source_return_K+x*(source_hot_K-source_return_K),
            x->co2_temperature(p3,heated_enthalpy+x*heater_rise,
                :enthalpy_J_kg).temperature_K,minimum_pinch_K)
    end
    if hot_in.temperature_K>cold_in.temperature_K+minimum_pinch_K && recuperator_effectiveness>0
        q_cold=co2_state(hot_in.temperature_K-minimum_pinch_K,p3).enthalpy_J_kg-cold_in.enthalpy_J_kg
        q_hot=hot_in.enthalpy_J_kg-co2_state(cold_in.temperature_K+minimum_pinch_K,p1).enthalpy_J_kg
        q=recuperator_effectiveness*min(q_cold,q_hot);q_nominal=q
        nominal || (q=min(q,discharge.recuperation_limit_J_kg))
        function inspect_heat(heat)
            heat_exchanger_pinch(x->co2_temperature(p1,hot_in.enthalpy_J_kg-heat+x*heat,:enthalpy_J_kg).temperature_K,
                x->co2_temperature(p3,cold_in.enthalpy_J_kg+x*heat,:enthalpy_J_kg).temperature_K,minimum_pinch_K)
        end
        recuperator_check=inspect_heat(q)
        if recuperator_check.status!="certified" || inspect_heater(q).status!="certified"
            # Recovery also raises the primary heater's cold inlet. A
            # finite source returning below that inlet cannot transfer its
            # declared full enthalpy. Control recuperation against both
            # complete temperature profiles, retaining any infeasibility
            # that remains even with zero heat recovery.
            lo=0.;hi=q
            for _ in 1:36
                middle=(lo+hi)/2;check=inspect_heat(middle)
                if check.status=="certified" && inspect_heater(middle).status=="certified"
                    lo=middle
                else
                    hi=middle
                end
            end
            q=lo;recuperator_check=inspect_heat(q)
        end
    end
    s2r=co2_temperature(p3,cold_in.enthalpy_J_kg+q,:enthalpy_J_kg)
    s4r=co2_temperature(p1,hot_in.enthalpy_J_kg-q,:enthalpy_J_kg)
    qin=s3.enthalpy_J_kg-s2r.enthalpy_J_kg
    qout=s4r.enthalpy_J_kg-s1.enthalpy_J_kg
    turbine=s3.enthalpy_J_kg-s4.enthalpy_J_kg;compressor=s2.enthalpy_J_kg-s1.enthalpy_J_kg
    qin>0 && qout>0 && turbine>0 && compressor>0 || throw(DomainError((qin,qout,turbine,compressor),"invalid cycle heat/work direction"))
    flow=nominal ? heat_input_W/qin : discharge.flow_kg_s
    shaft=flow*(turbine-compressor)
    gross=shaft*generator_efficiency;generator_loss=shaft*(1-generator_efficiency)
    reject=flow*qout+generator_loss
    heater=inspect_heater(q)
    effective=nominal ? heat_input_W : flow*(discharge.turbine_h_J_kg-s2r.enthalpy_J_kg)
    effective>0 || throw(DomainError(effective,"no positive turbine cycle heat"))
    balance=thermal_energy_audit(effective,gross,reject)
    c_source=heat_input_W/(source_hot_K-source_return_K)
    entropy_source=c_source*log(source_return_K/source_hot_K)
    entropy_generation=entropy_source+reject/sink_K
    source_exergy=heat_input_W+sink_K*entropy_source
    carnot=1-sink_K/source_hot_K
    exchange=(;)
    if !nominal
        heated=co2_temperature(p3,s2r.enthalpy_J_kg+heat_input_W/flow,:enthalpy_J_kg)
        heater_entropy=entropy_source+flow*(heated.entropy_J_kg_K-s2r.entropy_J_kg_K)
        heater_entropy>=-1e-8*heat_input_W/sink_K ||
            throw(DomainError(heater_entropy,"negative primary exchanger entropy production"))
        # The turbine draws flow exergy from the mixed store. Entropy of
        # the primary source belongs to the upstream exchanger balance.
        entropy_source=flow*(s2r.entropy_J_kg_K-s3.entropy_J_kg_K)
        entropy_generation=entropy_source+reject/sink_K
        source_exergy=effective+sink_K*entropy_source
        carnot=1-sink_K/s3.temperature_K
        exchange=(;heater_out=heated,heater_entropy_W_K=heater_entropy,heater_input_W=heat_input_W)
    end
    # Small state-inversion residuals are audited, never sent to a heat sink.
    feasible=heater.status=="certified" && (recuperator_check===nothing || recuperator_check.status=="certified") &&
        shaft>0 && entropy_generation>=-1e-8*effective/sink_K &&
        gross<=source_exergy*(1+1e-10) && balance.relative_defect<1e-6
    (;gross_electric_W=gross,shaft_net_W=shaft,turbine_shaft_W=flow*turbine,
        compressor_shaft_W=flow*compressor,heat_input_W=Float64(effective),exchange...,
        heat_rejection_W=reject,generator_loss_W=generator_loss,co2_mass_flow_kg_s=flow,
        thermal_efficiency=gross/effective,carnot_upper_bound=carnot,
        source_exergy_W=source_exergy,entropy_generation_W_K=entropy_generation,
        recuperator_heat_W=flow*q,nominal_recuperator_heat_J_kg=q_nominal,
        controlled_recuperator_heat_J_kg=q,recuperation_limited_by_pinch=q<q_nominal,
        heater_pinch=heater,recuperator_pinch=recuperator_check,
        states=(compressor_in=s1,compressor_out=s2,turbine_in=s3,turbine_out=s4,
            heated_in=s2r,cooled_in=s4r),feasible,balance,failure_reason=feasible ? nothing : "thermodynamic_cycle_infeasible",
        margin_T_K=(1100-maximum(s.temperature_K for s in (s1,s2,s3,s4,s2r,s4r)))/1100,
        model="Span-Wagner single-phase CO2 recuperated shaft-coupled Brayton cycle",
        full_physics_verified_net_gain=false)
end

"""Energy-resolved multistage electrostatic collector for an actual ion flux.

Each bin supplies total and parallel impact energies, ion charge and rate.
Only parallel energy can cross a retarding potential. The largest reachable
stage receives the transmitted ions; rejected/intercepted kinetic energy is
explicit waste heat. Grid transmission, secondary-electron energy loss and
DC/AC efficiency are independent inputs, not fitted to plant net output.
This ideal energy sorter does not resolve space charge, sheath or geometry;
those limits remain explicit and preclude device certification on its own.
"""
function electrostatic_dec(energy_eV,parallel_energy_eV,rate_s,charge_e,collector_voltage_V;
    stage_transmission,secondary_loss_eV_per_ion,dc_ac_efficiency)
    n=length(energy_eV);m=length(collector_voltage_V)
    n>0 && length(parallel_energy_eV)==length(rate_s)==length(charge_e)==n &&
        m>0 && length(stage_transmission)==length(secondary_loss_eV_per_ion)==m &&
        all(x->isfinite(x)&&x>=0,energy_eV) && all(x->isfinite(x)&&x>=0,rate_s) &&
        all(x->isfinite(x)&&x>0,charge_e) && all(x->isfinite(x)&&x>0,collector_voltage_V) &&
        all(>(0),diff(collector_voltage_V)) && all(x->isfinite(x)&&0<=x<=1,stage_transmission) &&
        all(x->isfinite(x)&&x>=0,secondary_loss_eV_per_ion) && 0<dc_ac_efficiency<=1 &&
        all(0<=parallel_energy_eV[i]<=energy_eV[i] for i in 1:n) || throw(ArgumentError("invalid DEC spectrum or collectors"))
    e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    incoming=0.;dc=0.;heat=0.;secondary=0.;collected=zeros(m);uncollected=0.
    for i in 1:n
        E=energy_eV[i];rate=rate_s[i];q=charge_e[i];incoming+=E*rate*e
        stage=searchsortedlast(q.*collector_voltage_V,parallel_energy_eV[i])
        if stage==0
            heat+=E*rate*e;uncollected+=rate;continue
        end
        surviving=rate*prod(stage_transmission[1:stage]);intercepted=rate-surviving
        extracted=q*collector_voltage_V[stage]
        loss=secondary_loss_eV_per_ion[stage]
        loss<=extracted || throw(DomainError(loss,"secondary loss exceeds collected electrical energy"))
        collected[stage]+=surviving;uncollected+=intercepted
        dc+=surviving*(extracted-loss)*e;secondary+=surviving*loss*e
        heat+=(intercepted*E+surviving*(E-extracted))*e
    end
    electric=dc*dc_ac_efficiency;inverter_loss=dc-electric
    heat+=inverter_loss
    defect=abs(incoming-electric-heat-secondary)/max(incoming,floatmin(Float64))
    (;incident_ion_power_W=incoming,gross_electric_W=electric,waste_heat_W=heat,
        secondary_electron_escape_W=secondary,dc_power_W=dc,inverter_loss_W=inverter_loss,
        collected_ions_s=collected,uncollected_ions_s=uncollected,
        collection_efficiency=incoming==0 ? 0. : electric/incoming,relative_energy_defect=defect,
        numerical_floor_injection_J=0.,omitted_physics=["self-consistent space charge and sheath",
            "electrode trajectories","incident electron and neutral spectra"])
end

"""Complete declared thermal-electric boundary and common mainline Q_eng.

Q_eng follows the repository definition (gross minus recirculating)/
recirculating. Startup inventory growth does not by itself prove a steady
whole-reactor energy boundary. `operating_evidence` must therefore be passed
from the coupled reactor audit; absent it, only the finite-load diagnostic
ratio is supplied and the mainline reports closure_required.

Hydraulic work and deposited auxiliary power are explicit transfers back
to coolant/plasma, so their return as upstream thermal heat can be cancelled
at the full-reactor boundary. They are never counted as useful export.
"""
function plant_power_balance(cycles,dec;
    auxiliary_deposited_W,wall_plug_efficiency,hydraulic_power_W,pump_efficiency,
    coil_nuclear_heat_W,cold_static_heat_W,cold_temperature_K,ambient_temperature_K,
    cryogenic_second_law_efficiency,tritium_processing_W=nothing,vacuum_W=nothing,utilities_W=nothing,
    fixed_services_W=nothing,winding_ohmic_W=0.,lead_electric_W=0.,refrigeration_lift_W=nothing,shaft_loads_W=nothing,
    shaft_motors=nothing,
    operating_evidence=nothing,fuel_feed_enthalpy_W=0.,fuel_feed_heater_efficiency=1.,allow_infeasible_cycles::Bool=false)
    components=(tritium_processing_W,vacuum_W,utilities_W)
    if fixed_services_W===nothing
        for (name,value) in zip((:tritium_processing_W,:vacuum_W,:utilities_W),components)
            isnothing(value) && throw(UndefKeywordError(name))
        end
        fixed=Dict("tritium_processing"=>tritium_processing_W,"vacuum"=>vacuum_W,"plant_utilities"=>utilities_W)
    else
        all(isnothing,components) || throw(ArgumentError("service total and components cannot be counted together"))
        fixed=Dict("fixed_services"=>fixed_services_W)
    end
    inputs=(auxiliary_deposited_W,hydraulic_power_W,coil_nuclear_heat_W,cold_static_heat_W,
        values(fixed)...,winding_ohmic_W,fuel_feed_enthalpy_W)
    all(x->isfinite(x)&&x>=0,inputs) &&
        all(x->isfinite(x)&&0<x<=1,(wall_plug_efficiency,pump_efficiency,cryogenic_second_law_efficiency,fuel_feed_heater_efficiency)) &&
        0<cold_temperature_K<ambient_temperature_K && !isempty(cycles) || throw(ArgumentError("invalid plant powers or efficiencies"))
    bop_feasible=all(c->c.feasible,cycles)
    bop_feasible || allow_infeasible_cycles || throw(DomainError(cycles,"infeasible thermodynamic cycle"))
    failed=findfirst(c->!c.feasible,cycles)
    failure_reason=bop_feasible ? nothing : get(cycles[failed],:failure_reason,"thermodynamic_cycle_infeasible")
    margin_T_K=minimum(get(c,:margin_T_K,Inf) for c in cycles)
    FusionConceptStage01.card_number(lead_electric_W) && 0<=lead_electric_W<=cold_static_heat_W ||
        throw(ArgumentError("lead Joule power must already be included in the static cold load"))
    cold=coil_nuclear_heat_W+cold_static_heat_W
    # Second-law efficiency relates real refrigerator work to Carnot work.
    transient=refrigeration_lift_W!==nothing || shaft_loads_W!==nothing
    transient && operating_evidence!==nothing && throw(ArgumentError("a single transient plant step cannot certify operating duty"))
    lift=something(refrigeration_lift_W,cold)
    FusionConceptStage01.card_number(lift) && lift>=0 || throw(ArgumentError("invalid heat lift"))
    cryo=lift*(ambient_temperature_K/cold_temperature_K-1)/cryogenic_second_law_efficiency
    loads=Dict("auxiliary_wall_plug"=>auxiliary_deposited_W/wall_plug_efficiency,
        "coolant_pumping"=>hydraulic_power_W/pump_efficiency,"cryogenic_refrigeration"=>cryo)
    merge!(loads,fixed)
    winding_ohmic_W>0 && (loads["winding_ohmic"]=winding_ohmic_W)
    lead_electric_W>0 && (loads["current_leads"]=lead_electric_W)
    fuel_heater_power_W=fuel_feed_enthalpy_W/fuel_feed_heater_efficiency
    fuel_heater_power_W>0 && (loads["fuel_feed_heating"]=fuel_heater_power_W)
    gross_thermal=sum(c.gross_electric_W for c in cycles)
    rotor_W=0.
    rejection=sum(c.heat_rejection_W for c in cycles)
    if shaft_loads_W!==nothing
        bop_feasible && length(shaft_loads_W)==length(cycles) &&
            all(x->FusionConceptStage01.card_number(x) && x>=0,shaft_loads_W) ||
            throw(ArgumentError("one nonnegative shaft demand per feasible cycle required"))
        gross_thermal=0.
        for (c,demand) in zip(cycles,shaft_loads_W)
            efficiency=c.gross_electric_W/c.shaft_net_W
            0<efficiency<=1 || throw(DomainError(efficiency,"invalid alternator efficiency"))
            gross_thermal+=demand*efficiency
            rejection+=demand*(1-efficiency)-c.generator_loss_W
            rotor_W+=c.shaft_net_W-demand
        end
    end
    # Motor input is metered at the electrical bus, separately from
    # alternator output. Only delivered shaft work charges the rotor.
    if shaft_motors!==nothing
        shaft_loads_W!==nothing && length(shaft_motors)==length(cycles) ||
            throw(ArgumentError("one motor control per resolved shaft required"))
        input=0.
        for (motor,demand) in zip(shaft_motors,shaft_loads_W)
            W,η=motor.electric_W,motor.efficiency
            FusionConceptStage01.card_number(W) && W>=0 && FusionConceptStage01.card_number(η) && 0<η<=1 &&
                (iszero(W) || iszero(demand)) || throw(ArgumentError("invalid motor or simultaneous generation"))
            input+=W
            rejection+=W*(1-η)
            rotor_W+=W*η
        end
        loads["shaft_recharge"]=input
    end
    gross_dec=dec===nothing ? 0. : dec.gross_electric_W
    if dec!==nothing
        terms=(dec.incident_ion_power_W,dec.gross_electric_W,dec.waste_heat_W,dec.secondary_electron_escape_W)
        all(x->isfinite(x)&&x>=0,terms) &&
            isapprox(first(terms),sum(Base.tail(terms));rtol=1e-12,atol=0) ||
            throw(ArgumentError("DEC ion input must close against electricity, heat and escaping secondaries"))
    end
    available_gross=gross_thermal+gross_dec
    gross=bop_feasible ? available_gross : 0.0
    recirc=sum(values(loads));net=gross-recirc
    heat_in=sum(c.heat_input_W for c in cycles)
    ion_in=dec===nothing ? 0. : dec.incident_ion_power_W
    secondary=dec===nothing ? 0. : dec.secondary_electron_escape_W
    waste=rejection+(available_gross-gross)+(dec===nothing ? 0. : dec.waste_heat_W)+lift+cryo+
        (loads["auxiliary_wall_plug"]-auxiliary_deposited_W)+(loads["coolant_pumping"]-hydraulic_power_W)+
        sum(values(fixed))+winding_ohmic_W+fuel_heater_power_W-fuel_feed_enthalpy_W
    F=FusionConceptStage01;SI=F.Types
    unit=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    typed(x)=F.TypedPhysicalValue(Float64(x),unit)
    transfers=Dict("thermal_input"=>typed(heat_in),"ion_input"=>typed(ion_in),"cold_heat_input"=>typed(cold-lead_electric_W),
        "electric_recirculating_input"=>typed(recirc),"gross_electric_output"=>typed(-gross),
        "rejected_heat"=>typed(-waste),"secondary_electron_escape"=>typed(-secondary),
        "auxiliary_transfer_to_plasma"=>typed(-auxiliary_deposited_W),
        "pump_work_transfer_to_coolant"=>typed(-hydraulic_power_W))
    if transient
        transfers["cold_storage"]=typed(lift-cold)
        transfers["rotor_storage"]=typed(-rotor_W)
    end
    fuel_feed_enthalpy_W>0 && (transfers["fuel_feed_transfer_to_plasma"]=typed(-fuel_feed_enthalpy_W))
    scale=max(heat_in+ion_in+cold-lead_electric_W+recirc,gross+waste+secondary+auxiliary_deposited_W+hydraulic_power_W+
        fuel_feed_enthalpy_W,floatmin(Float64))
    audit=F.independent_balance(typed(0.),typed(0.),transfers;required=collect(keys(transfers)),scale,tolerance=1e-6)
    boundaries=Dict{String,Any}(id=>Dict("domain"=>"electric","energy_input_J"=>power,"energy_output_J"=>0.) for (id,power) in loads)
    boundaries["gross_generation"]=Dict("domain"=>"electric","energy_input_J"=>0.,"energy_output_J"=>gross)
    uses=Dict{String,String}(id=>"input" for id in keys(loads));uses["gross_generation"]="useful_output"
    definition=Dict("complete_electric_boundary"=>true,
        "basis"=>"one-second complete measured thermal-electric boundary; all declared services included",
        "recirculating_inputs"=>sort!(collect(keys(loads))),"gross_electric_outputs"=>["gross_generation"])
    regime="unverified"
    if operating_evidence!==nothing
        regime=get(operating_evidence,"operating_regime","")
        defect=get(operating_evidence,"relative_defect",nothing)
        get(operating_evidence,"status","")=="within_tolerance" &&
            defect isa Real && !(defect isa Bool) && 0<=defect<1e-6 &&
            regime in ("steady","closed_cycle","quasi_stationary_burn_window") ||
            throw(ArgumentError("coupled operating evidence is incomplete"))
    end
    finite_window=regime=="quasi_stationary_burn_window"
    if finite_window
        scope=get(operating_evidence,"scope","")
        duration=get(operating_evidence,"window_duration_s",nothing)
        drifts=[get(operating_evidence,k,nothing) for k in ("relative_power_drift","relative_storage_drift")]
        scope isa AbstractString && !isempty(strip(scope)) &&
            duration isa Real && !(duration isa Bool) && isfinite(duration) && duration>0 &&
            all(x->x isa Real && !(x isa Bool) && 0<=x<=.1,drifts) ||
            throw(ArgumentError("quasi-stationary electrical boundary needs the audited burn window and drift bounds"))
        definition["basis"]="one-second equivalent electrical boundary using audited burn-window mean powers"
    end
    # The legacy power ledger evaluates constant mean boundary powers over one second.
    energy=Dict("status"=>audit.status=="within_tolerance" ? "computed" : "balance_failed",
        "operating_regime"=>finite_window ? "steady" : regime,"balance_defect_J"=>audit.defect)
    gain=F.Accounting.system_engineering_gain(energy,boundaries,definition;uses)
    if !bop_feasible
        gain["status"]="infeasible"
        gain["reason"]=failure_reason
    end
    if finite_window
        gain["operating_regime"]=regime
        gain["scope"]=operating_evidence["scope"]
        gain["window_duration_s"]=operating_evidence["window_duration_s"]
    end
    (;gross_electric_W=gross,recirculating_electric_W=recirc,net_electric_W=net,loads,
        rejected_heat_W=waste,coil_cold_heat_W=cold,refrigeration_lift_W=lift,rotor_storage_W=rotor_W,
        diagnostic_Q_eng=bop_feasible ? (recirc>0 ? net/recirc : nothing) : -1.0,
        bop_feasible,failure_reason,margin_T_K,
        Q_eng=gain,balance=audit,electric_boundaries=boundaries,definition,
        full_physics_verified_net_gain=false,numerical_floor_injection_J=0.)
end

# Only the final accounting reductions use exact arithmetic. A rounded
# subtotal can erase a small load before cancellation against generation.
function electric_endpoint(x::Rational{BigInt},direction)
    y=Float64(x,direction)
    isfinite(y) || throw(ArgumentError("electric interval exceeds meter range"))
    y
end

"""Conservative engineering-gain interval from bounded component powers.

These are input support intervals, not a confidence level. Temperature and
property uncertainty must already have been propagated through each cycle;
supplying only power intervals cannot bound an unknown thermal efficiency.
"""
function plant_electric_interval(gross_intervals,recirculating_intervals)
    valid(x)=length(x)==2 && all(v->v isa Real && !(v isa Bool) && isfinite(v),x) && 0<=x[1]<=x[2]
    !isempty(gross_intervals) && !isempty(recirculating_intervals) &&
        all(valid,gross_intervals) && all(valid,recirculating_intervals) ||
        throw(ArgumentError("bounded nonnegative plant component powers required"))
    totals(rows)=ntuple(i->sum(x->Rational{BigInt}(x[i]),rows),2)
    g0,g1=totals(gross_intervals)
    r0,r1=totals(recirculating_intervals)
    down(x)=electric_endpoint(x,RoundDown)
    up(x)=electric_endpoint(x,RoundUp)
    down(r0)>0 || throw(ArgumentError("recirculating input interval includes unresolved zero"))
    (;Q_eng_lower=down((g0-r1)/r1),Q_eng_upper=up((g1-r0)/r0),
        net_electric_lower_W=down(g0-r1),net_electric_upper_W=up(g1-r0),
        gross_electric_interval_W=(down(g0),up(g1)),recirculating_interval_W=(down(r0),up(r1)))
end

# Speed maps are dimensionless efficiencies measured on a fixed pressure
# schedule. Neither extrapolation nor recycling calibration nodes is allowed.
function service_efficiencies(c,speed)
    x=c["speed_rad_s"]
    turbine=c["turbine_efficiency"]
    compressor=c["compressor_efficiency"]
    length(x)==length(turbine)==length(compressor)>=2 && all(diff(x).>0) &&
        all(t->isfinite(t)&&t>0,x) && all(t->isfinite(t)&&0<t<=1,[turbine;compressor]) ||
        throw(ArgumentError("invalid turbomachinery calibration curve"))
    function at(v)
        first(x)<=v<=last(x) || throw(DomainError(v,"shaft outside calibrated map"))
        i=min(searchsortedlast(x,v),length(x)-1)
        a=(v-x[i])/(x[i+1]-x[i])
        interp(y)=y[i]+a*(y[i+1]-y[i])
        (interp(turbine),interp(compressor))
    end
    bound=c["absolute_efficiency_error"]
    holdout=c["holdout"]
    0<bound<1 && !isempty(holdout) && all(r->!(r["speed_rad_s"] in x),holdout) ||
        throw(ArgumentError("missing independent speed holdout"))
    error=maximum(holdout) do r
        t,k=at(r["speed_rad_s"])
        0<r["turbine"]<=1 && 0<r["compressor"]<=1 || throw(ArgumentError("invalid efficiency reference"))
        max(abs(t-r["turbine"]),abs(k-r["compressor"]))
    end
    t,k=at(speed)
    error<=bound && bound<min(t,k) && max(t,k)+bound<=1 ||
        throw(DomainError(error,"off-design map outside validated efficiency envelope"))
    (;turbine_efficiency=t,compressor_efficiency=k,error,bound)
end

"""Exact mixed secondary excess enthalpy under constant mass flow.
The output is time averaged over dt, not the endpoint flow times dt.
"""
function secondary_residence(c,h,flow,heat,dt)
    mass=c["mass_kg"]
    limits=c["enthalpy_limits_J_kg"]
    all(x->isfinite(x) && x>0,(mass,h,flow,heat,dt)) && length(limits)==2 &&
        0<first(limits)<=h<=last(limits)<Inf || throw(ArgumentError("invalid secondary residence inputs"))
    x=dt*flow/mass
    target=heat/flow
    delta=(target-h)*(-expm1(-x))
    after=h+delta
    first(limits)<=min(after,target)<=max(after,target)<=last(limits) ||
        throw(DomainError(after,"secondary enthalpy outside declared domain"))
    average=target+(h-target)*(-expm1(-x)/x)
    output=flow*average
    storage=mass*delta
    defect=abs(dt*(heat-output)-storage)/max(dt*heat,dt*output,abs(storage))
    defect<1e-12 && output>0 || throw(DomainError(defect,"secondary enthalpy imbalance"))
    (;after,output,storage,defect)
end

# Total Cp(T)=C0+slope*(T-Tref), J/K. Integral of Cp/T is the entropy
# change and sets the reversible refrigerator work on the same interval.
function cold_enthalpy_step(T,Q,C0,slope,reference,ambient)
    C=C0+slope*(T-reference)
    disc=C^2+2slope*Q
    C>0 && disc>0 && 0<T<ambient || throw(DomainError(T,"invalid cold heat capacity"))
    delta=2Q/(C+sqrt(disc))
    0<T+delta<ambient || throw(DomainError(delta,"cold heat lift outside thermal domain"))
    entropy=(C0-slope*reference)*log1p(delta/T)+slope*delta
    mean_K=iszero(Q) ? T : Q/entropy
    storage=delta*(C+slope*delta/2)
    isapprox(storage,Q;rtol=1e-12,atol=0) && 0<mean_K<ambient ||
        throw(ArgumentError("cold enthalpy integral mismatch"))
    (;delta,mean_K,storage,availability=storage-ambient*entropy)
end
