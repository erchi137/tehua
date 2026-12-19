# Ideal quasi-steady models; their numerical reference does not establish
# material properties or decay of an actual prior transient. Source:
# https://engineeringlibrary.org/reference/conduction-heat-transfer-doe-handbook

"""Check the declared variation time against connected temperatures and rates.

Only directly connected thermal energy stores or constant temperatures are
accepted. A different temperature expression is reported as unknown, rather
than silently treating its derivative as zero. This does not establish that
an earlier wall transient has decayed.
"""
function r05_cylinder_trajectory_applicability(candidate::Candidate,samples,op::HyperOperator)
    function source(operator,port)
        matches=filter(c->c.target.operator==operator && c.target.port==port,candidate.connections)
        length(matches)==1 || throw(ArgumentError("sampled timescale needs exactly one source for $operator.$port"))
        only(matches).source
    end
    function constant(ref,unit)
        obj=candidate.operators[ref.operator]
        obj.kind==:input_data || throw(ArgumentError("sampled timescale requires a constant input for $(ref.operator)"))
        port=obj.outputs[ref.port]
        value=port.value
        value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError("sampled timescale input is not a finite scalar"))
        Float64(value)*unit_conversion_factor(port.type.physical.unit,parse_si_unit(unit))
    end
    declared=constant(source(op.id,"variation_time"),"s")
    declared>0 || throw(ArgumentError("declared variation time must be positive"))
    function endpoint(port)
        ref=source(op.id,port);temperature_op=candidate.operators[ref.operator]
        if temperature_op.kind==:input_data
            value=constant(ref,"K")
            return sample->(value,0.0)
        end
        get(temperature_op.metadata,"semantic_kind","")=="derived_temperature" ||
            throw(ArgumentError("temperature derivative is unavailable for $(ref.operator)"))
        ref.port=="value" || throw(ArgumentError("temperature source is not its declared value port"))
        node=temperature_op.ast[temperature_op.root]
        node.op==:divide && node.args==["\$energy","\$capacity"] && node.factor==1.0 ||
            throw(ArgumentError("temperature expression is not the declared energy/capacity mapping"))
        energy_ref=source(temperature_op.id,"energy");capacity_ref=source(temperature_op.id,"capacity")
        energy_ref.port=="value" && candidate.operators[energy_ref.operator].kind==:state ||
            throw(ArgumentError("thermal energy source is not a state value"))
        cap=constant(capacity_ref,"J/K");cap>0 || throw(ArgumentError("thermal capacity must be positive"))
        sample->begin
            blocks=filter(b->b.operator_id==energy_ref.operator,sample.state_index.blocks)
            length(blocks)==1 || throw(ArgumentError("thermal energy state is unavailable"))
            block=only(blocks)
            block.rate_range===nothing && throw(ArgumentError("thermal energy rate is unavailable"))
            factor=unit_conversion_factor(parse_si_unit(block.unit),parse_si_unit("J"))
            t=only(view(sample.y,block.value_range))*factor/cap
            dt=only(view(sample.ydot,block.rate_range))*factor/cap
            isfinite(t) && t>0 && isfinite(dt) || throw(ArgumentError("thermal sample is invalid"))
            (t,dt)
        end
    end
    from=endpoint("temperature_from");to=endpoint("temperature_to")
    minimum_time=Inf
    for sample in samples
        (a,da)=from(sample);(b,db)=to(sample)
        delta=abs(a-b); delta>1e-12 || throw(ArgumentError("temperature contrast timescale is undefined"))
        da==0 || (minimum_time=min(minimum_time,abs(a/da)))
        db==0 || (minimum_time=min(minimum_time,abs(b/db)))
        difference_rate=abs(da-db)
        difference_rate==0 || (minimum_time=min(minimum_time,delta/difference_rate))
    end
    met=minimum_time>=declared
    Dict{String,Any}("status"=>(met ? "met" : "not_met"),"declared_variation_time_s"=>declared,
        "minimum_sampled_variation_time_s"=>(isfinite(minimum_time) ? minimum_time : "unbounded_at_samples"),
        "reason"=>(met ? "sampled variation bound met" : "actual sampled variation is faster than declared"),
        "scope"=>"saved temperature and temperature-difference rates only; prior wall transient remains unverified")
end

function r05_register_cylinder_conduction!()
    scalar(unit) = TypeSpec(unit, :scalar)
    types = Dict("temperature_from" => scalar("K"), "temperature_to" => scalar("K"),
        "conductivity" => scalar("W/(m K)"), "inner_radius" => scalar("m"),
        "outer_radius" => scalar("m"), "axial_length" => scalar("m"),
        "diffusivity" => scalar("m^2/s"), "variation_time" => scalar("s"))
    order = ["temperature_from", "temperature_to", "conductivity", "inner_radius",
        "outer_radius", "axial_length", "diffusivity", "variation_time"]
    function domain(v, domain_kind)
        ri, ro = v["inner_radius"], v["outer_radius"]
        ri > 0 && ro > ri && v["axial_length"] > 0 && v["conductivity"] > 0 &&
            v["diffusivity"] > 0 && 1.0 <= v["temperature_to"] <= 10000.0 &&
            v["variation_time"] >= 10 * (ro - ri)^2 / v["diffusivity"] || return false
        ratio = (ro - ri) / ri
        domain_kind == :thin ? ratio <= 0.01 :
            domain_kind == :radial ? 0.01 < ratio <= 10.0 : ratio <= 10.0
    end
    # The exact radial ideal equation is also registered as a separate
    # reference category so that a declared alternative can be reassembled at
    # the same thin-wall inputs without changing default selection or creating
    # overlapping equal-priority contracts in the production category.
    for (thin, id, category, domain_kind) in (
        (true, "r05_thin_cylindrical_conduction", "cylindrical_wall_heat_transfer", :thin),
        (false, "r05_radial_cylindrical_conduction", "cylindrical_wall_heat_transfer", :radial),
        (false, "r05_radial_ideal_reference", "cylindrical_wall_heat_transfer_reference", :reference))
        contract = ClosureContract(id, category, id,
            types, order, Dict{String,Float64}(), scalar("W"), NaN, 1.0, 10000.0,
            true, 10, thin ? "thin-wall steady conduction" : "radial steady conduction",
            "unknown physical model error; thin-wall curvature error is separately bounded",
            "DOE-HDBK-1012/2-92, Conduction Heat Transfer, Fourier law and cylindrical conduction",
            ["homogeneous constant conductivity", "prescribed surface temperatures", "negligible axial/end heat flow",
             "quasi-steady use assumes prior transients have decayed; timescale criterion alone does not prove this"],
            Dict{String,Any}[])
        register_semantic_model!(contract, v -> begin
            t1,t2,k,ri,ro,ell,_,_ = v
            q = thin ? 2pi * ri * ell * k * (t1-t2) / (ro-ri) :
                       2pi * ell * k * (t1-t2) / log(ro/ri)
            (q, Dict{String,Any}())
        end; applicability_check = v -> domain(v, domain_kind),
            trajectory_applicability_check = r05_cylinder_trajectory_applicability,
            applicability_description = "both surface temperatures in [1, 10000] K; positive radii, conductivity, length and diffusivity; declared variation time >= 10 diffusion times; " *
                (domain_kind == :thin ? "0 < wall/radius <= 0.01" :
                 domain_kind == :radial ? "0.01 < wall/radius <= 10" : "0 < wall/radius <= 10"))
    end
end

r05_register_cylinder_conduction!()
