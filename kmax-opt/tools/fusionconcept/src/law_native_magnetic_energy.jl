"""Measure linked Green self/mutual field energy against actual DAE samples.

This adapter requires the solved current-rate induction, exact field/flux/circuit
connections and measured charge-continuity identity. For explicitly declared
moving geometry it also checks that the actual mesh-position rate is the
electric kernel's vertex velocity and exposes its mechanical boundary power.
Discrete storage defects are never treated as physical loss.
"""
const NATIVE_SYSTEM_ENERGY_BALANCE_TOLERANCE = 1e-2

function native_magnetic_energy_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=NATIVE_SYSTEM_ENERGY_BALANCE_TOLERANCE)
    records=Dict{String,Any}();issues=String[];widths=diff(Float64[s.time for s in samples])
    function arg(op,i)
        node=op.ast[op.root];ref=String(node.args[i]);startswith(ref,"\$") || throw(ArgumentError("field primitive input must be connected"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("field primitive input is ambiguous"));only(edges).source
    end
    function connected(op,port)
        edges=filter(e->e.target.operator==op.id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("field input connection is ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    function sample_input(sample,ref)
        op=candidate.operators[ref.operator]
        op.kind==:input_data && haskey(op.outputs,ref.port) || throw(ArgumentError("Green kernel input is not a declared input"))
        with_evaluation_inputs(candidate,sample) do
            deepcopy(op.outputs[ref.port].value)
        end
    end
    for (id,field) in candidate.operators
        spec=get(field.metadata,"native_magnetic_energy",nothing);spec===nothing && continue
        try
            require_consistent_evaluation_inputs(candidate,samples)
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("self_id","mutual_id","self_owner","mutual_owner","electric_operator","flux_operator","flux_equation",
                 "circuit_equation","continuity_equation","geometry_equation","field_equation","joule_operator",
                 "thermal_equation","thermal_port","momentum_equation","momentum_force_port","basis")) || throw(ArgumentError("magnetic energy declaration is incomplete"))
            field.kind==:ast && field.root!==nothing && field.ast[field.root].op==:em_field_biot_savart ||
                throw(ArgumentError("magnetic energy source is not the actual Green-field primitive"))
            electric=candidate.operators[String(spec["electric_operator"])];flux=candidate.operators[String(spec["flux_operator"])]
            fluxeq=candidate.operators[String(spec["flux_equation"])];circuit=candidate.operators[String(spec["circuit_equation"])]
            relaxation=get(spec,"relaxation_exchange",nothing);relaxed=relaxation!==nothing
            continuity=candidate.operators[String(spec["continuity_equation"])];geometry=candidate.operators[String(spec["geometry_equation"])]
            beq=candidate.operators[String(spec["field_equation"])];joule=candidate.operators[String(spec["joule_operator"])]
            thermal=candidate.operators[String(spec["thermal_equation"])];momentum=candidate.operators[String(spec["momentum_equation"])]
            electric.kind==:ast && electric.ast[electric.root].op==:em_electric_field && length(electric.ast[electric.root].args)>=7 ||
                throw(ArgumentError("actual electric field omits the plasma current time derivative"))
            flux.kind==:ast && flux.ast[flux.root].op==:em_flux_linkage || throw(ArgumentError("actual plasma-coil flux primitive is missing"))
            fluxeq.kind==:equation && fluxeq.ast[fluxeq.root].op==:subtract && length(fluxeq.ast[fluxeq.root].args)==2 ||
                throw(ArgumentError("flux equation must be an actual connected residual"))
            circuit.kind==:equation && circuit.ast[circuit.root].op==:em_circuit_rl || throw(ArgumentError("actual circuit primitive is missing"))
            continuity.kind==:equation && continuity.ast[continuity.root].op==:em_current_continuity || throw(ArgumentError("actual charge continuity primitive is missing"))
            geometry.kind==:equation && geometry.ast[geometry.root].op==:spatial_balance || throw(ArgumentError("actual field geometry equation is missing"))
            beq.kind==:equation && beq.ast[beq.root].op==:subtract && joule.kind==:ast && joule.ast[joule.root].op==:em_joule_heat &&
                thermal.kind==:equation && thermal.ast[thermal.root].op==:spatial_balance && momentum.kind==:equation && momentum.ast[momentum.root].op==:spatial_balance ||
                throw(ArgumentError("field, thermal or momentum exchange primitive is missing"))
            for (a,b) in ((arg(field,1),arg(electric,1)),(arg(field,2),arg(electric,2)),(arg(field,1),arg(flux,1)),
                          (arg(field,2),arg(flux,2)),(arg(field,3),arg(electric,3)),(arg(field,3),arg(flux,3)),
                          (arg(field,6),arg(electric,6)),(arg(field,6),arg(flux,5)),(arg(field,1),arg(geometry,3)),
                          (arg(field,2),arg(geometry,4)))
                same(a,b) || throw(ArgumentError("actual field source, geometry or core connections differ"))
            end
            J=arg(field,5);I=arg(field,4);jr=arg(electric,7);ir=arg(electric,4)
            same(J,arg(flux,4)) && same(J,arg(continuity,1)) && J.port=="value" && jr.operator==J.operator && jr.port=="rate" ||
                throw(ArgumentError("field, flux and continuity do not consume the actual dynamic current and rate"))
            I.port=="value" && ir.operator==I.operator && ir.port=="rate" && same(ir,arg(circuit,1)) && same(I,arg(circuit,2)) ||
                throw(ArgumentError("field and circuit do not share the actual current and rate"))
            if relaxed
                relaxation isa AbstractDict && all(k->get(relaxation,k,nothing) isa AbstractString && !isempty(strip(relaxation[k])),
                    ("work_operator","computed_rate_operator","scaled_linkage_operator","scaled_current_operator",
                     "reserve_state","reserve_balance","reserve_rate_operator","basis")) ||
                    throw(ArgumentError("flux relaxation exchange provenance is incomplete"))
                fluxeq.ast[fluxeq.root].args==["\$rate","target_rate"] && haskey(fluxeq.ast,"target_rate") &&
                    fluxeq.ast["target_rate"].op==:divide && fluxeq.ast["target_rate"].args==["flux_error","\$relaxation_time"] &&
                    haskey(fluxeq.ast,"flux_error") && fluxeq.ast["flux_error"].op==:subtract &&
                    fluxeq.ast["flux_error"].args==["\$computed","\$state"] ||
                    throw(ArgumentError("actual flux relaxation equation differs"))
                fluxstate=connected(fluxeq,"state");computed=connected(fluxeq,"computed")
            else
                fluxeq.ast[fluxeq.root].args==["\$state","\$computed"] || throw(ArgumentError("actual flux equality differs"))
                fluxstate=arg(fluxeq,1);computed=arg(fluxeq,2)
            end
            fluxstate.port=="value" && computed.operator==flux.id && computed.port=="value" || throw(ArgumentError("flux algebraic equality is not linked to the actual field"))
            frate=arg(circuit,6);frate.operator==fluxstate.operator && frate.port=="rate" || throw(ArgumentError("circuit does not use the actual linked flux rate"))
            if relaxed
                same(connected(fluxeq,"rate"),frate) || throw(ArgumentError("flux response rate differs from the circuit"))
                work=candidate.operators[String(relaxation["work_operator"])];cr=candidate.operators[String(relaxation["computed_rate_operator"])]
                scaled=candidate.operators[String(relaxation["scaled_linkage_operator"])];jscaled=candidate.operators[String(relaxation["scaled_current_operator"])]
                rateop=candidate.operators[String(relaxation["reserve_rate_operator"])];balance=candidate.operators[String(relaxation["reserve_balance"])]
                work.kind==:ast && work.ast[work.root].op==:multiply && work.ast[work.root].args==["\$current","difference"] &&
                    work.ast["difference"].op==:subtract && work.ast["difference"].args==["\$computed_rate","\$relaxed_rate"] &&
                    same(connected(work,"current"),I) && same(connected(work,"relaxed_rate"),frate) &&
                    same(connected(work,"computed_rate"),(operator=cr.id,port="value")) ||
                    throw(ArgumentError("actual relaxation work does not use the connected current and flux rates"))
                cr.kind==:ast && cr.ast[cr.root].op==:divide && cr.ast[cr.root].args==["\$flux","\$time"] &&
                    same(connected(cr,"flux"),(operator=scaled.id,port="value")) &&
                    jscaled.kind==:ast && jscaled.ast[jscaled.root].op==:multiply &&
                    jscaled.ast[jscaled.root].args==["\$rate","\$time"] && same(connected(jscaled,"rate"),jr) &&
                    same(connected(jscaled,"time"),connected(cr,"time")) ||
                    throw(ArgumentError("Green flux derivative does not use the actual current rate and common time scale"))
                scaled.kind==:ast && scaled.ast[scaled.root].op==:em_flux_linkage &&
                    same(arg(scaled,4),(operator=jscaled.id,port="value")) &&
                    all(i->same(arg(scaled,i),arg(flux,i)),(1,2,3,5)) ||
                    throw(ArgumentError("Green flux derivative does not use the actual fixed geometry and sources"))
                for key in ("periodic_image_layers","periodic_pairs","boundary_faces","boundary_kinds","region_ids","phase07_sheet_source")
                    isequal(get(scaled.metadata,key,nothing),get(flux.metadata,key,nothing)) ||
                        throw(ArgumentError("Green flux derivative uses different physical geometry metadata: $key"))
                end
                timesource=connected(cr,"time");timeop=candidate.operators[timesource.operator]
                timeop.kind==:input_data && haskey(timeop.outputs,timesource.port) ||
                    throw(ArgumentError("Green derivative time scale is not a declared input"))
                all(samples) do sample
                    value=sample_input(sample,timesource)
                    value isa Real && isfinite(value) && value>0
                end || throw(ArgumentError("Green derivative time scale is not an actual positive input"))
                rateop.kind==:ast && rateop.ast[rateop.root].op==:negate && rateop.ast[rateop.root].args==["\$work"] &&
                    same(connected(rateop,"work"),(operator=work.id,port="value")) && balance.kind==:equation &&
                    balance.ast[balance.root].op==:subtract && balance.ast[balance.root].args==["\$rate","\$computed"] &&
                    same(connected(balance,"computed"),(operator=rateop.id,port="value")) &&
                    same(connected(balance,"rate"),(operator=String(relaxation["reserve_state"]),port="rate")) ||
                    throw(ArgumentError("relaxation work is not connected to the actual finite reserve balance"))
            end
            phi=arg(electric,5);same(phi,arg(continuity,2)) || throw(ArgumentError("electric field and continuity potential differ"))
            bstate=arg(beq,1);bcomputed=arg(beq,2)
            bcomputed.operator==id && bcomputed.port=="value" && same(arg(joule,1),J) && same(arg(joule,2),(operator=electric.id,port="value")) &&
                same(arg(joule,3),bstate) || throw(ArgumentError("actual Joule heat does not share the field, current and magnetic state"))
            tedges=filter(e->e.target.operator==thermal.id && e.target.port==String(spec["thermal_port"]),candidate.connections)
            length(tedges)==1 && only(tedges).source.operator==joule.id && only(tedges).source.port=="value" ||
                throw(ArgumentError("actual Joule heat is not connected to its thermal equation"))
            tleaves=equation_source_leaves(candidate,thermal,String(thermal.ast[thermal.root].args[8]))
            length(filter(x->x.kind==:port && x.source_operator==joule.id && x.source_port=="value" && x.coefficient==1.0,tleaves))==1 ||
                throw(ArgumentError("Joule heat is not an actual positive thermal source"))
            fedges=filter(e->e.target.operator==momentum.id && e.target.port==String(spec["momentum_force_port"]),candidate.connections)
            length(fedges)==1 || throw(ArgumentError("actual momentum force connection is missing"))
            force=candidate.operators[only(fedges).source.operator]
            force.kind==:ast && force.root!==nothing && force.ast[force.root].op==:em_lorentz_force &&
                same(arg(force,1),J) && same(arg(force,2),bstate) && same(arg(joule,4),arg(momentum,5)) ||
                throw(ArgumentError("Lorentz work is not connected to the same actual current, field and velocity"))
            ids=(String(spec["self_id"]),String(spec["mutual_id"]));ids[1]!=ids[2] && !any(x->haskey(records,x),ids) || throw(ArgumentError("magnetic inventory identity is repeated"))
            geometry_boundary=get(spec,"geometry_boundary_id",nothing);moving=geometry_boundary!==nothing
            # The quadratic/bilinear backward-Euler identities below require
            # the actual Green geometry and kernel inputs to be time-invariant.
            # Do not apply a fixed-geometry correction to moving sources.
            fixed_green_geometry=!moving && all(i->candidate.operators[arg(field,i).operator].kind==:input_data,(1,2,3,6))
            invariant_inputs=moving ? (2,3,6) : (1,2,3,6)
            for i in invariant_inputs
                ref=arg(field,i)
                candidate.operators[ref.operator].kind==:input_data || continue
                kernel_values=[sample_input(sample,ref) for sample in samples]
                all(value->isequal(value,first(kernel_values)),kernel_values) ||
                    throw(ArgumentError("Green geometry or kernel input changes within the accounting window"))
            end
            # A moving free-space mesh has its own exact finite-step identity:
            # compare the old current on both actual meshes, then separate the
            # current quadratic term and the actual instantaneous geometry work.
            # Other geometries keep their existing uncorrected assessment.
            moving_green_discrete=moving && all(i->candidate.operators[arg(field,i).operator].kind==:input_data,(2,3,6)) &&
                Int(get(field.metadata,"periodic_image_layers",-1))==0
            if moving
                geometry_boundary isa AbstractString && !isempty(strip(geometry_boundary)) || throw(ArgumentError("moving field needs an explicit mechanical boundary identity"))
                length(electric.ast[electric.root].args)==11 || throw(ArgumentError("moving field needs actual current, magnetic field and vertex velocity inputs"))
                get(electric.metadata,"output_frame","moving_surface")=="lab" ||
                    throw(ArgumentError("moving field power accounting requires the actual lab-frame electric output"))
                coords=arg(field,1);mesh_rate=arg(electric,11)
                candidate.operators[coords.operator].kind==:state && coords.port=="value" &&
                    mesh_rate.operator==coords.operator && mesh_rate.port=="rate" && same(mesh_rate,arg(geometry,6)) ||
                    throw(ArgumentError("moving field vertex velocity is not the actual connected mesh-position rate"))
                same(arg(electric,8),bstate) && same(arg(electric,10),J) || throw(ArgumentError("moving electric field does not share actual magnetic/current states"))
                mesh_cells=arg(electric,9);cellop=candidate.operators[mesh_cells.operator]
                cellop.kind==:ast && cellop.root!==nothing && cellop.ast[cellop.root].op==:spatial_vertex_to_cell_mean &&
                    same(arg(cellop,1),mesh_rate) && same(arg(cellop,2),coords) && same(arg(cellop,3),arg(geometry,4)) ||
                    throw(ArgumentError("moving field cell velocity is not the actual vertex-to-cell mesh velocity"))
            end
            values_self=Float64[];values_mutual=Float64[];selfrows=Dict{String,Any}[];mutualrows=Dict{String,Any}[];max_identity=0.0
            function block_value(sample,ref,unit;rate=false)
                state=candidate.operators[ref.operator];state.kind==:state || throw(ArgumentError("field current or flux is not an actual state"))
                b=only(filter(x->x.operator_id==ref.operator,sample.state_index.blocks));range=rate ? b.rate_range : b.value_range
                range===nothing && throw(ArgumentError("field state has no actual differential rate"))
                port=rate ? "rate" : "value";data=rate ? sample.ydot[range] : sample.y[range]
                Float64.(data).*unit_conversion_factor(state.outputs[port].type.physical.unit,parse_si_unit(unit))
            end
            for (k,sample) in enumerate(samples)
                ft=sample.operator_traces[id];et=sample.operator_traces[electric.id];ct=sample.equation_traces[continuity.id]
                gt=sample.equation_traces[geometry.id];gn=String(geometry.root);vol=Float64.(vec(gt[gn*".cell_measures"]))
                moving || all(iszero,Float64.(vec(gt[gn*".cell_measure_rate"]))) ||
                    throw(ArgumentError("moving field geometry requires its actual mechanical boundary"))
                String(ft[String(field.root)*".field_boundary_model"])=="free space; field decays at infinity" ||
                    throw(ArgumentError("field energy requires its actual declared free-space boundary"))
                j=reshape(block_value(sample,J,"A/m^2"),3,length(vol));current=only(block_value(sample,I,"A"));current_rate=only(block_value(sample,ir,"A/s";rate=true))
                psi=only(block_value(sample,fluxstate,"Wb"));psidot=only(block_value(sample,frate,"Wb/s";rate=true))
                us=Float64(ft[String(field.root)*".plasma_self_energy_green_all_space_J"])
                um=Float64(ft[String(field.root)*".coil_plasma_mutual_energy_green_all_space_J"])
                greenpsi=Float64(ft[String(field.root)*".plasma_coil_flux_linkage_Wb"])
                all(isfinite,(us,um,greenpsi,current,current_rate,psi,psidot)) || throw(ArgumentError("actual field energy samples are nonfinite"))
                abs(um-current*greenpsi)<=1e-10*max(abs(um),abs(current*greenpsi),1e-12) || throw(ArgumentError("mutual energy differs from actual Green flux"))
                computed_flux=Float64(sample.operator_traces[flux.id][String(flux.root)])
                abs(computed_flux-greenpsi)<=1e-10*max(abs(computed_flux),abs(greenpsi),1e-18) ||
                    throw(ArgumentError("actual flux and Green interaction use different source energies"))
                flux_residual=Float64(sample.equation_traces[fluxeq.id][String(fluxeq.root)])
                if relaxed
                    etrace=sample.equation_traces[fluxeq.id]
                    error_value=Float64(etrace["flux_error"]);target_rate=Float64(etrace["target_rate"])
                    abs(error_value-(computed_flux-psi))<=1e-10*max(abs(error_value),abs(computed_flux),abs(psi),1e-18) &&
                        abs(flux_residual-(psidot-target_rate))<=1e-10*max(abs(flux_residual),abs(psidot),abs(target_rate),1e-18) ||
                        throw(ArgumentError("actual flux relaxation does not reconstruct its residual"))
                else
                    abs((psi-computed_flux)-flux_residual)<=1e-10*max(abs(psi),abs(computed_flux),abs(flux_residual),1e-18) ||
                        throw(ArgumentError("actual flux equality does not reconstruct its residual"))
                end
                push!(values_self,us);push!(values_mutual,um)
                k==1 && continue
                eroot=String(electric.root);es=Matrix{Float64}(et[eroot*".plasma_self_inductive_electric_field_V_m"])
                ec=Matrix{Float64}(et[eroot*".coil_inductive_electric_field_V_m"])
                ep=Matrix{Float64}(et[eroot*".electrostatic_electric_field_V_m"])
                all(size(x)==size(j) for x in (es,ec,ep)) || throw(DimensionMismatch("field electric components differ from current shape"))
                geometry_power=Float64(et[eroot*".green_source_geometry_power_W"])
                isfinite(geometry_power) && (moving || iszero(geometry_power)) || throw(ArgumentError("moving field geometry needs a real mechanical counterpart"))
                pself=-sum(j.*es.*reshape(vol,1,:));pcoil=-sum(j.*ec.*reshape(vol,1,:));pmut=greenpsi*current_rate
                coil_error=abs(pcoil-pmut)/max(abs(pcoil),abs(pmut),1e-12)
                coil_error<=1e-8 || throw(ArgumentError("coil field work does not match the actual Green mutual flux"));max_identity=max(max_identity,coil_error)
                potential=block_value(sample,phi,"V");raw=Float64.(vec(ct[String(continuity.root)*".current_divergence_integral_A"]))
                length(potential)==length(raw)==length(vol) || throw(DimensionMismatch("charge continuity potential/cell shape differs"))
                cell_electric_work=j.*ep.*reshape(vol,1,:)
                boundary=get(ct,String(continuity.root)*".boundary_cell_current_A",zeros(length(raw)))
                pphi=sum(cell_electric_work);dual=dot(potential,raw-boundary)
                # Near a solved divergence-free state both net values can be
                # tiny while real cell/component contributions cancel. Use
                # their measured gross work for the adjoint roundoff check.
                abs(pphi-dual)<=1e-8*max(sum(abs,cell_electric_work),sum(abs.(potential.*(raw-boundary))),1e-12) ||
                    throw(ArgumentError("electrostatic work does not match the actual charge-continuity residual"))
                jt=sample.operator_traces[joule.id];jroot=String(joule.root)
                electromatter=Float64.(vec(jt[jroot*".field_to_matter_power_W_m3"]))
                thermalpower=Float64.(vec(jt[jroot*".joule_heating_W_m3"]))
                mechanical=Float64.(vec(jt[jroot*".mechanical_lorentz_power_W_m3"]))
                length(electromatter)==length(thermalpower)==length(mechanical)==length(vol) || throw(DimensionMismatch("electromagnetic power cells differ"))
                for i in eachindex(vol)
                    rel=abs(electromatter[i]-thermalpower[i]-mechanical[i])/max(abs(electromatter[i]),abs(thermalpower[i])+abs(mechanical[i]),1e-12)
                    rel<=1e-10 || throw(ArgumentError("actual field work does not equal thermal and Lorentz work"));max_identity=max(max_identity,rel)
                end
                pex=current*psidot
                computed_rate=relaxed ? Float64(sample.operator_traces[String(relaxation["computed_rate_operator"])]["root"]) : psidot
                relaxation_power=relaxed ? Float64(sample.operator_traces[String(relaxation["work_operator"])]["root"]) : 0.0
                if relaxed
                    expected=current*(computed_rate-psidot)
                    abs(relaxation_power-expected)<=1e-10*max(abs(relaxation_power),abs(expected),1e-18) ||
                        throw(ArgumentError("actual relaxation power differs from connected field and circuit rates"))
                end
                self_processes=Dict("plasma_field_work"=>pself)
                moving && (self_processes["geometry_work"]=geometry_power)
                selfrow=Dict{String,Any}("time_s"=>sample.time,"signed_process_W"=>self_processes,"electrostatic_residual_W"=>pphi)
                mutualrow=Dict{String,Any}("time_s"=>sample.time,"signed_process_W"=>Dict("plasma_field_work"=>pmut,"circuit_exchange"=>pex),"electrostatic_residual_W"=>pphi)
                relaxed && (mutualrow["signed_process_W"]["relaxation_exchange"]=relaxation_power)
                if fixed_green_geometry || moving_green_discrete
                    dt=widths[k-1];previous=samples[k-1]
                    jprev=reshape(block_value(previous,J,"A/m^2"),size(j))
                    jdot=reshape(block_value(sample,J,"A/m^2/s";rate=true),size(j))
                    previous_current=only(block_value(previous,I,"A"))
                    previous_flux=relaxed ? Float64(previous.operator_traces[flux.id][String(flux.root)]) : only(block_value(previous,fluxstate,"Wb"))
                    current_flux=relaxed ? computed_flux : psi
                    current_flux_rate=relaxed ? computed_rate : psidot
                    function agrees(delta,integrated_rate)
                        all(i->abs(delta[i]-integrated_rate[i])<=1e-10*max(abs(delta[i]),abs(integrated_rate[i]),1e-300),eachindex(delta))
                    end
                    agrees(vec(j.-jprev),vec(dt.*jdot)) &&
                        agrees([current-previous_current],[dt*current_rate]) &&
                        agrees([current_flux-previous_flux],[dt*current_flux_rate]) ||
                        throw(ArgumentError("fixed-field numerical remainder requires actual backward-Euler state increments"))
                    mutualrow["backward_euler_remainder_J"]=-dt^2*current_rate*current_flux_rate
                    if fixed_green_geometry
                        selfrow["backward_euler_remainder_J"]=0.5*dt^2*sum(jdot.*es.*reshape(vol,1,:))
                    else
                        coords=arg(field,1);connectivity=arg(field,2)
                        coordinate_block=only(filter(x->x.operator_id==coords.operator,sample.state_index.blocks))
                        shape=size(coordinate_block.template)
                        x=reshape(block_value(sample,coords,"m"),shape)
                        xp=reshape(block_value(previous,coords,"m"),shape)
                        xdot=reshape(block_value(sample,coords,"m/s";rate=true),shape)
                        all(i->abs(x[i]-xp[i]-dt*xdot[i])<=1e-10*max(abs(x[i]),abs(xp[i]),abs(dt*xdot[i]),1e-12),eachindex(x)) ||
                            throw(ArgumentError("moving-field remainder requires actual backward-Euler mesh increments"))
                        cop=candidate.operators[connectivity.operator]
                        cv=cop.outputs[connectivity.port]
                        raw=Float64.(sample_input(sample,connectivity)).*unit_conversion_factor(cv.type.physical.unit,SI_UNITY)
                        all(isinteger,raw) || throw(ArgumentError("moving-field connectivity must contain integer vertex IDs"))
                        cells=round.(Int,raw)
                        regions=Int.(get(field.metadata,"region_ids",ones(Int,size(cells,2))))
                        m0=rebuild_spatial_discretization(xp,cells;region_ids=regions)
                        m1=rebuild_spatial_discretization(x,cells;region_ids=regions)
                        function green_self(mesh,current_density)
                            A=_em_plasma_energy_potential(mesh,current_density,LAW_EM_MU0,[zeros(Float64,3)])
                            0.5*sum(current_density.*A.*reshape(mesh.cell_measures,1,:))
                        end
                        old_energy=green_self(m0,jprev);new_energy=green_self(m1,j)
                        previous_energy=values_self[end-1]
                        abs(old_energy-previous_energy)<=1e-10*max(abs(old_energy),abs(previous_energy),1e-30) &&
                            abs(new_energy-us)<=1e-10*max(abs(new_energy),abs(us),1e-30) ||
                            throw(ArgumentError("moving-field independent Green inventory reconstruction differs"))
                        geometry_change=green_self(m1,jprev)-old_energy
                        delta_current_energy=green_self(m1,j.-jprev)
                        translation=Matrix{Float64}(et[eroot*".plasma_translation_inductive_electric_field_V_m"])
                        size(translation)==size(j) || throw(DimensionMismatch("moving Green electric field shape differs"))
                        geometry_work=dt*(-sum(j.*translation.*reshape(vol,1,:))+geometry_power)
                        selfrow["backward_euler_remainder_J"]=-delta_current_energy+geometry_change-geometry_work
                        selfrow["geometry_finite_energy_change_J"]=geometry_change
                        selfrow["geometry_instantaneous_work_J"]=geometry_work
                        selfrow["current_quadratic_remainder_J"]=-delta_current_energy
                    end
                end
                push!(selfrows,selfrow);push!(mutualrows,mutualrow)
            end
            for (inventory,owner,role,energy_samples,rows) in ((ids[1],String(spec["self_owner"]),"inventory",values_self,selfrows),
                                                       (ids[2],String(spec["mutual_owner"]),"interaction",values_mutual,mutualrows))
                length(rows)==length(widths) || throw(ArgumentError("magnetic power sample count differs"))
                names=sort!(collect(keys(first(rows)["signed_process_W"])))
                totals=Dict(name=>sum(Float64(rows[k]["signed_process_W"][name])*widths[k] for k in eachindex(widths)) for name in names)
                delta=last(energy_samples)-first(energy_samples)
                gross=sum(abs(Float64(rows[k]["signed_process_W"][name]))*widths[k] for name in names for k in eachindex(widths))
                defect=delta-sum(values(totals))
                relative=abs(defect)/max(abs(delta),gross,1e-12)
                has_remainder=fixed_green_geometry || moving_green_discrete
                numerical=has_remainder ? sum(Float64(row["backward_euler_remainder_J"]) for row in rows) : 0.0
                remaining=defect-numerical
                remaining_relative=abs(remaining)/max(abs(delta),gross,1e-12)
                (has_remainder ? remaining_relative : relative)<=tolerance ||
                    throw(ArgumentError("actual magnetic discrete energy balance exceeds tolerance after independently reconstructed numerical remainder"))
                records[inventory]=Dict("status"=>"computed","source_operator"=>id,"owner"=>owner,"role"=>role,"basis"=>String(spec["basis"]),
                    "initial_J"=>first(energy_samples),"final_J"=>last(energy_samples),"delta_J"=>delta,"defect_J"=>defect,"relative_defect"=>relative,
                    "samples"=>[Dict("time_s"=>samples[k].time,"value_J"=>energy_samples[k]) for k in eachindex(samples)],
                    "signed_processes_J"=>totals,"process_terms"=>[Dict("id"=>name,"lineage"=>name) for name in names],"per_step"=>rows,
                    "discrete_storage_defect_J"=>defect,"maximum_field_identity_relative_difference"=>max_identity)
                if has_remainder
                    records[inventory]["backward_euler_remainder_J"]=numerical
                    records[inventory]["residual_after_numerical_remainder_J"]=remaining
                    records[inventory]["relative_residual_after_numerical_remainder"]=remaining_relative
                    records[inventory]["numerical_remainder_basis"]=moving_green_discrete ?
                        "actual moving free-space Green kernels and verified implicit-Euler state increments; independently separated finite geometry and current terms; not a physical loss or boundary" :
                        "fixed actual Green geometry and verified implicit-Euler state increments; not a physical loss or boundary"
                end
                moving && inventory==ids[1] && (records[inventory]["geometry_boundary_id"]=String(geometry_boundary))
            end
        catch err
            push!(issues,"$id: $(sprint(showerror,err))")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)&&isempty(issues) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "inventories"=>records,"issues"=>issues,"scope"=>"actual declared Green self and mutual field energy, with connected moving geometry when present; no complete-system conclusion")
end
