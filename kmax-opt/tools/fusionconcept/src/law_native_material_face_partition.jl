"""Read explicitly declared, individually identified material face partitions."""
function native_material_face_partition_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for op in values(candidate.operators)
        haskey(op.metadata,"native_material_face_partitions") || continue
        raw=op.metadata["native_material_face_partitions"];raw isa AbstractVector || throw(ArgumentError("face partitions must be an array"))
        for item in raw
            item isa AbstractDict || throw(ArgumentError("face partition must be a table"))
            id=String(get(item,"id",""));!isempty(id) && !haskey(declarations,id) || throw(ArgumentError("face partition id is absent or repeated"))
            declarations[id]=Dict{String,Any}(String(k)=>v for (k,v) in item)
        end
    end
    declarations
end

"""Separate actual material-carried and thermal diffusion on open FV faces.

This limited diagnostic requires the actual particle and energy equations to
use the same 3D mesh, velocity and diffusivity. It derives specific energy
from their actual upwind state/boundary values and verifies the discrete
product identity against both independently assembled face fluxes. It does not
by itself classify a complete system boundary or establish a physical cycle.
"""
function native_material_face_partition_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                               material_equation::AbstractString,energy_equation::AbstractString;
                                               basis::AbstractString,tolerance::Real=1e-9,
                                               material_diffusion_operator::Union{Nothing,AbstractString}=nothing)
    result=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
        "scope"=>"actual open-face advective and equal-diffusivity product identity only")
    try
        !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" || throw(ArgumentError("material face partition needs an explicit physical basis"))
        isfinite(tolerance) && 0<tolerance<=1e-3 || throw(ArgumentError("material face tolerance is invalid"))
        length(samples)>=2 && all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("actual face samples are missing"))
        mop=candidate.operators[String(material_equation)];eop=candidate.operators[String(energy_equation)]
        mnodes=[(name,node) for (name,node) in mop.ast if node.op==:spatial_balance]
        enodes=[(name,node) for (name,node) in eop.ast if node.op==:spatial_balance]
        length(mnodes)==length(enodes)==1 || throw(ArgumentError("each face partition equation needs one spatial balance"))
        mn,mnode=only(mnodes);en,enode=only(enodes)
        function connected(op,ref)
            startswith(ref,"\$") || throw(ArgumentError("face partition inputs must be actual connected ports"))
            edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
            length(edges)==1 || throw(ArgumentError("face partition connection is ambiguous"));only(edges).source
        end
        for pos in (3,4,5,6)
            a=connected(mop,String(mnode.args[pos]));b=connected(eop,String(enode.args[pos]))
            a.operator==b.operator && a.port==b.port || throw(ArgumentError("material and energy face geometry/velocity sources differ"))
        end
        get(mop.metadata,"boundary_faces",nothing)==get(eop.metadata,"boundary_faces",nothing) &&
            get(mop.metadata,"periodic_pairs",nothing)==get(eop.metadata,"periodic_pairs",nothing) ||
            throw(ArgumentError("material and energy face geometry or periodic pairs differ"))
        mfield=connected(mop,String(mnode.args[1]));efield=connected(eop,String(enode.args[1]))
        mfield.port=="value" && efield.port=="value" && candidate.operators[mfield.operator].kind==:state &&
            candidate.operators[efield.operator].kind==:state || throw(ArgumentError("face fields must be actual dynamic state values"))
        mt=candidate.operators[mfield.operator].outputs[mfield.port].type.physical
        et=candidate.operators[efield.operator].outputs[efield.port].type.physical
        mt.shape.location==:cells && et.shape.location==:cells && isempty(mt.shape.component_extents) && isempty(et.shape.component_extents) &&
            mt.shape.space==et.shape.space && mt.shape.spatial_extents==et.shape.spatial_extents || throw(ArgumentError("material and energy cell spaces differ"))
        unit_conversion_factor(mt.unit,parse_si_unit("1/m^3"));unit_conversion_factor(et.unit,parse_si_unit("J/m^3"))
        coords=connected(mop,String(mnode.args[3]));cells=connected(mop,String(mnode.args[4]))
        mbound=connected(mop,String(mnode.args[9]));ebound=connected(eop,String(enode.args[9]))
        mdiff=connected(mop,String(mnode.args[7]));ediff=connected(eop,String(enode.args[7]))
        correction=nothing
        if material_diffusion_operator!==nothing
            correction=candidate.operators[String(material_diffusion_operator)]
            correction.kind==:ast && correction.root!==nothing && correction.ast[correction.root].op==:spatial_material_diffusion_energy ||
                throw(ArgumentError("separate material diffusion needs an actual connected physical operator"))
            node=correction.ast[correction.root]
            for (i,source) in enumerate((mfield,efield,coords,cells,mdiff,mbound,ebound))
                actualsource=connected(correction,String(node.args[i]))
                actualsource.operator==source.operator && actualsource.port==source.port || throw(ArgumentError("material diffusion input differs from actual balance"))
            end
            for key in ("boundary_faces","boundary_kinds","periodic_pairs","region_ids")
                get(correction.metadata,key,nothing)==get(mop.metadata,key,nothing) || throw(ArgumentError("material diffusion topology differs from particle balance"))
            end
            leaves=equation_source_leaves(candidate,eop,String(enode.args[8]))
            matched=filter(l->l.kind==:port && l.source_operator==correction.id && l.source_port=="value" && l.coefficient==1,leaves)
            length(matched)==1 || throw(ArgumentError("material diffusion operator is not a unique actual energy source"))
        end
        function actual(source,sample)
            op=candidate.operators[source.operator];port=op.outputs[source.port]
            value=if op.kind==:state
                block=only(filter(b->b.operator_id==op.id,sample.state_index.blocks))
                source.port=="value" || throw(ArgumentError("face state source must be a value"))
                _state_value_shape(block,view(sample.y,block.value_range))
            elseif op.kind==:input_data
                port.value
            else
                length(op.outputs)==1 && op.root!==nothing || throw(ArgumentError("face source output trace is ambiguous"))
                sample.operator_traces[op.id][String(op.root)]
            end
            value,port.type.physical.unit
        end
        function numeric(source,sample,unit)
            value,actualunit=actual(source,sample);factor=unit_conversion_factor(actualunit,parse_si_unit(unit))
            value isa Real ? Float64(value)*factor : Float64.(value).*factor
        end
        widths=diff(Float64[s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("face sample times are invalid"))
        records=Dict{String,Any}[];material_in=0.0;material_out=0.0;gross_material_in=0.0;gross_material_out=0.0
        thermal_in=0.0;thermal_out=0.0;thermal_adv_in=0.0;thermal_adv_out=0.0;worst=0.0
        has_energy_only_face=false
        for k in eachindex(widths)
            sample=samples[k+1];mtrace=sample.equation_traces[String(material_equation)];etrace=sample.equation_traces[String(energy_equation)]
            x=Matrix{Float64}(numeric(coords,sample,"m"));rawcells=Matrix{Float64}(numeric(cells,sample,"1"))
            size(x,1)==3 || throw(ArgumentError("material face partition currently requires a 3D mesh"))
            all(isinteger,rawcells) || throw(ArgumentError("face mesh connectivity is not integral"))
            mesh=simplex_geometry(x,Int.(rawcells);region_ids=Int.(get(mop.metadata,"region_ids",ones(Int,size(rawcells,2)))))
            owner=Int.(vec(mtrace[String(mn)*".face_owner"]));neighbor=Int.(vec(mtrace[String(mn)*".face_neighbor"]))
            owner==mesh.face_owner && neighbor==mesh.face_neighbor && owner==Int.(vec(etrace[String(en)*".face_owner"])) &&
                neighbor==Int.(vec(etrace[String(en)*".face_neighbor"])) || throw(ArgumentError("face topology differs from actual geometry"))
            n=vec(numeric(mfield,sample,"1/m^3"));energy=vec(numeric(efield,sample,"J/m^3"))
            nb=vec(numeric(mbound,sample,"1/m^3"));eb=vec(numeric(ebound,sample,"J/m^3"))
            md=numeric(mdiff,sample,"m^2/s");ed=numeric(ediff,sample,"m^2/s")
            dm=md isa Real ? fill(Float64(md),length(n)) : vec(md)
            de=ed isa Real ? fill(Float64(ed),length(n)) : vec(ed)
            length(n)==length(energy)==length(dm)==length(de)==length(mesh.cell_measures) && length(nb)==length(eb)==length(owner) ||
                throw(ArgumentError("face partition field dimensions differ"))
            all(i->isfinite(dm[i]) && dm[i]>=0 && isfinite(de[i]) && de[i]>=0,eachindex(dm)) ||
                throw(ArgumentError("actual diffusivity fields are invalid"))
            correction===nothing && !all(i->isapprox(dm[i],de[i];rtol=1e-12,atol=0),eachindex(dm)) &&
                throw(ArgumentError("particle and energy diffusivities differ and no material-carried flux is connected"))
            pflux=Float64.(vec(mtrace[String(mn)*".face_flux_integrals"]));padv=Float64.(vec(mtrace[String(mn)*".relative_advection_flux_integrals"]))
            eflux=Float64.(vec(etrace[String(en)*".face_flux_integrals"]));eadv=Float64.(vec(etrace[String(en)*".relative_advection_flux_integrals"]))
            length(pflux)==length(padv)==length(eflux)==length(eadv)==length(owner) || throw(ArgumentError("actual face flux trace shape differs"))
            kinds,mpairs,_=spatial_boundary_map(mesh,mop.metadata)
            energy_kinds,epairs,_=spatial_boundary_map(mesh,eop.metadata)
            mpairs==epairs || throw(ArgumentError("material and energy periodic face pairs differ"))
            extra=zeros(length(owner))
            if correction!==nothing
                trace=sample.operator_traces[correction.id];prefix=String(correction.root)*"."
                extra=Float64.(vec(trace[prefix*"face_material_diffusion_power_out_W"]))
                number_extra=Float64.(vec(trace[prefix*"face_number_diffusion_per_s"]))
                length(extra)==length(number_extra)==length(owner) || throw(ArgumentError("material diffusion trace shape differs"))
                for f in eachindex(owner)
                    delta=pflux[f]-padv[f]
                    scale=max(abs(delta),abs(number_extra[f]),32eps(Float64)*max(abs(pflux[f]),abs(padv[f]))/tolerance,1e-300)
                    abs(delta-number_extra[f])<=tolerance*scale || throw(ArgumentError("material diffusion does not match actual particle face flux"))
                end
                source=Float64.(vec(trace[String(correction.root)]));integrated=Float64.(vec(trace[prefix*"integrated_material_energy_source_W"]))
                length(source)==length(integrated)==length(mesh.cell_measures) || throw(ArgumentError("material diffusion source shape differs"))
                for i in eachindex(source)
                    a=source[i]*mesh.cell_measures[i];b=integrated[i]
                    abs(a-b)<=tolerance*max(abs(a),abs(b),1e-300) || throw(ArgumentError("material diffusion source does not match actual cell flux divergence"))
                end
                outside=sum((extra[f] for f in eachindex(owner) if neighbor[f]==0 && kinds[f]==:open);init=0.0)
                abs(sum(integrated)+outside)<=tolerance*max(sum(abs,integrated),sum(abs,extra),1e-300) ||
                    throw(ArgumentError("material diffusion interior/periodic cancellation failed"))
            end
            for f in eachindex(owner)
                neighbor[f]==0 || continue
                if kinds[f]==:wall && energy_kinds[f]==:open
                    # The energy equation actually transports thermal energy
                    # here while the material equation has an impermeable face.
                    # Preserve its advection and diffusion as separate energy
                    # boundary fluxes; no material-carried energy is invented.
                    all(isfinite,(pflux[f],padv[f],eflux[f],eadv[f],extra[f])) ||
                        throw(ArgumentError("mixed-face flux is nonfinite"))
                    pflux[f]==0 && padv[f]==0 && extra[f]==0 ||
                        throw(ArgumentError("wall material face has nonzero actual material transport"))
                    has_energy_only_face=true
                    thermal_adv=eadv[f];thermal=eflux[f]-eadv[f]
                    thermal_adv_in+=max(-thermal_adv,0.0)*widths[k];thermal_adv_out+=max(thermal_adv,0.0)*widths[k]
                    thermal_in+=max(-thermal,0.0)*widths[k];thermal_out+=max(thermal,0.0)*widths[k]
                    push!(records,Dict("time_s"=>sample.time,"face"=>f,"owner"=>owner[f],
                        "material_power_out_W"=>0.0,"material_advection_power_out_W"=>0.0,
                        "material_diffusion_power_out_W"=>0.0,"thermal_advection_power_out_W"=>thermal_adv,
                        "thermal_diffusion_power_out_W"=>thermal,"actual_energy_power_out_W"=>eflux[f],
                        "particle_flux_out_per_s"=>pflux[f],"boundary_scope"=>"actual thermal-energy equation open; particle equation wall; unmodeled wall physics remains unknown"))
                    continue
                end
                kinds[f]==energy_kinds[f] || throw(ArgumentError("unsupported mixed material and energy face boundary"))
                kinds[f]==:open || continue
                c=owner[f];all(isfinite,(n[c],energy[c],nb[f],eb[f],pflux[f],padv[f],eflux[f],eadv[f])) &&
                    n[c]>0 && nb[f]>0 && energy[c]>=0 && eb[f]>=0 || throw(ArgumentError("face state or boundary is outside the declared positive domain"))
                area=norm(mesh.face_area_vectors[:,f]);normal=mesh.face_area_vectors[:,f]./area
                distance=dot(mesh.face_centers[:,f]-mesh.cell_centers[:,c],normal)
                distance>0 || throw(ArgumentError("open face geometry distance is invalid"))
                coefficient=dm[c]*area/distance;ecoef=de[c]*area/distance;pd=pflux[f]-padv[f];ed=eflux[f]-eadv[f]
                p_expected=-coefficient*(nb[f]-n[c]);e_expected=-ecoef*(eb[f]-energy[c])
                pscale=max(abs(pd),abs(p_expected),32eps(Float64)*max(abs(pflux[f]),abs(padv[f]))/tolerance,1e-300)
                escale=max(abs(ed),abs(e_expected),32eps(Float64)*max(abs(eflux[f]),abs(eadv[f]))/tolerance,1e-300)
                pe=abs(pd-p_expected)/pscale;ee=abs(ed-e_expected)/escale
                max(pe,ee)<=tolerance || throw(ArgumentError("actual diffusive face flux differs from reconstructed geometry and fields"))
                ec=energy[c]/n[c];boundary_specific=eb[f]/nb[f];upwind=padv[f]>=0 ? ec : boundary_specific
                adv_material=padv[f]*upwind;avg_specific=(ec+boundary_specific)/2
                diffusion_material=pd*avg_specific
                thermal=correction===nothing ? -coefficient*((n[c]+nb[f])/2)*(boundary_specific-ec) : ed
                ae=abs(eadv[f]-adv_material)/max(abs(eadv[f]),abs(adv_material),1e-300)
                actualdiff=ed+extra[f]
                decomp=abs(actualdiff-diffusion_material-thermal)/max(abs(actualdiff),abs(diffusion_material)+abs(thermal),
                    32eps(Float64)*max(abs(eflux[f]),abs(eadv[f]))/tolerance,1e-300)
                max(ae,decomp)<=tolerance || throw(ArgumentError("actual face energy does not satisfy the declared discrete product partition"))
                worst=max(worst,pe,ee,ae,decomp);material_flux=adv_material+diffusion_material
                material_in+=max(-material_flux,0.0)*widths[k];material_out+=max(material_flux,0.0)*widths[k]
                gross_material_in+=(max(-adv_material,0.0)+max(-diffusion_material,0.0))*widths[k]
                gross_material_out+=(max(adv_material,0.0)+max(diffusion_material,0.0))*widths[k]
                thermal_in+=max(-thermal,0.0)*widths[k];thermal_out+=max(thermal,0.0)*widths[k]
                push!(records,Dict("time_s"=>sample.time,"face"=>f,"owner"=>c,"material_power_out_W"=>material_flux,
                    "material_advection_power_out_W"=>adv_material,"material_diffusion_power_out_W"=>diffusion_material,
                    "thermal_advection_power_out_W"=>0.0,"thermal_diffusion_power_out_W"=>thermal,
                    "actual_energy_power_out_W"=>eflux[f]+extra[f],"particle_flux_out_per_s"=>pflux[f]))
            end
        end
        isempty(records) && throw(ArgumentError("no actual open face was measured"))
        merge!(result,Dict("status"=>"partial","basis"=>String(basis),"material_equation"=>String(material_equation),
            "energy_equation"=>String(energy_equation),"material_input_J"=>material_in,"material_output_J"=>material_out,
            "gross_material_input_J"=>gross_material_in,"gross_material_output_J"=>gross_material_out,
            "thermal_diffusion_input_J"=>thermal_in,"thermal_diffusion_output_J"=>thermal_out,
            "thermal_advection_input_J"=>thermal_adv_in,"thermal_advection_output_J"=>thermal_adv_out,
            "requires_thermal_advection_boundary"=>has_energy_only_face,
            "material_diffusion_operator"=>material_diffusion_operator===nothing ? "" : String(material_diffusion_operator),
            "maximum_relative_difference"=>worst,"samples"=>records))
    catch err
        result["reason"]=sprint(showerror,err)
    end
    result
end
