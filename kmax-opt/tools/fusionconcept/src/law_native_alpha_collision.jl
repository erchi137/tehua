"""Verify actual one-group alpha number, collision powers and escape.

The common account decomposes the real nonlinear alpha-rate primitive into
birth, electron transfer, ion transfer and escape traces. This adapter checks
the same connected collision inputs, actual per-cell number transfers and
thermal destinations, rather than manufacturing additional energy sources.
"""
function native_alpha_collision_exchange_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},material::AbstractDict,
                                                decompositions::AbstractDict;tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[];links=Dict{String,Any}[];releases=Dict{String,Any}[];boundary=Dict{String,Any}[]
    function arg(op,i)
        ref=String(op.ast[op.root].args[i]);startswith(ref,"\$") || throw(ArgumentError("alpha kernel input must be connected"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("alpha kernel input connection is ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    function actual(sample,opid,port,nc,unit)
        op=candidate.operators[opid];leaf=(kind=:port,source_operator=opid,source_port=port,coefficient=1.0)
        vec(sample_source_matrix(candidate,op,sample,leaf,1,nc,parse_si_unit(unit)))
    end
    for (id,alpha) in candidate.operators
        spec=get(alpha.metadata,"native_alpha_collision_exchange",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("fast_material","thermal_material","fast_energy_inventory","electron_energy_inventory","ion_energy_inventory",
                 "electron_operator","ion_operator","event_operator","thermalization_operator","escape_operator","escape_power_operator",
                 "energy_equation","geometry_equation","specific_operator","specific_port","basis")) ||
                throw(ArgumentError("alpha collision declaration is incomplete"))
            alpha.kind==:ast && alpha.root!==nothing && alpha.ast[alpha.root].op==:fast_alpha_energy_rate ||
                throw(ArgumentError("actual alpha energy-rate primitive is missing"))
            electron=candidate.operators[String(spec["electron_operator"])];ion=candidate.operators[String(spec["ion_operator"])]
            electron.kind==:ast && electron.ast[electron.root].op==:fast_alpha_electron_power && ion.kind==:ast && ion.ast[ion.root].op==:fast_alpha_ion_power ||
                throw(ArgumentError("actual alpha electron/ion collision primitives are missing"))
            for other in (electron,ion)
                length(other.ast[other.root].args)==length(alpha.ast[alpha.root].args)==7 || throw(ArgumentError("alpha collision signatures differ"))
                all(i->same(arg(alpha,i),arg(other,i)),1:7) || throw(ArgumentError("alpha collision powers do not share actual inputs"))
                all(k->get(alpha.metadata,k,nothing)==get(other.metadata,k,nothing),
                    ("representative_energy_J","escape_rate_s","effective_ion_charge_number")) || throw(ArgumentError("alpha collision physical parameters differ"))
            end
            event=String(spec["event_operator"]);arg(alpha,2).operator==event && arg(alpha,2).port=="value" ||
                throw(ArgumentError("alpha birth does not use the actual event rate"))
            reaction=get(candidate.operators[event].metadata,"native_reaction",nothing)
            reaction isa AbstractDict && get(reaction,"process",nothing) isa AbstractString && !isempty(strip(reaction["process"])) ||
                throw(ArgumentError("alpha birth lacks the actual declared reaction process"))
            qid=String(spec["specific_operator"]);qport=String(spec["specific_port"])
            fastid=String(spec["fast_material"]);thermalid=String(spec["thermal_material"]);allinv=material["inventories"]
            fast=allinv[fastid];thermal=allinv[thermalid]
            get(fast,"status","")==get(thermal,"status","")=="computed" && get(fast,"species","")==get(thermal,"species","")=="He4" ||
                throw(ArgumentError("actual fast and thermal helium inventories are unavailable"))
            function classification(inv,process,category)
                rows=filter(x->get(x,"process","")==process && get(x,"category","")==category,inv["declared_source_classifications"])
                length(rows)==1 || throw(ArgumentError("alpha material process is missing or ambiguous"));only(rows)
            end
            slow=classification(fast,"alpha_thermalization","internal_exchange")
            counterpart=classification(thermal,"alpha_thermalization","internal_exchange")
            escape=classification(fast,"alpha_escape","material_boundary")
            slow["source_operator"]==counterpart["source_operator"]==spec["thermalization_operator"] && slow["source_port"]==counterpart["source_port"] &&
                Float64(slow["coefficient"])==-Float64(counterpart["coefficient"]) || throw(ArgumentError("alpha thermalization does not connect the two actual material inventories"))
            escape["source_operator"]==spec["escape_operator"] || throw(ArgumentError("alpha escape material source differs"))
            fastenergy=String(spec["fast_energy_inventory"]);eenergy=String(spec["electron_energy_inventory"]);ienergy=String(spec["ion_energy_inventory"])
            pieces=Any[]
            for report in values(decompositions),piece in get(report,"pieces",Any[])
                push!(pieces,merge(Dict("inventory"=>String(report["inventory"])),Dict{String,Any}(String(k)=>v for (k,v) in piece)))
            end
            function piece(inventory,operator,diagnostic)
                found=filter(p->get(p,"inventory","")==inventory && get(p,"source_operator","")==operator && get(p,"diagnostic","")==diagnostic,pieces)
                length(found)==1 || throw(ArgumentError("actual decomposed alpha energy contribution is missing or ambiguous"));only(found)
            end
            birth=piece(fastenergy,id,"alpha_birth_power_density_W_m3")
            loss_e=piece(fastenergy,id,"power_to_electron_W_m3");loss_i=piece(fastenergy,id,"power_to_ion_W_m3")
            loss_escape=piece(fastenergy,id,"escape_power_density_W_m3")
            gain_e=piece(eenergy,electron.id,"");gain_i=piece(ienergy,ion.id,"")
            Float64(birth["coefficient"])==1 && all(p->Float64(p["coefficient"])==-1,(loss_e,loss_i,loss_escape)) &&
                Float64(gain_e["coefficient"])==1 && Float64(gain_i["coefficient"])==1 || throw(ArgumentError("alpha collision energy signs differ"))
            geo=candidate.operators[String(spec["geometry_equation"])];geo.ast[geo.root].op==:spatial_balance || throw(ArgumentError("alpha source geometry is unavailable"))
            worst=0.0
            for sample in samples[2:end]
                nc=length(vec(sample.equation_traces[geo.id][String(geo.root)*".cell_measures"]))
                q=actual(sample,qid,qport,nc,"J");r=actual(sample,event,"value",nc,"1/(m^3 s)")
                s=actual(sample,String(spec["thermalization_operator"]),"value",nc,"1/(m^3 s)")
                o=actual(sample,String(spec["escape_operator"]),"value",nc,"1/(m^3 s)")
                pe=actual(sample,electron.id,"value",nc,"W/m^3");pi=actual(sample,ion.id,"value",nc,"W/m^3")
                po=actual(sample,String(spec["escape_power_operator"]),"value",nc,"W/m^3")
                trace=sample.operator_traces[id];prefix=String(alpha.root)*"."
                arrays=[Float64.(vec(trace[prefix*x])) for x in ("alpha_birth_power_density_W_m3","power_to_electron_W_m3","power_to_ion_W_m3","escape_power_density_W_m3")]
                all(a->length(a)==nc && all(isfinite,a),arrays) || throw(ArgumentError("alpha collision traces are invalid"))
                for i in 1:nc
                    isapprox(q[i],DT_ALPHA_ENERGY_J;rtol=1e-12,atol=0) || throw(ArgumentError("alpha energy differs from actual D-T birth energy"))
                    for (a,b) in ((arrays[1][i],q[i]*r[i]),(arrays[2][i],pe[i]),(arrays[3][i],pi[i]),
                                  (arrays[4][i],po[i]),(q[i]*s[i],pe[i]+pi[i]),(q[i]*o[i],po[i]))
                        rel=abs(a-b)/max(abs(a),abs(b),1e-300)
                        rel<=tolerance || throw(ArgumentError("actual alpha collision number and energy paths differ"));worst=max(worst,rel)
                    end
                end
            end
            for p in (loss_e,loss_i)
                push!(links,Dict("material_inventory"=>fastid,"material_lineage"=>String(slow["lineage"]),
                    "counterpart_inventory"=>thermalid,"counterpart_lineage"=>String(counterpart["lineage"]),
                    "energy_inventory"=>fastenergy,"energy_term"=>String(p["id"]),"species"=>"He4",
                    "process"=>"alpha_thermalization","material_category"=>"internal_exchange","basis"=>String(spec["basis"])))
            end
            push!(links,Dict("material_inventory"=>fastid,"material_lineage"=>String(escape["lineage"]),
                "energy_inventory"=>fastenergy,"energy_term"=>String(loss_escape["id"]),"species"=>"He4",
                "process"=>"alpha_escape","material_category"=>"material_boundary","basis"=>String(spec["basis"])))
            push!(releases,Dict("reaction_process"=>String(reaction["process"]),"energy_inventory"=>fastenergy,"energy_term"=>String(birth["id"]),
                "channel"=>"alpha","specific_energy_J"=>DT_ALPHA_ENERGY_J,"basis"=>String(spec["basis"])))
            push!(boundary,Dict("inventory"=>fastenergy,"term"=>String(loss_escape["id"]),"source_operator"=>id,
                "diagnostic"=>"escape_power_density_W_m3","process"=>"alpha_escape"))
            merge!(record,Dict("status"=>"computed","fast_material"=>fastid,"thermal_material"=>thermalid,
                "birth_term"=>String(birth["id"]),"electron_gain_term"=>String(gain_e["id"]),"ion_gain_term"=>String(gain_i["id"]),
                "maximum_relative_difference"=>worst,"basis"=>String(spec["basis"])))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "exchanges"=>records,"material_source_links"=>links,"reaction_energy_links"=>releases,"boundary_links"=>boundary,
        "issues"=>issues,"scope"=>"actual one-group alpha collision number and energy channels only")
end
